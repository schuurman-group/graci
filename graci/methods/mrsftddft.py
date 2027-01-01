"""
Module for computing MRSF-TDDFT (mixed-reference spin-flip TDDFT)
energies, densities, transition densities, analytic nuclear gradients and
derivative couplings from an ROKS/ROHF triplet reference
"""
import copy as copy
import sys as sys
import numpy as np
import graci.utils.timing as timing
import graci.methods.cimethod as cimethod
import graci.core.params as params
import graci.io.output as output
import graci.interfaces.mrsf.mrsf_init as mrsf_init
import graci.interfaces.mrsf.mrsf_diag as mrsf_diag
import graci.interfaces.mrsf.mrsf_density as mrsf_density
import graci.interfaces.mrsf.mrsf_overlap as mrsf_overlap
import graci.interfaces.mrsf.mrsf_stability as mrsf_stability

class Mrsftddft(cimethod.Cimethod):
    """Class constructor for MRSF-TDDFT objects"""
    def __init__(self, ci_obj=None):
        # parent attributes
        super().__init__()

        # user defined quantities
        # target manifold: 1 (singlets) or 3 (triplets)
        self.mult           = 1
        # 'mrsf': MRSF-TDDFT; 'cv-mrsf': CV-MRSF-TDDFT, the core -> virtual
        # configurations on all states of the two SOMOs (invariant to
        # rotations of the SOMOs and within the other orbital classes)
        self.variant        = 'mrsf'
        # extra roots tracked by the Davidson solver
        self.nextra         = 3
        # Davidson residual-norm threshold
        self.diag_tol       = 1.e-5
        # maximum number of Davidson iterations
        self.diag_iter      = 100
        # maximum subspace dimension per tracked root
        self.diag_maxvec    = 20
        # fraction of HF exchange (None: taken from the functional)
        self.hfx            = None
        # spin-pair coupling scaling factors (coco, ovov, coov),
        # None: all equal to the fraction of HF exchange
        self.spc            = None
        # amplitude threshold for printing
        self.conf_thresh    = 0.05
        # integral precision (integrals in symmetry blocks, i.e. with
        # the native SCF and a point group, are always double precision)
        self.precision      = 'double'
        # memory budget (GB) for the sigma-vector work arrays, the AO values
        # cached on the XC grid and the auxiliary blocks of the gradient
        # derivative-integral contraction
        self.mem_budget     = 2.0
        # storage of the virtual-virtual DF block: 'paired' or 'full'
        # (no effect on integrals in symmetry blocks)
        self.vv_storage     = 'paired'
        # MO energy cutoff: all MOs are kept by default
        self.mo_cutoff      = 1.e6
        # keep the integrals loaded in the library after the run
        self.keep_ints      = True
        # internal stability check of the ROKS triplet reference (an
        # unstable reference is re-optimised along the unstable direction)
        self.stability      = False
        # frozen core: number of doubly occupied MOs (the lowest by orbital
        # energy) excluded from the hole set of the response space; None
        # (default) = the chemical core of the molecule, 0 = none
        self.frozen_core    = None
        # exchange term of the sigma vectors: 'auto' (explicit (ij|ab)
        # tensor when it fits mem_budget, else the DF sweep), 'tensor', 'df'
        self.exchange       = 'auto'
        # analytic nuclear gradients: adiabatic state indices (1-based in
        # the input; None = no gradients, or the states of nac_pairs)
        self.grad_states    = None
        # derivative couplings <I|d/dR J> between states of the section:
        # nested list of 1-based adiabatic state pairs, e.g. [[1 2] [2 3]],
        # one pair: [1 2] or [[1 2]] (None = none); the gradients of the
        # paired states come with the couplings
        self.nac_pairs      = None
        # Z-vector solver: residual norm threshold (absolute 2-norm; the
        # gradient error is about 0.1-0.2 times, the coupling error about
        # 0.3-0.5 times this value), max. iterations; 'native' (default:
        # the library's shared-subspace minimal-residual solver), 'pcg'
        # (Python conjugate gradients, reference) or 'dense' (debugging,
        # small systems only); preconditioner of the native solver: 'auto'
        # (kernel-free inner steps with an XC kernel, else the diagonal),
        # 'inner' or 'diag', and the number of inner steps
        self.zvec_tol       = 1e-6
        self.zvec_iter      = 100
        self.zvec_solver    = 'native'
        self.zvec_precond   = 'auto'
        self.zvec_inner     = 2
        # include the quadrature-grid response in the reference (ROKS)
        # XC gradient (PySCF grid_response)
        self.grid_response  = False
        # not a keyword: divide the couplings by the gap (d = h/dE); the
        # MECI optimiser sets it False and uses the finite gap-scaled
        # coupling vectors only
        self.nac_divide_gap = True

        # computed quantities
        # reference occupation vector (first nmo MOs)
        self.occ_ref        = None
        # effective fraction of HF exchange
        self.chf_eff        = None
        # effective spin-pair couplings
        self.spc_eff        = None
        # dimensions of the response space: the amplitude vector is an
        # (nvirb, ncol) matrix, ncol = nocca, xdim = nvirb*ncol
        self.nocca          = None
        self.nvirb          = None
        self.ncol           = None
        self.xdim           = None
        self.naux           = None
        # compressed amplitude vectors, one (xdim, nroots) array per
        # irrep, for each representation
        self.amps           = {'adiabatic' : None}
        # Davidson convergence information per irrep
        self.diag_info      = None
        # all tracked Davidson roots per irrep (nroots + nextra Ritz
        # vectors and values): the start vectors of a warm-started run at
        # the next geometry
        self.guess_vecs     = None
        self.guess_ener     = None
        # gradients (n, natm, 3) of the states grad_state_list (0-based
        # adiabatic indices), Hartree/Bohr, in the PySCF frame, and the
        # gradient of the ROKS reference (natm, 3)
        self.grad           = None
        self.grad_ref       = None
        self.grad_state_list = None
        # Z-vector iterations and residual norms per state
        self.zvec_niter     = None
        self.zvec_resid     = None
        # converged Z-vectors (lzdim, nvec): start vectors of a
        # warm-started gradient pass at the next geometry
        self.zvec           = None
        # largest canonical multiplier of the frozen-core rotations per state
        self.zeta_max       = None
        # timings of the gradient stages
        self.grad_times     = None
        # derivative couplings: list of dicts (pair, etf, d, dE, ...)
        self.nac            = None

        if isinstance(ci_obj, cimethod.Cimethod):
            for name,obj in ci_obj.__dict__.items():
                if hasattr(self, name):
                    if isinstance(obj, (dict, list, np.ndarray)):
                        setattr(self, name, copy.deepcopy(obj))
                    elif obj.__class__.__name__ in params.valid_objs:
                        setattr(self, name, obj.copy())
                    else:
                        setattr(self, name, obj)

# Required functions #############################################################
    def copy(self):
        """create of deepcopy of self"""
        new = Mrsftddft()

        var_dict = {key:value for key,value in self.__dict__.items()
                   if not key.startswith('__') and not callable(key)}

        for key, value in var_dict.items():
            if type(value).__name__ in params.valid_objs:
                setattr(new, key, value.copy())
            else:
                setattr(new, key, copy.deepcopy(value))

        return new

    @timing.timed
    def run(self, scf, guess=None, mo_ints=None):
        """compute the MRSF-TDDFT states for all irreps"""

        # guess: a previous Mrsftddft object (another geometry) whose
        # tracked Davidson vectors and Z-vectors, aligned to the present
        # MOs, start the Davidson and Z-vector iterations (warm start);
        # validated in warm_vectors and mrsf_gradient.align_zvec
        guess = self.resolve_guess(guess)
        scf_energy = self.set_scf(scf, ci_guess=None, mo_ints=mo_ints)

        if scf_energy is None:
            return None

        # sanity checks
        self.check_input()

        # write the output logfile header for this run
        if self.verbose:
            output.print_mrsftddft_header(self.label, self.method_name())
            output.print_coords(self.scf.mol.crds, self.scf.mol.asym)

        # spin Fock matrices in the MO basis of self.mos
        fock_ao = self.scf.fock_ao
        if fock_ao is None:
            fock_ao = self.scf.build_fock()
        fock_mo = np.array([self.mos.T @ fock_ao[0] @ self.mos,
                            self.mos.T @ fock_ao[1] @ self.mos])

        # fraction of HF exchange and spin-pair couplings
        self.set_exchange()

        # optional internal stability check of the reference: an unstable
        # reference is re-optimised in place (shared Scf object) and the
        # integrals are transformed again
        if self.stability:
            mrsf_stability.ensure_stable(self, mo_ints)
            fock_ao = self.scf.fock_ao
            fock_mo = np.array([self.mos.T @ fock_ao[0] @ self.mos,
                                self.mos.T @ fock_ao[1] @ self.mos])

        # initialise the library and load the integrals
        mrsf_init.set_variant(self.variant)
        mrsf_init.set_frozen_core(self.frozen_core)
        mrsf_init.init(self, fock_mo)
        mrsf_init.set_exchange(self.exchange)
        mrsf_init.init_ints(self, self.eri_file(), mo_ints=mo_ints)
        self.nocca, self.nvirb, self.xdim, self.naux = \
            [int(x) for x in mrsf_init.dims()]
        self.ncol = self.xdim//self.nvirb

        # warm start: the vectors of the guess object aligned to these MOs
        gvecs = self.warm_vectors(guess)

        # Davidson diagonalisation, irrep by irrep
        nirr = self.n_irrep()
        maxroots = int(max(self.nstates))
        self.energies_sym = np.zeros((nirr, max(maxroots, 1)), dtype=float)
        self.amps['adiabatic'] = [np.zeros((self.xdim, 0), dtype=float)
                                  for i in range(nirr)]
        self.guess_vecs = [np.zeros((self.xdim, 0), dtype=float)
                           for i in range(nirr)]
        self.guess_ener = [np.zeros(0, dtype=float) for i in range(nirr)]
        self.diag_info = [None for i in range(nirr)]

        for irrep in self.irreps_nonzero():
            nroots, ener, xvec, niter, iconv, tracked = \
                mrsf_diag.diag(self, irrep, guess=gvecs)
            if nroots < self.nstates[irrep]:
                output.print_message('  irrep '+str(irrep)+': number of '
                                     'roots reduced to '+str(nroots))
                self.nstates[irrep] = nroots
            self.energies_sym[irrep, :nroots] = self.scf.energy + ener
            self.amps['adiabatic'][irrep] = xvec
            self.guess_ener[irrep] = self.scf.energy + tracked[0]
            self.guess_vecs[irrep] = tracked[1]
            self.diag_info[irrep] = (niter, iconv)
            if iconv != 1:
                output.print_message('  WARNING: Davidson not converged '
                                     'for irrep '+str(irrep))
        if gvecs is not None and self.verbose:
            output.print_message('  warm start: Davidson iterations per irrep: '
                                 + ' '.join(str(self.diag_info[i][0])
                                            for i in self.irreps_nonzero()))

        # energies sorted by value, with the corresponding states
        self.order_energies()
        n_tot = self.n_states()

        # state density matrices: expectation values <Psi|E_pq|Psi> of the
        # configuration expansion
        dmat_sym = mrsf_density.rdm(self) if self.variant == 'mrsf' else None

        if self.verbose:
            mrsf_init.report_timings()
        else:
            mrsf_init.reset_timings()

        # print the states
        if self.verbose:
            output.print_mrsftddft_states(self)

        if dmat_sym is None:
            output.print_message('  CV-MRSF-TDDFT: state densities and moments are not available yet')
            if not self.keep_ints:
                mrsf_init.finalize()
            return True

        # store the density matrices in adiabatic energy order
        self.dmats['adiabatic'] = np.zeros((n_tot, self.nmo, self.nmo),
                                           dtype=float)
        for istate in range(n_tot):
            irr, st = self.state_sym(istate)
            self.dmats['adiabatic'][istate, :, :] = dmat_sym[irr][:, :, st]

        # build the natural orbitals in AO basis by default
        self.build_nos()

        # only print if user-requested
        if self.print_orbitals:
            self.print_nos()

        # determine promotion numbers if ref_state != -1
        if self.ref_state >= 0:
            self.print_promotion(self.ref_state)

        # print the moments
        self.print_moments()

        # analytic gradients and derivative couplings
        if self.grad_states is not None or self.nac_pairs is not None:
            self.gradients(guess)

        # the library (and the loaded integrals) is kept alive so that a
        # following mrsftddft section on the same SCF object (e.g. the
        # other spin manifold) does not re-read the integrals; it is
        # released by mrsf_init.finalize() when the integrals change or
        # at the end of the run
        if not self.keep_ints:
            mrsf_init.finalize()

        return True

    #
    def resolve_guess(self, guess):
        """
        the guess object of the warm starts: the previous Mrsftddft object
        passed by the driver, or, when guess_label names an object that is
        not in memory, the one read from the checkpoint (None if neither
        exists)
        """
        if guess is None and self.guess_label is not None:
            import graci.io.chkpt as chkpt
            try:
                guess = chkpt.read('Mrsftddft.' + str(self.guess_label))
            except Exception:
                guess = None
        return guess

    #
    @staticmethod
    def parse_pairs(value, nst_avail):
        """nac_pairs as parsed from the input ([[I J] [K L] ...], a list
        of integer arrays) -> list of 0-based (I, J) tuples. Each pair must
        hold two different existing states (1-based in the input)."""
        usage = ('$mrsftddft: nac_pairs must be a nested list of pairs of '
                 'different existing states, e.g. nac_pairs = [[1 2] [2 3]] '
                 '(one pair: [1 2] or [[1 2]])')
        if isinstance(value, np.ndarray) and value.ndim == 1 and value.size == 2:
            value = [value]                 # a single pair written as [1 2]
        if not isinstance(value, list) or len(value) == 0:
            sys.exit(usage)
        pairs = []
        for pair in value:
            pair = np.asarray(pair).reshape(-1)
            if pair.size != 2 or not np.issubdtype(pair.dtype, np.integer) or pair[0] == pair[1]:
                sys.exit(usage)
            I, J = int(pair[0]) - 1, int(pair[1]) - 1
            if min(I, J) < 0 or max(I, J) >= nst_avail:
                sys.exit(usage)
            pairs.append((I, J))
        return pairs

    #
    @timing.timed
    def gradients(self, guess=None):
        """
        analytic nuclear gradients of the states grad_states and the
        derivative couplings of the pairs nac_pairs (one response pass),
        computed with the density-fitted integrals of the MRSF library and
        PySCF's derivative integrals and XC machinery; guess: a previous
        Mrsftddft object whose Z-vectors (aligned to the present MOs) start
        the Z-vector iterations
        """
        import graci.interfaces.mrsf.mrsf_gradient as mrsf_gradient

        if self.verbose:
            output.print_mrsftddft_gradient_header(self.label)

        # derivative couplings (0-based pairs)
        nst_avail = self.n_states()
        pairs = None
        if self.nac_pairs is not None:
            pairs = self.parse_pairs(self.nac_pairs, nst_avail)

        # states (0-based after parsing); with only nac_pairs given, the
        # states of the pairs (their gradients come with the couplings)
        if self.grad_states is None:
            states = sorted({s for pair in pairs for s in pair})
        else:
            states = [int(s) for s in np.atleast_1d(self.grad_states)]
            for st in states:
                if st < 0 or st >= nst_avail:
                    sys.exit('$mrsftddft: grad_states: state %d does not exist (the %s section has %d states)'
                             % (st + 1, self.label, nst_avail))

        # Z-vector warm start from the guess object (another geometry)
        zguess = None
        if guess is not None:
            # with couplings: one start vector per state vector of the pass
            vec_states = states if pairs is None else mrsf_gradient.nac_vectors(states, pairs)[0]
            zguess = mrsf_gradient.align_zvec(guess, self, vec_states)
            if zguess is None and self.verbose:
                output.print_message('  Z-vector warm start: no usable Z-vectors in '
                                     + str(getattr(guess, 'label', self.guess_label)) + '; cold start')

        driver = mrsf_gradient.GradientDriver(self)
        if pairs is None:
            res = driver.run(states, zguess=zguess)
            self.nac = None
        else:
            # gradients and couplings in one response pass; the couplings
            # are divided by the gap unless nac_divide_gap is False (MECI
            # optimisation) or a gap is zero
            divide = self.nac_divide_gap
            if divide and min(abs(self.energy(J) - self.energy(I)) for I, J in pairs) <= 1.e-10:
                divide = False
                output.print_message('  zero energy gap: the derivative couplings are '
                                     'not divided by the gap')
            res, self.nac = driver.gradients_and_nacs(states, pairs, divide_gap=divide,
                                                      zguess=zguess)
        driver.finalise()
        # the stage timings are printed below: keep the library calls of the
        # gradient pass out of the timing report of the next section
        mrsf_init.reset_timings()

        self.grad            = res['grad']
        self.grad_ref        = res['grad_ref']
        self.grad_state_list = np.array(states)
        self.zvec_niter      = np.array(res['zvec_niter'])
        self.zvec_resid      = np.array(res['zvec_resid'])
        self.zeta_max        = np.array(res.get('zeta_max', []))
        self.grad_times      = res['times']
        self.zvec            = np.array(res['zvec'])

        if self.verbose:
            output.print_mrsftddft_gradient_results(self, states, res)
            output.print_mrsftddft_gradient_nacs(self)

        return

    #
    def warm_vectors(self, guess):
        """
        start vectors for the Davidson iterations from a previous Mrsftddft
        object of the same manifold (resolve_guess: in memory, or read from
        the checkpoint when guess_label names an object that is not in
        memory): all its
        tracked Davidson vectors (guess_vecs; the converged amplitudes of
        objects from older checkpoints), in ascending energy, aligned to the
        present MOs (orthogonal Procrustes rotations of the MO overlap
        blocks within the orbital classes). Returns the (xdim, nguess)
        array or None.
        """
        from pyscf import gto
        if guess is None:
            return None
        if type(guess).__name__ != 'Mrsftddft' or guess.amps.get('adiabatic') is None:
            output.print_message('  warm start: the guess object ' + str(self.guess_label)
                                 + ' holds no MRSF-TDDFT vectors; cold start')
            return None
        if self.variant != 'mrsf':
            output.print_message('  warm start: not available yet for CV-MRSF-TDDFT; cold start')
            return None
        for attr in ('mult', 'nmo', 'nocca', 'nvirb', 'nel', 'ncol'):
            if getattr(guess, attr, None) != getattr(self, attr):
                output.print_message('  warm start: the guess object ' + str(guess.label)
                                     + ' differs in ' + attr + '; cold start')
                return None
        # all tracked vectors of the guess object, ascending energy
        blocks, eners = [], []
        gv = getattr(guess, 'guess_vecs', None)
        for irr in range(guess.n_irrep()):
            if gv is not None and gv[irr] is not None and np.shape(gv[irr])[1] > 0:
                blocks.append(np.asarray(gv[irr]))
                eners.append(np.asarray(guess.guess_ener[irr]))
            else:
                x = np.asarray(guess.amps['adiabatic'][irr])
                if x.shape[1] == 0:
                    continue
                blocks.append(x)
                eners.append(np.asarray(guess.energies_sym[irr, :x.shape[1]]))
        if not blocks:
            return None
        xk = np.concatenate(blocks, axis=1)
        order = np.argsort(np.concatenate(eners))
        xk = xk[:, order]
        if xk.shape[0] != self.xdim:
            output.print_message('  warm start: the guess vectors have the wrong dimension; cold start')
            return None
        Sao = gto.intor_cross('int1e_ovlp', self.scf.mol.mol_obj, guess.scf.mol.mol_obj)
        xk, dmin, ierr = mrsf_overlap.align_vectors(Sao, self.mos, guess.mos, self.occ_ref,
                                                    guess.occ_ref, self.mult, 0, xk)
        if ierr in (1, 4, 8):
            output.print_message('  warm start: MO alignment failed (code ' + str(ierr) + '); cold start')
            return None
        msg = ('  warm start from ' + str(guess.label) + ': ' + str(xk.shape[1])
               + ' vectors; smallest aligned MO overlap (core/SOMO/virtual): '
               + ' '.join('{:.4f}'.format(v) for v in dmin))
        if self.verbose:
            output.print_message(msg)
        return xk

    #
    def check_input(self):
        """sanity checks on the reference and the input"""

        if int(self.scf.mult) != 3:
            sys.exit('\n ERROR: MRSF-TDDFT requires a triplet (mult = 3) '
                     'SCF reference, label = '+str(self.scf.label))

        if int(self.mult) not in (1, 3):
            sys.exit('\n ERROR: MRSF-TDDFT mult must be 1 or 3')

        self.variant = str(self.variant).lower()
        if self.variant not in ('mrsf', 'cv-mrsf'):
            sys.exit('\n ERROR: variant must be mrsf or cv-mrsf')
        if self.variant == 'cv-mrsf':
            if self.spc is not None:
                sys.exit('\n ERROR: variant = cv-mrsf has no spin-pair coupling '
                         'factors: remove the keyword spc')
            if self.precision != 'double':
                sys.exit('\n ERROR: variant = cv-mrsf requires precision = double')
            if self.grad_states is not None or self.nac_pairs is not None:
                sys.exit('\n ERROR: gradients and derivative couplings are not '
                         'available yet for variant = cv-mrsf')

        if self.charge != self.scf.charge:
            sys.exit('\n ERROR: MRSF-TDDFT charge must equal the SCF charge')

        self.occ_ref = np.array(self.scf.orb_occ[:self.nmo], dtype=float)
        if np.sum(np.abs(self.occ_ref - 1.) < 1.e-6) != 2:
            sys.exit('\n ERROR: the MRSF-TDDFT reference must have exactly '
                     'two singly occupied MOs within the MO space')

        ndocc = int(np.sum(np.abs(self.occ_ref - 2.) < 1.e-6))
        if self.frozen_core is None:
            # default: the chemical core (1 per Li-Ne atom, 5 per Na-Ar, ...)
            from pyscf.data import elements
            self.frozen_core = min(int(elements.chemcore(self.scf.mol.mol_obj)),
                                   max(ndocc - 1, 0))
        self.frozen_core = int(self.frozen_core)
        if self.frozen_core < 0 or self.frozen_core >= ndocc:
            sys.exit('\n ERROR: frozen_core must be >= 0 and smaller than the '
                     'number of doubly occupied MOs ('+str(ndocc)+')')

        nirr = self.scf.mol.n_irrep()
        if self.nstates is None:
            sys.exit('\n ERROR: nstates must be given in the mrsftddft section')
        self.nstates = np.atleast_1d(np.array(self.nstates, dtype=int))
        if len(self.nstates) != nirr:
            sys.exit('\n ERROR: nstates must have one entry per irrep ('
                     +str(nirr)+')')

        if self.precision not in ('single', 'double'):
            sys.exit('\n ERROR: precision must be single or double')
        if self.vv_storage not in ('paired', 'full'):
            sys.exit('\n ERROR: vv_storage must be paired or full')
        self.exchange = str(self.exchange).lower()
        if self.exchange not in ('auto', 'tensor', 'df'):
            sys.exit('\n ERROR: exchange must be auto, tensor or df')
        self.zvec_solver = str(self.zvec_solver).lower()
        if self.zvec_solver not in ('native', 'pcg', 'dense'):
            sys.exit('\n ERROR: zvec_solver must be native, pcg or dense')
        self.zvec_precond = str(self.zvec_precond).lower()
        if self.zvec_precond not in ('auto', 'inner', 'diag'):
            sys.exit('\n ERROR: zvec_precond must be auto, inner or diag')
        # gradient states and coupling pairs against the requested number of
        # states (checked again after the run, when roots may be reduced)
        ntot = int(np.sum(self.nstates))
        if self.grad_states is not None:
            for st in np.atleast_1d(self.grad_states):
                if int(st) < 0 or int(st) >= ntot:
                    sys.exit('$mrsftddft: grad_states: state %d does not exist (the %s section '
                             'requests %d states)' % (int(st) + 1, self.label, ntot))
        if self.nac_pairs is not None:
            self.parse_pairs(self.nac_pairs, ntot)

        return

    #
    def set_exchange(self):
        """effective fraction of HF exchange and spin-pair couplings"""

        hyb = self.scf.hyb
        if hyb is None:
            self.scf.build_fock()
            hyb = self.scf.hyb
        omega, alpha, chf = hyb

        if abs(omega) > 1.e-12:
            sys.exit('\n ERROR: range-separated functionals are not yet '
                     'supported in MRSF-TDDFT')

        if self.hfx is not None:
            if self.variant == 'cv-mrsf' and abs(float(self.hfx) - chf) > 1.e-10:
                sys.exit('\n ERROR: variant = cv-mrsf requires the exchange '
                         'fraction of the functional ({:.4f}): remove the '
                         'keyword hfx'.format(chf))
            chf = float(self.hfx)
        self.chf_eff = chf

        if self.spc is None:
            self.spc_eff = [chf, chf, chf]
        else:
            spc = np.atleast_1d(np.array(self.spc, dtype=float))
            if spc.size == 1:
                spc = np.repeat(spc, 3)
            if spc.size != 3:
                sys.exit('\n ERROR: spc must have 1 or 3 entries')
            self.spc_eff = list(spc)

        return

    #
    def method_name(self):
        """name of the method in the output"""
        return {'mrsf': 'MRSF-TDDFT', 'cv-mrsf': 'CV-MRSF-TDDFT'}[self.variant]

    #
    def eri_file(self):
        """name of the 2-e DF integral file written by Ao2mo"""
        return '2e_eri_'+str(self.scf.label).strip()+'.h5'

    #
    def orbital_classes(self):
        """
        returns (hole_map, particle_map): the MO indices (0-based) of the
        hole set [C..., O1, O2] and the particle set [O1, O2, V...]
        """
        occ  = self.occ_ref
        cidx = np.where(np.abs(occ - 2.) < 1.e-6)[0]
        oidx = np.where(np.abs(occ - 1.) < 1.e-6)[0]
        vidx = np.where(np.abs(occ) < 1.e-6)[0]
        return np.concatenate([cidx, oidx]), np.concatenate([oidx, vidx])

    #
    def amplitudes(self, istate, rep='adiabatic'):
        """compressed amplitude array (nvirb, ncol) of adiabatic state
        istate"""
        irr, st = self.state_sym(istate)
        x = self.amps[rep][irr][:, st]
        ncol = self.nocca if self.ncol is None else self.ncol
        return np.reshape(x, (self.nvirb, ncol), order='F')

    #
    def cv_weight(self, istate, rep='adiabatic'):
        """weight of the core -> virtual configurations in state istate"""
        nc = self.nocca - 2
        X  = self.amplitudes(istate, rep)
        return float(np.sum(X[2:, :nc]**2) + np.sum(X[:, self.nocca:]**2))

    #
    def dominant_amplitudes(self, istate, thresh=None, rep='adiabatic'):
        """
        list of (coefficient, label) for the amplitudes of state istate
        with |c| > thresh, sorted by decreasing |c|
        """
        if thresh is None:
            thresh = self.conf_thresh

        hmap, pmap = self.orbital_classes()
        nc = len(hmap) - 2
        X  = self.amplitudes(istate, rep)
        irrlbl = self.scf.mol.irreplbl

        def molbl(p):
            return str(p+1)+'('+str(irrlbl[self.mosym[p]])+')'

        # CV-MRSF: state of the two SOMOs in the core -> virtual configurations
        # and, for the triplets, the spin of the excited pair (the SOMO
        # triplet occurs with both)
        somo = ['O1^2', 'O2^2', 'singlet O1O2', 'triplet O1O2']
        cvlbl = ''
        if self.ncol is not None and self.ncol > self.nocca:
            cvlbl = ', triplet O1O2, triplet pair'
            if self.mult == 3:
                somo[3] += ', singlet pair'

        out = []
        for i in range(X.shape[1]):
            for a in range(self.nvirb):
                c = X[a, i]
                if abs(c) < thresh:
                    continue
                if i >= len(hmap):
                    k, j = divmod(i - len(hmap), nc)
                    lbl = molbl(hmap[j])+' -> '+molbl(pmap[a])+', '+somo[k]
                elif a > 1 and i < nc:
                    lbl = molbl(hmap[i])+' -> '+molbl(pmap[a])+cvlbl
                elif a == 0 and i == nc:
                    lbl = 'O1,O2 open-shell'
                elif a == 0 and i == nc+1:
                    lbl = molbl(hmap[i])+' -> '+molbl(pmap[a])+' (O2 -> O1)'
                elif a == 1 and i == nc:
                    lbl = molbl(hmap[i])+' -> '+molbl(pmap[a])+' (O1 -> O2)'
                else:
                    lbl = molbl(hmap[i])+' -> '+molbl(pmap[a])
                out.append((c, lbl))

        out.sort(key=lambda t: -abs(t[0]))
        return out

    #
    def bitci_mrci(self):
        """MRSF objects have no bitci wave function: used by Spinorbit
        and Dyson, which are not supported for MRSF-TDDFT (Transition and
        Overlap dispatch to the MRSF library through tdm_sym/overlap_sym)"""
        sys.exit('\n ERROR: Spinorbit/Dyson sections are not yet '
                 'supported for MRSF-TDDFT objects (label = '
                 +str(self.label)+')')

    def bitci_ref(self):
        return self.bitci_mrci()

    #
    def tdm_sym(self, ket, trans_list_sym, rep='adiabatic'):
        """
        1-TDMs <bra=self|E_pq|ket> for the (bra_irrep, ket_irrep)-blocked
        list of state pairs trans_list_sym; same layout as
        graci.interfaces.bitci.mrci_1tdm.tdm
        """
        if type(ket).__name__ != 'Mrsftddft':
            sys.exit('\n ERROR: MRSF transition densities require two '
                     'Mrsftddft objects')
        if 'cv-mrsf' in (self.variant, ket.variant):
            sys.exit('\n ERROR: transition densities are not available yet for '
                     'variant = cv-mrsf')
        if np.any(self.mos != ket.mos):
            sys.exit('\n ERROR: MRSF transition densities require the '
                     'same MOs for the bra and ket objects')

        return mrsf_density.tdm(self, ket, trans_list_sym, rep)

    #
    def overlap_sym(self, ket, trans_list_sym, method='exact', align=True, rep='adiabatic'):
        """
        overlaps <bra=self|ket> between the states of this object and those
        of another Mrsftddft object ket (in general at another geometry) for
        the (bra_irrep, ket_irrep)-blocked list of state pairs
        trans_list_sym; same layout as
        graci.interfaces.bitci.wf_overlap.overlap. method = 'exact'
        (determinant-factorised two-index determinants, no truncation) or
        'tlf0' | 'tlf1' | 'tlf2' (truncated Leibniz formula, JCTC 15, 882
        (2019)); align: align the ket MOs to the bra MOs within each orbital
        class before the evaluation.
        Returns (overlap list, ierr).
        """
        if type(ket).__name__ != 'Mrsftddft':
            sys.exit('\n ERROR: MRSF overlaps require two Mrsftddft objects')
        if 'cv-mrsf' in (self.variant, ket.variant):
            sys.exit('\n ERROR: overlaps are not available yet for variant = cv-mrsf')
        for attr in ('nmo', 'nocca', 'nvirb', 'nel'):
            if getattr(self, attr) != getattr(ket, attr):
                sys.exit('\n ERROR: MRSF overlaps require bra and ket objects '
                         'with the same MO space and reference occupation '
                         'pattern (' + attr + ' differs)')
        return mrsf_overlap.overlap(self, ket, trans_list_sym, method, align, rep)
