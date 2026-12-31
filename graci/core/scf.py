"""
Module for computing HF or KS-DFT orbitals and energies
Initial pass, at least, will employ PySCF
"""

import os
import sys
import h5py
import hashlib
import copy
import numpy as np
import graci.core.params as params
import graci.core.orbitals as orbitals
import graci.io.output as output
import graci.utils.timing as timing
import graci.core.solvents as solvents
import graci.core.functionals as functionals
import graci.interfaces.scf.scf_native as scf_native
from pyscf import gto, scf, dft, symm, df
from pyscf.tools import molden
from pyscf.scf import stability

# cache of rebuilt PySCF objects (never stored on the Scf objects themselves)
_pyscf_cache = {}
# the packed AO DF tensor of the last SCF run per label (geometry hash,
# array): reused by the MO integral transformation of the same geometry.
# None in place of the array: not built yet (the native backend used its
# symmetry-blocked tensor), Scf.df_tensor builds it on request
_df_cache = {}

class Scf:
    """Class constructor for SCF object"""
    def __init__(self):
        # user defined input paramaters
        self.xc             = 'hf'
        self.print_orbitals = False
        self.label          = 'default'
        self.init_guess     = 'minao'
        self.diag_method    = 'cdiis'
        self.max_iter       = 50
        self.diis_start     = None
        self.diis_method    = None
        self.diis_space     = 14
        self.lvl_shift      = None
        self.verbose        = True 
        self.restart        = False
        self.damp_fac       = None
        self.mult           = 0
        self.charge         = 0
        self.grid_level     = 2
        # quadrature partition (libgrid): the local 'delaunay' cells and
        # weights of Gill & Tsoukalas (O(N) in the grid points, default) or
        # 'becke'; step function 'b3' (Becke) or 'g8'; atomic size
        # adjustment 'treutler', 'becke', 'none'
        self.grid_partition = 'delaunay'
        self.grid_step      = 'b3'
        self.grid_adjust    = 'treutler'
        # neighbour shells of the Delaunay partition (1 = the paper's lists;
        # 2 adds the neighbours of neighbours, needed for planar molecules)
        self.grid_shells    = 2
        # native backend: XC quadrature on the symmetry-unique grid points
        # (one point per orbit of the point group; needs use_sym); false:
        # the full grid, as without symmetry. Also read, with either
        # backend, by the MRSF-TDDFT sections that are built on this SCF
        self.grid_symmetry  = True
        # native backend: gradient integrals over the symmetry-unique atom
        # pairs and triples only (petite list; needs use_sym); false: all
        # of them, as without symmetry. Also read by the MRSF-TDDFT
        # gradients that are built on this SCF
        self.grad_symmetry  = True
        # native backend: J and K in the basis of the symmetry-adapted
        # functions, with a DF tensor that the library builds block by
        # block (needs use_sym); false: PySCF's DF tensor, as without
        # symmetry
        self.jk_symmetry    = True
        self.x2c            = False
        self.conv_tol       = 1e-8
        # orbital-gradient convergence threshold (None: PySCF's default,
        # sqrt(conv_tol)); a tighter value removes the orbital noise that
        # limits the reproducibility of post-SCF energies and gradients
        self.conv_tol_grad  = None
        self.cosmo          = False
        self.solvent        = None
        self.mol_label      = 'default'
        self.guess_label    = None
        self.direct_scf     = True
        self.chk_stable     = [False, False]
        # SCF engine: 'native' (GRaCI's libscf, default) or 'pyscf' (needed
        # for what scf_native.check_input lists: cosmo, x2c, conventional
        # integrals, chk_stable, other convergence methods than cdiis,
        # meta-GGA and range-separated functionals)
        self.backend        = 'native'
        # memory (GB) for the AO-value cache of the native backend
        self.mem_budget     = 2.0
        # nuclear gradient of the SCF energy (native backend only), with
        # the response of the quadrature grid (points and weights move
        # with the atoms) for DFT
        self.gradient       = False
        self.grid_response  = True
        # analytic nuclear Hessian of the SCF energy (native backend only),
        # with the grid response as for the gradient, and the threshold of
        # its linear equations (None: scf_hess.HESS_TOL)
        self.hessian        = False
        self.hess_tol       = None
        
        # computed quantities
        self.mol          = None 
        self.nel          = None
        self.energy       = None
        self.orbs         = None
        self.orb_occ      = None
        self.orb_ener     = None
        self.orb_irrep    = []
        self.orb_sym      = []
        self.nmo          = 0
        self.nao          = 0
        self.naux         = 0
        self.rdm_ao       = None
        self.auxbasis     = None 
        # alpha/beta spin Fock matrices in the AO basis, shape (2, nao, nao)
        # (needed by MRSF-TDDFT; both equal for closed-shell references)
        self.fock_ao      = None
        # (omega, alpha, hyb) range-separation/hybrid coefficients of the
        # functional in the PySCF convention; (0., 0., 1.) for HF
        self.hyb          = None
        # native backend: cycles, final gradient norm, timings
        self.scf_info     = None
        # nuclear gradient (natm, 3), Hartree/Bohr, in the frame of the
        # PySCF molecule, and its timings/diagnostics
        self.grad         = None
        self.grad_info    = None
        # nuclear Hessian (3 natm, 3 natm), Hartree/Bohr^2, coordinates
        # x1 y1 z1 x2 ..., same frame, and its timings/diagnostics
        self.hess         = None
        self.hess_info    = None
        # derivatives of the dipole moment with respect to the same
        # coordinates (3 natm, 3), e (made with the Hessian)
        self.dip_grad     = None

        # class variables
        self.valid_grids  = ['sg1_prune']
        self.valid_guess  = ['minao','1e','atom','huckel','vsap']
        self.valid_method = ['soscf', 'cdiis', 'ediis','adiis']

# Required functions #######################################################

    def copy(self):
        """create of deepcopy of self"""
        new = Scf()

        var_dict = {key:value for key,value in self.__dict__.items() 
                   if not key.startswith('__') and not callable(key)}

        for key, value in var_dict.items():
            if type(value).__name__ in params.valid_objs:
                setattr(new, key, value.copy())
            else:
                setattr(new, key, copy.deepcopy(value))

        return new

    @timing.timed
    def run(self, mol, guess):
        """compute the DFT energy and KS orbitals"""
        
        # a new SCF run of this label replaces the cached PySCF objects
        # and DF tensor of the previous one (they would accumulate over
        # the steps of a dynamics run)
        for key in [k for k in _pyscf_cache if k[0] == self.label]:
            del _pyscf_cache[key]
        _df_cache.pop(self.label, None)

        # set the GRaCI mol object
        self.mol = mol
       
        # the charge and multiplity of the scf sections
        # overwrites the mult/charge of the mol object
        #----------------------------------------------------

        # set the charge and multiplicity to the appropriate
        # values for this object
        self.mol.charge = self.charge

        # pyscf spin = 2*S
        self.mol.mult   = self.mult

        # build the PySCF molecule object 
        self.mol.run()

        # save the number of electrons
        self.nel = self.mol.pymol().nelectron

        # returns the PySCF molecule object needed to run SCF
        pymol = self.mol.pymol()

        # set the verbosity of the output
        if self.verbose:
            pymol.verbose = 4 
        else:
            pymol.verbose = 0

        # print standard header 
        if self.verbose:
            output.print_scf_header(self)

        # write the Cartesian coordinate to the log file
        if self.verbose:
            output.print_coords(self.mol.crds, self.mol.asym)
            output.print_orientation(self.mol)
            
        # this is just to tell user the nature of the auxiliary basis
        if self.mol.use_df:
            # tell user what RI basis if ri_basis is not set
            self.auxbasis = self.mol.ri_basis

        # run the SCF calculation
        backend = str(self.backend).lower()
        if backend not in ('pyscf', 'native'):
            sys.exit('\n $scf backend = '+str(self.backend)+
                     ' not recognised (native | pyscf)\n')
        if self.gradient and backend != 'native':
            sys.exit('\n $scf gradient = true needs backend = native\n')
        if self.hessian and backend != 'native':
            sys.exit('\n $scf hessian = true needs backend = native\n')
        self.grad, self.grad_info = None, None
        self.hess, self.hess_info, self.dip_grad = None, None, None

        if backend == 'native':
            # catch the use of XC functional aliases
            try:
                self.xc = functionals.aliases[self.xc.lower()]
            except:
                pass
            res = scf_native.run(self, pymol, guess)
            self.scf_info = res['info']
            if not res['converged']:
                if self.verbose:
                    output.print_message('native SCF not converged in '+
                                         str(self.scf_info['cycles'])+' cycles')
                return None
            self.energy    = res['e_tot']
            self.orbs      = self.phase_convention(res['mo_coeff'])
            self.orb_occ   = res['mo_occ']
            self.orb_ener  = res['mo_energy']
            self.nmo       = len(self.orb_occ)
            self.naux      = res['naux']
            self.grad      = res.get('grad')
            self.grad_info = res.get('grad_info')
            self.hess      = res.get('hess')
            self.hess_info = res.get('hess_info')
            self.dip_grad  = res.get('dip_grad')
            _df_cache[self.label] = (self.geom_hash(), res['cderi'])
        else:
            scf_pyscf = self.run_pyscf(pymol, guess)
            if scf_pyscf is None:
                return None

            # extract orbitals, occupations and energies
            self.orbs      = scf_pyscf.mo_coeff
            # orb_occ are the MO occupation numbers
            self.orb_occ   = scf_pyscf.mo_occ
            # orb_ener is the array of MO energies
            self.orb_ener  = scf_pyscf.mo_energy
            # number of MOs
            self.nmo       = len(scf_pyscf.mo_occ)
            # number of auxiliary AOs
            if (self.mol.use_df and hasattr(scf_pyscf, 'with_df')):
                self.naux  = int(scf_pyscf.with_df.auxmol.nao_nr())

        # number of electrons
        self.nel       = pymol.nelectron

        # orb_sym are the symmetry labels 
        if pymol.symmetry:
            #orb_irrep are the string irrep labels - easier for check-
            #pointing if a list rather than numpy array of strings.
            self.orb_irrep = symm.label_orb_symm(pymol, pymol.irrep_name,
                                pymol.symm_orb, self.orbs).tolist()
            #orb sym are the integer indices of the irreps
            self.orb_sym   = symm.label_orb_symm(pymol, pymol.irrep_id,
                                pymol.symm_orb, self.orbs)
        else:
            self.orb_irrep = ['a'] * len(self.orbs)
            self.orb_sym   = [0] * len(self.orbs)

        # construct density matrix
        occmos = self.orbs[:,self.orb_occ>0]
        self.rdm_ao = occmos @ np.diag(self.orb_occ[self.orb_occ>0]) @ occmos.T 

        # alpha/beta spin Fock matrices and hybrid coefficients (the
        # native backend returns them at the final density)
        if backend == 'native':
            self.fock_ao, self.hyb = res['fock_ao'], res['hyb']
        else:
            self.fock_ao, self.hyb = self.spin_fock(scf_pyscf)

        # print the summary of the output to file
        if self.verbose:
            output.print_scf_summary(self)
            if self.grad is not None:
                output.print_scf_gradient(self)
            if self.hess is not None:
                output.print_scf_hessian(self)

        # write the Molden file if requested
        if self.print_orbitals:
            orbitals.export_orbitals('mos_molden', self.mol, self.orbs,
                                     orb_sym=self.orb_irrep,
                                     orb_occ=self.orb_occ,
                                     orb_ener=self.orb_ener,
                                     orb_dir='scf.'+str(self.label), 
                                     cart=True)
        
        return self.energy

    #
    def load(self):
        """load is called on a restart to export orbitals
           and print summary/orbital information"""

        # construct the molecule object
        pymol = self.mol.pymol()

        # seit the verbosity of the output
        if self.verbose:
            pymol.verbose = 4
        else:
            pymol.verbose = 0

        # print header info even on a restart
        if self.verbose:
            output.print_scf_header(self)

        # print the summary of the output to file
        if self.verbose:
            output.print_scf_summary(self)
            if getattr(self, 'grad', None) is not None:
                output.print_scf_gradient(self)
            if getattr(self, 'hess', None) is not None:
                output.print_scf_hessian(self)

        # write the Molden file if requested
        if self.print_orbitals:
            orbitals.export_orbitals('mos_molden', self.mol, self.orbs, 
                                     orb_sym=self.orb_irrep, 
                                     orb_ener=self.orb_ener, 
                                     orb_dir='Scf.'+str(self.label), 
                                     cart=True)
        return

    #
    def n_states(self):
        """return number of states optmizied, i.e. 1"""
        return 1

    #
    def n_states_sym(self, irrep):
        """number of states computed"""

        if irrep == self.state_sym:
            return 1
        else:
            return 0

    #
    def energy(self):
        """return the energy of state 'state'"""

        return self.energy

    #
    def rdm1(self, basis='mo'):
        """return the density matrix for state i"""
        
        if basis == 'mo':
            return np.diag(self.orb_occ) 
        else:
            return self.rdm_ao

    #
    def natural_orbs(self, basis='ao'):
        """return hf orbitals"""

        if basis == 'ao':
            return self.orbs
        else:
            return np.identity(self.nmo)

    #
    @timing.timed
    def run_pyscf(self, pymol, guess):
        """run a PySCF HF/KSDFT computation"""

        # catch the use of XC functional aliases
        try:
            self.xc = functionals.aliases[self.xc.lower()]
        except:
            pass

        # function handle string
        if self.xc == 'hf':
            class_str  = 'scf'
            method_str = 'HF'
        else:
            class_str  = 'dft'
            method_str = 'KS'

        if self.mol.mult == 1:
            method_str = 'R'+method_str
        else:
            method_str = 'RO'+method_str

        if self.x2c:
            rel_str = '.x2c()'
        else:
            rel_str = ''

        if self.mol.use_df:
            df_str = '.density_fit(auxbasis = self.mol.ri_basis)'
        else:
            df_str=''

        if self.diag_method.lower() == 'soscf':
            diag_str = '.newton()'
        else:
            diag_str = ''

        if self.cosmo:
            func_str = 'pymol.'+method_str+'(xc=\''+self.xc+'\')' \
                + rel_str + diag_str + df_str + '.DDCOSMO()'
        else:
            func_str = class_str+'.'+method_str \
                +'(pymol)' + rel_str + diag_str + df_str

        # instantiate the scf/dft class object        
        mf = eval(func_str)

        # COSMO solvent dielectric constant
        if self.cosmo:
            mf.with_solvent.eps = solvents.dielectric[self.solvent]
            
        if self.xc != 'hf':
            # set the XC functional
            mf.xc = self.xc
        
            # set the quadrature grids (libgrid)
            self.make_grids(mf)

        # convergence threshold
        mf.conv_tol = self.conv_tol
        if self.conv_tol_grad is not None:
            mf.conv_tol_grad = float(self.conv_tol_grad)
            
        # set the integral file names
        #if hasattr(mf, 'with_df'):
        #    aoint_file = '2e_eri_'+str(self.label).strip()+'.h5'
        #    if not self.mol.use_df: 
        #        mf.with_df = None

        # set the dynamic level shift, if request
        #if self.lvl_shift is not None:
        #    scf.addons.dynamic_level_shift_(mf,
        #                              factor=float(self.lvl_shift))
        if self.lvl_shift is not None:
            #mf.level_shift = self.lvl_shift    
            mf.conv_check  = False
            scf.addons.dynamic_level_shift_(mf, factor=self.lvl_shift)

        # set the maximum number of iterations
        mf.max_cycle = self.max_iter

        # default chkfile name based on object label name
        #mf.chkfile = self.make_chkfile_name(self.label)
      
        # how to define initial guess orbitals
        if guess == None:

            dm = None

            # check if a restart file exists, if so, use same chkfile
            # name
            init_mos = self.make_chkfile_name(self.init_guess)
            
            # if restart file exists, use orbitals from that as
            # a guess
            if os.path.exists(init_mos):
                #dm = dft.roks.init_guess_by_chkfile(pymol, init_mos)
                mf.init_guess = 'chkfile'
                mf.chkfile = init_mos

            # else use user-specified init guess algorithm
            elif self.init_guess in self.valid_guess:
                mf.init_guess = self.init_guess

        # use scf object passed to run
        else:
            #dm = guess.rdm_ao 
            dm = self.guess_dm(guess)

        # SCF CONVERGENCE OPTIONS
        if self.diag_method.lower() in self.valid_method \
              and self.diag_method.lower() != 'soscf':
            mf.DIIS = eval('scf.'+self.diag_method.upper())
        if self.diis_space > 0:
            mf.diis_space = self.diis_space
        # when to start diis cycle
        if self.damp_fac is not None:
            mf.damp = self.damp_fac
        if self.diis_start is not None:
            mf.diis_start_cycle = self.diis_start

        # if this is an atom: preserve spherical symmetry
        #if self.mult != 1:
        #    mf = scf.addons.frac_occ(mf)
        # density_fit() switches direct_scf off on purpose: the incremental
        # Fock build passes dm - dm_last, which carries no mo_coeff/mo_occ
        # tags, so the DF exchange falls back to the dense O(naux nao^3)
        # path instead of the O(naux nao^2 nocc) occupied-orbital form.
        # Only apply the user setting for conventional integrals.
        if not self.mol.use_df:
            mf.direct_scf = self.direct_scf

        # run the scf computation
        self.energy = mf.kernel(dm0=dm)
        # number of SCF cycles (reported by the MECI optimiser per step)
        self.scf_info = {'cycles': int(getattr(mf, 'cycles', 0))}
       
        # if not converged, kill things
        if not mf.converged:
            return None

        # check stability
        if any(self.chk_stable):
            mo_i, mo_e, stbl_i, stbl_e = mf.stability(
                                            return_status=True,
                                            external=self.chk_stable[1])
            # this should be cleaned up: if we're not checking for 
            # external instabilities, set stbl_e to True so mo_e is 
            # never taken
            if not self.chk_stable[1]:
                stbl_e = True

            chk_iter = 1
            while (not all([stbl_i, stbl_e]) and chk_iter <= 3):
                if self.verbose:
                    output.print_message('Orbital instability found.' + 
                              ' Re-optimizing, attempt '+str(chk_iter))

                if not stbl_i:
                    new_mo = mo_i
                else:
                    new_mo = mo_e[0]

                dm1 = mf.make_rdm1(new_mo, mf.mo_occ)
                mf  = mf.run(dm1)
                self.energy = mf.e_tot
                mo_i, mo_e, stbl_i, stbl_e = mf.stability(
                                            return_status=True, 
                                            external=self.chk_stable[1])

                if not self.chk_stable[1]:
                    stbl_e = True

                chk_iter += 1
          
            # if stable orbitals not found, return None
            if not all([stbl_i, stbl_e]):
                if self.verbose:
                    output.print_message('Stable Orbitals not found '
                     'after ' + str(chk_iter) + ' attempts. Continuing')
                #return None 

        # MO phase convention
        mf.mo_coeff = self.phase_convention(mf.mo_coeff)

        # keep the AO DF tensor of the SCF (when PySCF holds it in memory)
        # for the MO integral transformation of this geometry
        if self.mol.use_df and hasattr(mf, 'with_df'):
            cderi = getattr(mf.with_df, '_cderi', None)
            if isinstance(cderi, np.ndarray):
                _df_cache[self.label] = (self.geom_hash(), cderi)

        return mf

    #
    def phase_convention(self, mo_coeff):
        """MO phase convention: positive dominant coefficients; for
        degenerate coefficients, the first occurrence (essential for
        diabatisation runs)"""
        abs_coeff = np.abs(mo_coeff)
        max_abs   = abs_coeff.max(axis=0, keepdims=True)
        # argmax on a boolean array returns the index of the first True
        indx      = (abs_coeff > max_abs - 1e-6).argmax(axis=0)
        dominant  = mo_coeff[indx, np.arange(mo_coeff.shape[1])]
        return mo_coeff * np.where(dominant < 0., -1.0, 1.0)

    #
    def geom_hash(self):
        """hash of the current geometry"""
        return hashlib.blake2b(np.ascontiguousarray(self.mol.crds, dtype=float).tobytes(),
                               digest_size=16).hexdigest()

    #
    def df_tensor(self):
        """the packed AO DF tensor (naux, nao(nao+1)/2) of the last SCF
        run of this label at the current geometry, or None. After a native
        SCF with the symmetry-blocked tensor it is built here, on the
        first request"""
        entry = _df_cache.get(self.label)
        if entry is None or entry[0] != self.geom_hash():
            return None
        if entry[1] is None:
            entry = (entry[0], scf_native.df_tensor(self.pyscf_obj()))
            _df_cache[self.label] = entry
        return entry[1]

    #
    def spin_fock(self, mf):
        """
        returns (fock_ao, hyb): the alpha/beta spin Fock matrices of the
        converged PySCF object mf as an array of shape (2, nao, nao), and
        the (omega, alpha, hyb) coefficients of the functional
        """
        dm = mf.make_rdm1()
        # the method of the class: lvl_shift replaces that of the object by
        # a function that needs all its arguments
        f  = type(mf).get_fock(mf, dm=dm)
        fa = getattr(f, 'focka', None)
        if fa is None:
            fa = fb = np.asarray(f)
        else:
            fb = f.fockb
        fock_ao = np.array([np.asarray(fa), np.asarray(fb)])

        if self.xc == 'hf':
            hyb = (0., 0., 1.)
        else:
            hyb = tuple(float(x) for x in
                        mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=mf.mol.spin))

        return fock_ao, hyb

    #
    def build_fock(self):
        """
        (re)builds the spin Fock matrices from the stored orbitals, e.g.
        for an Scf object read from a checkpoint file written before
        fock_ao existed. Rebuilds the PySCF object with the same settings
        as run_pyscf and evaluates the Fock matrices for the stored
        orbitals and occupations without re-converging.
        """
        pymol = self.mol.pymol()
        pymol.verbose = 0
        try:
            self.xc = functionals.aliases[self.xc.lower()]
        except:
            pass
        if self.xc == 'hf':
            mf = scf.RHF(pymol) if self.mol.mult == 1 else scf.ROHF(pymol)
        else:
            mf = dft.RKS(pymol) if self.mol.mult == 1 else dft.ROKS(pymol)
            mf.xc = self.xc
            self.make_grids(mf)
        if self.x2c:
            mf = mf.x2c()
        if self.mol.use_df:
            mf = mf.density_fit(auxbasis=self.mol.ri_basis)
        mf.mo_coeff  = self.orbs
        mf.mo_occ    = self.orb_occ
        mf.mo_energy = self.orb_ener
        self.fock_ao, self.hyb = self.spin_fock(mf)

        return self.fock_ao

    #
    def make_grids(self, mf):
        """
        installs the libgrid quadrature grid object (GraciGrids: PySCF's
        level tables and NWChem pruning, Becke or Delaunay partition) on
        the PySCF KS object; built lazily by PySCF or explicitly by the
        caller. The atomic grids are laid out along the grid frame of
        the molecule (Molecule.orient)
        """
        from graci.interfaces.grid.grid import GraciGrids
        mf.grids = GraciGrids(mf.mol, partition=str(self.grid_partition).lower(),
                              step=str(self.grid_step).lower(), adjust=str(self.grid_adjust).lower(),
                              shells=int(self.grid_shells),
                              frame=getattr(self.mol, 'grid_axes', None))
        mf.grids.level = self.grid_level
        mf.grids.prune = dft.nwchem_prune
        # GRACI_GRID_BUILDER=pyscf: PySCF's own grid builder (comparisons)
        mf.grids.builder = os.environ.get('GRACI_GRID_BUILDER', 'graci').lower()
        return mf.grids

    def pyscf_obj(self):
        """
        returns a PySCF SCF object with the settings of run_pyscf, holding
        the stored (converged) orbitals, occupations and orbital energies,
        with the DF and XC-grid objects built. Used by post-SCF methods
        that need PySCF machinery (gradients). The object is cached in a
        module-level dictionary rather than on self so that it never
        reaches the checkpoint file.
        """
        global _pyscf_cache
        key = (self.label, id(self),
               hashlib.blake2b(np.ascontiguousarray(self.mol.crds, dtype=float).tobytes(),
                               digest_size=16).hexdigest())
        if key in _pyscf_cache:
            # the orbitals may have been re-optimised since the object was
            # cached (MRSF stability check)
            mf = _pyscf_cache[key]
            mf.mo_coeff  = self.orbs
            mf.mo_occ    = self.orb_occ
            mf.mo_energy = self.orb_ener
            mf.e_tot     = self.energy
            return mf
        pymol = self.mol.pymol()
        pymol.verbose = 0
        try:
            self.xc = functionals.aliases[self.xc.lower()]
        except:
            pass
        if self.xc == 'hf':
            mf = scf.RHF(pymol) if self.mol.mult == 1 else scf.ROHF(pymol)
        else:
            mf = dft.RKS(pymol) if self.mol.mult == 1 else dft.ROKS(pymol)
            mf.xc = self.xc
            self.make_grids(mf)
            mf.grids.build()
        if self.x2c:
            mf = mf.x2c()
        if self.mol.use_df:
            # the DF tensor is built by PySCF on first use (the gradients
            # need only the auxiliary basis)
            mf = mf.density_fit(auxbasis=self.mol.ri_basis)
        mf.mo_coeff  = self.orbs
        mf.mo_occ    = self.orb_occ
        mf.mo_energy = self.orb_ener
        mf.e_tot     = self.energy
        mf.converged = True
        _pyscf_cache[key] = mf
        return mf

    #
    def guess_dm(self, guess):
        """
        returns the density matrix of the guess scf object
        projected onto the current AO basis
        
        adapted from the PySCF uhf.init_guess_by_chkfile function
        """
        
        # PySCF mol objects
        mol  = self.mol.mol_obj
        mol0 = guess.mol.mol_obj
       
        # current AO overlaps
        s = mol.intor_symmetric('int1e_ovlp')
    
        # guess MOs and occupations
        mo0  = guess.orbs
        occ0 = guess.orb_occ

        # projection
        mo       = scf.addons.project_mo_nr2nr(mol0, mo0, mol)
        norm     = np.einsum('pi,pi->i', mo.conj(), s.dot(mo))
        mo_coeff = mo / np.sqrt(norm)

        # construct the density matrix
        mo_occa = (occ0 > 1e-8).astype(np.double)
        mo_occb = occ0 - mo_occa
        dm      = scf.uhf.make_rdm1([mo_coeff, mo_coeff],
                                    [mo_occa, mo_occb])

        # open-shell (ROHF/ROKS) targets need the alpha and beta
        # densities: PySCF requires the same density layout in all
        # SCF iterations
        if self.mol.mult != 1:
            return np.array(dm)

        return dm[0] + dm[1]

        return dm   


    #
    def make_chkfile_name(self, label):
        """
        return a checkfile name based on object label
        """
        return 'Chkfile.Scf.'+str(label)
        
    #
    def mo_overlaps(self, other):
        """
        returns the overlaps with the MOs of another CI
        class object, 'other'
        """

        # mol objects
        mol0 = other.mol.pymol().copy()
        mol  = self.mol.pymol().copy()

        # AO overlaps
        smo  = gto.intor_cross('int1e_ovlp', mol0, mol)

        # AO-to-MO transformation
        smo  = np.matmul(np.matmul(other.orbs.T, smo), self.orbs)

        return smo

