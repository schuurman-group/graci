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
from pyscf import mcscf, fci, lib
from pyscf.tools import molden
from pyscf.scf import stability
import scipy.linalg as la

# cache of rebuilt PySCF objects (never stored on the Scf objects themselves)
_pyscf_cache = {}
# the packed AO DF tensor of the last SCF run per label (geometry hash,
# array): reused by the MO integral transformation of the same geometry
_df_cache = {}

class Casscf:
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
        #self.lvl_shift      = None
        self.verbose        = True
        self.restart        = False
        self.chkfile        = None
        self.damp_fac       = None
        self.mult           = 0 ## need SS value
        self.charge         = 0
        self.grid_level     = 2
        self.conv_tol       = 1e-8
        ## CASSCF-specific parameters
        self.degeneracy          = 1
        self.highspin_guess      = False ## For 3D transition metal
        self.ncas                = 0     # number of active electrons
        self.fix_spin            = True
        self.nelecas             = [0,0] # active alpha/beta electrons
        #self.nelecas_a            = 0
        #self.nelecas_b            = 0
        ## Other
        self.conv_tol_grad  = None
        self.mol_label      = 'default'
        self.guess_label    = None
        self.direct_scf     = True
        self.chk_stable     = [False, False]
        # SCF engine: 'pyscf' or 'native' (GRaCI's libscf)
        self.backend        = 'pyscf'
        # memory (GB) for the AO-value cache of the native backend
        self.mem_budget     = 2.0

        # computed quantities
        self.mol          = None
        self.nel          = None
        self.energy       = None
        self.orbs         = None
        self.orb_occ      = None
        self.natorb_occ   = None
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
            output.print_casscf_header(self)

        # write the Cartesian coordinate to the log file
        if self.verbose:
            output.print_coords(self.mol.crds, self.mol.asym)
            
        # this is just to tell user the nature of the auxiliary basis
        if self.mol.use_df:
            # tell user what RI basis if ri_basis is not set
            self.auxbasis = self.mol.ri_basis

        # run the SCF calculation
        backend = str(self.backend).lower()
        if backend not in ('pyscf', 'native'):
            sys.exit('\n $scf backend = '+str(self.backend)+
                     ' not recognised (pyscf | native)\n')

        if backend == 'native':
            raise NotImplementedError("Native SCF not supported for CASSCF.")
            # catch the use of XC functional aliases
            #try:
            #    self.xc = functionals.aliases[self.xc.lower()]
            #except:
            #    pass
            #res = scf_native.run(self, pymol, guess)
            #self.scf_info = res['info']
            #if not res['converged']:
            #    if self.verbose:
            #        output.print_message('native SCF not converged in '+
            #                             str(self.scf_info['cycles'])+' cycles')
            #    return None
            #self.energy    = res['e_tot']
            #self.orbs      = self.phase_convention(res['mo_coeff'])
            #self.orb_occ   = res['mo_occ']
            #self.orb_ener  = res['mo_energy']
            #self.nmo       = len(self.orb_occ)
            #self.naux      = res['naux']
            #_df_cache[self.label] = (self.geom_hash(), res['cderi'])
        ## Load directly from PySCF Checkpoint File
        if self.chkfile is not None:
            chkfile = self.chkfile + '.h5'
            chkmol = lib.chkfile.load_mol(chkfile)
            chkmol, chkdata = mcscf.chkfile.load_mcscf(chkfile)
            #mo_coeff = mc_data['mo_coeff']
            #mo_energy = mc_data['mo_energy']
            #ci = mc_data['ci']
            #e_tot = mc_data['e_tot']
            ncas = chkdata['ncas']
            nelecas = chkdata['nelecas']
            scf_pyscf = mcscf.CASSCF(scf.ROHF(chkmol),
                                     ncas=chkdata['ncas'],
                                     nelecas=chkdata['nelecas'])
            if self.degeneracy > 1:
                wts = np.ones(self.degeneracy)/self.degeneracy
                wts = wts.tolist()
                scf_pyscf.state_average_(wts)
            scf_pyscf.update_from_chk(chkfile)
            scf_pyscf.ci = list(scf_pyscf.ci) # convert array back to list of vectors
            # total energy
            self.energy    =  scf_pyscf.e_tot
            # extract orbitals, occupations and energies
            self.orbs      = self.phase_convention(scf_pyscf.mo_coeff)
            # orb_occ are the MO occupation numbers
            nat_occ = scf_pyscf.cas_natorb(verbose=0)[2]
            occ = np.zeros(nat_occ.shape)
            nelec = np.ones(2)*scf_pyscf.ncore + scf_pyscf.nelecas
            occ[0:int(nelec[0])] += 1
            occ[0:int(nelec[1])] += 1
            self.orb_occ       =  occ
            self.natorb_occ    = nat_occ
            # orb_ener is the array of MO energies
            self.orb_ener  = scf_pyscf.mo_energy
            # number of MOs
            #self.nmo       = len(scf_pyscf.mo_occ)
            self.nmo       = len(self.orb_occ)
            # number of auxiliary AOs
            if (self.mol.use_df and hasattr(scf_pyscf, 'with_df')):
                self.naux  = int(scf_pyscf.with_df.auxmol.nao_nr())
        else:
            scf_pyscf = self.run_pyscf(pymol, guess)
            if scf_pyscf is None:
                return None

            # extract orbitals, occupations and energies
            self.orbs      = scf_pyscf.mo_coeff
            # orb_occ are the MO occupation numbers
            self.orb_occ   = scf_pyscf.mo_occ
            self.natorb_occ    = scf_pyscf.nat_occ #cas_natorb(verbose=0)[2]
            #self.orb_occ    = scf_pyscf.cas_natorb()[2] ## natural orbital occ.
            # orb_ener is the array of MO energies
            self.orb_ener  = scf_pyscf.mo_energy
            # number of MOs
            #self.nmo       = len(scf_pyscf.mo_occ)
            self.nmo       = len(self.orb_occ)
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
            output.print_casscf_summary(self)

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
            output.print_casscf_header(self)

        # print the summary of the output to file
        if self.verbose:
            output.print_casscf_summary(self)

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
        #try:
        #    self.xc = functionals.aliases[self.xc.lower()]
        #except:
        #    pass

        spin = self.mult - 1
        mf = scf.ROHF(pymol)
        #1. High-spin ROHF guess
        if self.highspin_guess:
            mol_guess = pymol.copy()
            mol_guess.spin = spin + 4
            mf_guess = scf.ROHF(mol_guess)
            mf_guess.diis_start_cycle = 5
            mf_guess.level_shift = 0.5
            #mf_guess.max_cycle = 100
            #mf_guess.conv_tol = 1e-07
            #mf_guess.run()
        else:
            mol_guess = pymol.copy()
            mf_guess = mf #.run()
        mf_guess.max_cycle = 150
        mf_guess.conv_tol = 1e-09
        # Other settings
        if self.mol.use_df:
            mf_guess.density_fit(auxbasis = self.mol.ri_basis)
        if self.diag_method.lower() == 'soscf':
            mf_guess = mf_guess.newton()
        mf_guess.run()

        #2. Set up State-Averaging
        #nelecas = (self.nelecas_a, self.nelecas_b)
        nelecas = self.nelecas
        mc = mcscf.CASSCF(mf_guess, self.ncas, nelecas)
        #mc = mf.CASSCF(self.ncas, nelecas)
        mc.canonicalization = True # need this to get MO energies
        # lock pure spin state
        mc.fcisolver = fci.direct_spin1.FCI(pymol)
        mc.fcisolver.spin = spin
        if self.fix_spin:
            #mc.fcisolver = fci.direct_spin1.FCI(pymol)
            #mc.fcisolver.spin = spin
            spin_square = (self.mult**2 - 1)/4
            mc.fix_spin_(ss=spin_square)
        if self.degeneracy > 1:
            # State-average equally over the degenerate roots
            wts = np.ones(self.degeneracy)/self.degeneracy
            wts = wts.tolist()
            mc.state_average_(wts)
        # Other settings
        if self.mol.use_df:
            #df_str = '.density_fit(auxbasis = self.mol.ri_basis)'
            mc = mc.density_fit(auxbasis = self.mol.ri_basis)
        if self.diag_method.lower() == 'soscf':
            #diag_str = '.newton()'
            mc = mc.newton()

        # convergence threshold
        mc.conv_tol = self.conv_tol
        if self.conv_tol_grad is not None:
            mc.conv_tol_grad = float(self.conv_tol_grad)
        # Set tighter threshold for CASCI
        mc.max_cycle_micro = 8
        mc.fcisolver.conv_tol = 1e-08
        mc.fcisolver.max_cycle = 150
        mc.fcisolver.lindep = 1e-14

        # set the integral file names
        #if hasattr(mf, 'with_df'):
        #    aoint_file = '2e_eri_'+str(self.label).strip()+'.h5'
        #    if not self.mol.use_df: 
        #        mf.with_df = None

        # set the dynamic level shift, if request
        #if self.lvl_shift is not None:
        #    scf.addons.dynamic_level_shift_(mf,
        #                              factor=float(self.lvl_shift))

        # set the maximum number of iterations
        mc.max_cycle = self.max_iter

        # default chkfile name based on object label name
        #mf.chkfile = self.make_chkfile_name(self.label)

        # SCF CONVERGENCE OPTIONS
        if self.diag_method.lower() in self.valid_method \
              and self.diag_method.lower() != 'soscf':
            mc.DIIS = eval('scf.'+self.diag_method.upper())
        if self.diis_space > 0:
            mc.diis_space = self.diis_space
        # when to start diis cycle
        if self.damp_fac is not None:
            mc.damp = self.damp_fac
        if self.diis_start is not None:
            mc.diis_start_cycle = self.diis_start

        # if this is an atom: preserve spherical symmetry
        #if self.mult != 1:
        #    mf = scf.addons.frac_occ(mf)
        # density_fit() switches direct_scf off on purpose: the incremental
        # Fock build passes dm - dm_last, which carries no mo_coeff/mo_occ
        # tags, so the DF exchange falls back to the dense O(naux nao^3)
        # path instead of the O(naux nao^2 nocc) occupied-orbital form.
        # Only apply the user setting for conventional integrals.
        if not self.mol.use_df:
            mc.direct_scf = self.direct_scf

        # Run CASSCF / SA-CASSCF
        e_tot, e_cas, ci, mo_coeff, mo_energy = mc.kernel()
        self.energy = e_tot
        nat_occ = mc.cas_natorb(verbose=0)[2]  # Natural occupation numbers of the active orbitals
        mc.nat_occ = nat_occ
        occ = np.zeros(nat_occ.shape)
        nelec = np.ones(2)*mc.ncore + mc.nelecas
        occ[0:int(nelec[0])] += 1
        occ[0:int(nelec[1])] += 1
        mc.mo_occ = occ
        # number of SCF cycles (reported by the MECI optimiser per step)
        self.scf_info = {'cycles': int(getattr(mc, 'cycles', 0))}

        # if not converged, kill things
        if not mc.converged:
            return None

        # check stability
        if any(self.chk_stable):
            mo_i, mo_e, stbl_i, stbl_e = mc.stability(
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

                dm1 = mc.make_rdm1(new_mo, mc.mo_occ)
                mc  = mc.run(dm1)
                self.energy = mc.e_tot
                mo_i, mo_e, stbl_i, stbl_e = mc.stability(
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
        mc.mo_coeff = self.phase_convention(mc.mo_coeff)

        # keep the AO DF tensor of the SCF (when PySCF holds it in memory)
        # for the MO integral transformation of this geometry
        if self.mol.use_df and hasattr(mc, 'with_df'):
            cderi = getattr(mc.with_df, '_cderi', None)
            if isinstance(cderi, np.ndarray):
                _df_cache[self.label] = (self.geom_hash(), cderi)
        mf.mo_occ = mc.mo_occ
        mf.nat_occ = mc.nat_occ
        mf.mo_coeff = mc.mo_coeff
        mf.mo_energy = mc.mo_energy

        #ene, vec = mf.eig(mf.get_fock(), mf.get_ovlp() )
        #ene, vec = la.eigh(mf.get_fock(), mf.get_ovlp() )
        #mf.mo_energy = ene
        #mf.mo_coeff = vec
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
        run of this label at the current geometry, or None"""
        entry = _df_cache.get(self.label)
        if entry is None or entry[0] != self.geom_hash():
            return None
        return entry[1]

    #
    def spin_fock(self, mf):
        """
        returns (fock_ao, hyb): the alpha/beta spin Fock matrices of the
        converged PySCF object mf as an array of shape (2, nao, nao), and
        the (omega, alpha, hyb) coefficients of the functional
        """
        #dm = mf.make_rdm1()
        f = mf.get_fock()
        #f  = mf.get_fock(mo_coeff=None, ci=None, casdm1=None, eris=None)
        fa = getattr(f, 'focka', None)
        if fa is None:
            fa = fb = np.asarray(f)
        else:
            fb = f.fockb

        ## Get Spin-Fock The Proper Way
        #dm1a, dm1b = mf.make_rdm1s()
        #vj, vk = mf.get_jk(mf.mol, (dm1a, dm1b))
        #hcore = mf.get_hcore()
        #fa = hcore + vj[0] + vj[1] - vk[0]
        #fb = hcore + vj[0] + vj[1] - vk[1]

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
        caller
        """
        from graci.interfaces.grid.grid import GraciGrids
        mf.grids = GraciGrids(mf.mol, partition=str(self.grid_partition).lower(),
                              step=str(self.grid_step).lower(), adjust=str(self.grid_adjust).lower(),
                              shells=int(self.grid_shells))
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

