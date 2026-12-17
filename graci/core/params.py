"""Module for storing global parameters"""

# molecule section input keywords and data types
molecule_kword =     {'xyz_file'    : str,
                      'units'       : str,
                      'basis'       : str,
                      'ri_basis'    : str,
                      'ao_cart'     : bool,
                      'use_sym'     : bool,
                      'sym_grp'     : str,
                      'use_df'      : bool,
                      'add_rydberg' : str,
                      'label'       : str}

rydano_kword =       {'xc'         : str,
                      'charge'     : int,
                      'mult'       : int,
                      'origin'     : float,
                      'contract'   : str,
                      'verbose'    : bool,
                      'nprimitive' : int,
                      'print_ano'  : bool,
                      'max_overlap': float,
                      'label'      : str}

#----------------------------------------------

# DFT section input keywords and data types
scf_kword      = {'xc'             : str,
                  'restart'        : bool,
                  'print_orbitals' : bool,
                  'verbose'        : bool,
                  'charge'         : int,
                  'mult'           : int,
                  'max_iter'       : int,
                  'init_guess'     : str,
                  'diag_method'    : str,
                  'diis_start'     : int,
                  'diis_space'     : int,
                  'lvl_shift'      : float,
                  'grid_level'     : int,
                  'grid_partition' : str,
                  'grid_step'      : str,
                  'grid_adjust'    : str,
                  'grid_shells'    : int,
                  'damp_fac'       : float,
                  'chk_stable'     : bool,
                  'conv_tol'       : float,
                  'conv_tol_grad'  : float,
                  'x2c'            : bool,
                  'cosmo'          : bool,
                  'solvent'        : str,
                  'mol_label'      : str,
                  'guess_label'    : str,
                  'backend'        : str,
                  'mem_budget'     : float,
                  'label'          : str}


# DFT section input keywords and data types
casscf_kword    = {'xc'             : str,
                  'restart'        : bool,
                  'chkfile'        : str,
                  'print_orbitals' : bool,
                  'verbose'        : bool,
                  'charge'         : int,
                  'mult'           : int,
                  'max_iter'       : int,
                  'init_guess'     : str,
                  'diag_method'    : str,
                  'diis_start'     : int,
                  'diis_space'     : int,
                  #'lvl_shift'      : float,
                  'grid_level'     : int,
                  #'grid_partition' : str,
                  #'grid_step'      : str,
                  #'grid_adjust'    : str,
                  #'grid_shells'    : int,
                  'damp_fac'       : float,
                  'chk_stable'     : bool,
                  'conv_tol'       : float,
                  'conv_tol_grad'  : float,
                  #'x2c'            : bool,
                  #'cosmo'          : bool,
                  #'solvent'        : str,
                  'degeneracy'     : int,
                  'highspin_guess' : bool,
                  'ncas'           : int,
                  'nelecas'        : int,
                  #'nelecas_a'        : int,
                  #'nelecas_b'        : int,
                  'fix_spin'       : bool,
                  'mol_label'      : str,
                  'guess_label'    : str,
                  'backend'        : str,
                  'mem_budget'     : float,
                  'label'          : str}

# MRCI section input keywords and data types
dftmrci_kword  = {'mult'           : int,
                  'charge'         : int,
                  'nstates'        : int,
                  'order'          : int,
                  'hamiltonian'    : str,
                  'hparam'         : float,
                  'ras1'           : int,
                  'ras2'           : int,
                  'ras3'           : int,
                  'nhole1'         : int,
                  'nelec3'         : int,
                  'icvs'           : int,
                  'autoras'        : bool,
                  'refiter'        : int,
                  'ref_sci'        : bool,
                  'ref_prune'      : bool,
                  'guess_label'    : str,
                  'precision'      : str,
                  'prune'          : bool,
                  'prune_thresh'   : float,
                  'prune_qcorr'    : bool,
                  'prune_extra'    : int,
                  'regfac'         : float,
                  'diag_guess'     : str,
                  'diag_method'    : str,
                  'diag_tol'       : float,
                  'diag_iter'      : int,
                  'diag_blocksize' : int,
                  'diag_deflate'   : bool,
                  'print_orbitals' : bool,
                  'save_wf'        : bool,
                  'ddci'           : bool,
                  'ref_state'      : int,
                  'verbose'        : bool,
                  'mo_cutoff'      : float,
                  'scf_label'      : str,
                  'label'          : str}

# DFT/MRCI(2) section input keywords and data types
dftmrci2_kword  = {'mult'           : int,
                   'charge'         : int,
                   'truncate'       : bool,
                   'regularizer'    : str,
                   'regfac'         : float,
                   'nstates'        : int,
                   'order'          : int,
                   'hamiltonian'    : str,
                   'hparam'         : float,
                   'ras1'           : int,
                   'ras2'           : int,
                   'ras3'           : int,
                   'nhole1'         : int,
                   'nelec3'         : int,
                   'icvs'           : int,
                   'autoras'        : bool,
                   'refiter'        : int,
                   'ref_sci'        : bool,
                   'ref_prune'      : bool,
                   'guess_label'    : str,
                   'precision'      : str,
                   'diabatic'       : bool,
                   'adt_type'       : str,
                   'propagate_mos'  : bool,
                   'norm_thresh'    : float,
                   'det_thresh'     : float,
                   'print_orbitals' : bool,
                   'save_wf'        : bool,
                   'ddci'           : bool,
                   'ref_state'      : int,
                   'nbuffer'        : int,
                   'verbose'        : bool,
                   'refsel'         : str,
                   'mo_cutoff'      : float,
                   'scf_label'      : str,
                   'label'          : str}

# MRSF-TDDFT section input keywords and data types
mrsftddft_kword = {'mult'           : int,
                   'charge'         : int,
                   'nstates'        : int,
                   'extended'       : bool,
                   'ccp'            : float,
                   'fprime'         : str,
                   'ext_space'      : str,
                   'ext_model'      : str,
                   'stability'      : bool,
                   'frozen_core'    : int,
                   'exchange'       : str,
                   'precond'        : str,
                   'inner_iter'     : int,
                   'nextra'         : int,
                   'diag_tol'       : float,
                   'diag_iter'      : int,
                   'diag_maxvec'    : int,
                   'hfx'            : float,
                   'spc'            : float,
                   'conf_thresh'    : float,
                   'precision'      : str,
                   'mem_budget'     : float,
                   'vv_storage'     : str,
                   'mo_cutoff'      : float,
                   'keep_ints'      : bool,
                   'print_orbitals' : bool,
                   'ref_state'      : int,
                   'verbose'        : bool,
                   'guess_label'    : str,
                   'grad_states'    : int,
                   'nac_pairs'      : int,
                   'zvec_tol'       : float,
                   'zvec_iter'      : int,
                   'zvec_solver'    : str,
                   'zvec_precond'   : str,
                   'zvec_inner'     : int,
                   'grid_response'  : bool,
                   'scf_label'      : str,
                   'label'          : str}

#---------------------------------------------------

# spinorbit section input keywords and data typess
spinorbit_kword = {'couple_groups'     : str,
                   'couple_states'     : int,
                   'print_soc_thresh'  : float,
                   'mf2e'              : str,
                   'representation'    : str,
                   'verbose'           : bool,
                   'label'             : str}

# transition moments input keywords and data types
transition_kword = {'init_states'      : int, 
                    'init_label'       : str,
                    'final_states'     : int,
                    'final_label'      : str,
                    'print_orbitals'   : bool,
                    'print_orb_thresh' : float,
                    'representation'   : str,
                    'modified'         : bool,
                    'verbose'          : bool,
                    'label'            : str}

overlap_kword   = {'bra_states'        : int,
                   'bra_label'         : str,
                   'ket_states'        : int,
                   'ket_label'         : str,
                   'norm_thresh'       : float,
                   'det_thresh'        : float,
                   'mrsf_method'       : str,
                   'mrsf_align'        : bool,
                   'verbose'           : bool,
                   'label'             : str}

dyson_kword     = {'init_states'       : int,
                   'init_label'        : str,
                   'final_states'      : int,
                   'final_label'       : str,
                   'norm_thresh'       : float,
                   'det_thresh'        : float,
                   'print_orbitals'    : bool,
                   'representation'    : str,
                   'verbose'           : bool,
                   'label'             : str}

#----------------------------------------------------

# minimum-energy conical intersection optimisation
meciopt_kword   = {'method_label'      : str,
                   'states'            : int,
                   'max_iter'          : int,
                   'trust_radius'      : float,
                   'trust_min'         : float,
                   'trust_max'         : float,
                   'conv_gap'          : float,
                   'conv_grad_max'     : float,
                   'conv_grad_rms'     : float,
                   'conv_step_max'     : float,
                   'conv_step_rms'     : float,
                   'conv_energy'       : float,
                   'hess_guess'        : str,
                   'hess_update'       : str,
                   'hess_window'       : int,
                   'algorithm'         : str,
                   'coordinates'       : str,
                   'gap_switch'        : float,
                   'approach'          : str,
                   'gap_correction'    : bool,
                   'warm_start'        : bool,
                   'step_output'       : bool,
                   'traj_file'         : str,
                   'verbose'           : bool,
                   'label'             : str}

#----------------------------------------------------

# used to parameterize new Hamiltonians
parameterize_kword = {'label'          : str,     
                      'job_type'       : str,
                      'wfn_lib'        : str, 
                      'energy_lib'     : str, 
                      'verbose'        : bool, 
                      'hamiltonians'   : str,
                      'opt'            : bool,
                      'method'         : str,
                      'params'         : float,
                      'bounds'         : float,
                      'freeze'         : int,
                      'xc'             : str, 
                      'opt_algorithm'  : str,
                      'opt_target'     : str,
                      'conv'           : float, 
                      'max_iter'       : int, 
                      'ngrid'          : int, 
                      'scan_var'       : str} 

######################################################################
## only the following are directly accessed from outside the module ##
######################################################################

# these are the valid computation classes. This is somewhat
# inartful.
base_objs    = ['Molecule', 'Rydano', 'Scf', 'Casscf', 'Parameterize']
scf_objs      = ['Scf', 'Casscf']
ci_objs      = ['Dftmrci', 'Dftmrci2', 'Mrsftddft']
postci_objs  = ['Spinorbit']
si_objs      = ['Transition', 'Overlap', 'Dyson']
opt_objs     = ['Meciopt']
support_objs = ['Bitciwfn','Moments', 'Cigroup']
valid_objs   = base_objs + ci_objs + postci_objs + si_objs + opt_objs

# maximum number of processors: we set this as a distinct variable, since
# we can't depend on mpirun/mpiexec -n X, since spawn-based parallelism
# expects -n 1 in these cases
#nproc        = 1

##############################################
kwords = {'Molecule'     : molecule_kword,
          'Rydano'       : rydano_kword,
          'Parameterize' : parameterize_kword,
          'Casscf'       : casscf_kword,
          'Scf'          : scf_kword,
          'Dftmrci'      : dftmrci_kword,
          'Dftmrci2'     : dftmrci2_kword,
          'Mrsftddft'    : mrsftddft_kword,
          'Spinorbit'    : spinorbit_kword,
          'Transition'   : transition_kword,
          'Overlap'      : overlap_kword,
          'Dyson'        : dyson_kword,
          'Meciopt'      : meciopt_kword}


