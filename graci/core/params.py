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
                  'damp_fac'       : float,
                  'chk_stable'     : bool,
                  'conv_tol'       : float,
                  'x2c'            : bool,
                  'cosmo'          : bool,
                  'solvent'        : str,
                  'mol_label'      : str,
                  'guess_label'    : str,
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

#---------------------------------------------------

# propagative BDD diabatisation input keywords and data types
# N.B. the list-valued keywords give their element type, as elsewhere in
# this module
pbdd_kword      = {'job_type'            : str,
                   'reference'           : str,
                   'origin'      : str,
                   'hessian_file'        : str,
                   'geom_dir'            : str,
                   'adt_type'            : str,
                   'norm_thresh'         : float,
                   'det_thresh'          : float,
                   'map_norm_thresh'     : float,
                   'map_det_thresh'      : float,
                   'map_thresh'          : float,
                   'cover_thresh'        : float,
                   'degen_tol'           : float,
                   'max_c1_roots'        : int,
                   'cut_scheme'          : str,
                   'stepsize'            : float,
                   'npoints'             : int,
                   'verbose'             : bool,
                   'label'               : str}

# N.B. the state symmetries are not a keyword. They are derived from the
# reference calculation by wave function overlap, in the same frame the
# mode symmetries are classified in. A user-asserted set could be in a
# different frame, which is exactly the silent mismatch this design exists
# to prevent -- if the mapping is wrong, the mapping is what needs fixing.
#
# N.B. everything to do with the fit -- the expansion orders, the
# transformations, the operator files, the overlap threshold -- belongs to
# the kdc program, not here. A $pbdd section produces diabatic potentials
# and never an operator file, so that no one can go from an input file to a
# Hamiltonian without having looked at a single curve. See port_plan.md
# section 8.2.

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
base_objs    = ['Molecule', 'Rydano', 'Scf', 'Parameterize']
ci_objs      = ['Dftmrci', 'Dftmrci2']
postci_objs  = ['Spinorbit', 'Pbdd']
si_objs      = ['Transition', 'Overlap', 'Dyson']
support_objs = ['Bitciwfn','Moments', 'Cigroup']
valid_objs   = base_objs + ci_objs + postci_objs + si_objs

# maximum number of processors: we set this as a distinct variable, since
# we can't depend on mpirun/mpiexec -n X, since spawn-based parallelism
# expects -n 1 in these cases
#nproc        = 1

##############################################
kwords = {'Molecule'     : molecule_kword,
          'Rydano'       : rydano_kword,
          'Parameterize' : parameterize_kword,
          'Scf'          : scf_kword,
          'Dftmrci'      : dftmrci_kword,
          'Dftmrci2'     : dftmrci2_kword,
          'Spinorbit'    : spinorbit_kword,
          'Pbdd'         : pbdd_kword,
          'Transition'   : transition_kword,
          'Overlap'      : overlap_kword,
          'Dyson'        : dyson_kword}


