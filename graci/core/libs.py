"""Module for initializing compiled libraries """

import os
import sys
import numpy as np
import copy as copy
import ctypes as ctypes
import graci.io.convert as convert

libraries      = ['bitci','bitsi','bitwf','overlap','mrsf','scf','grid','sym']

# registry of bitci functions
bitci_registry = {
    'bitci_initialise'        : ['int32','int32','int32','int64',
                                 'double','int32','double','int32',
                                 'string','string','logical'],
    'bitci_finalise'          : [],
    'bitci_int_initialize'    : ['string', 'string', 'string', 'string', 
                                 'string'],
    'bitci_int_finalize'      : [],
    'get_n_int'               : ['int32'],
    'override_hparam'         : ['int32','double'],
    'get_hparam'              : ['int32','double'],
    'override_sci_reals'      : ['int32','double'],
    'get_sci_reals'           : ['int32','double'],
    'override_sci_ints'       : ['int32','int32'],
    'get_sci_ints'            : ['int32','int32'],
    'generate_ref_confs'      : ['int32','int32','int32','int32',
                                 'int32','int32','int32','int32',
                                 'int32','int32','int32'],
    'ref_space_propagate'     : ['int32','int32','int32','double',
                                 'string','int32','int32'],
    'diag_dftcis'             : ['int32','int32','int32','logical',
                                 'int32'],
    'ras_guess_dftcis'        : ['int32','int32','int32','int32'],
    'ref_diag_mrci'           : ['int32','int32','int32','int32',
                                 'int32'],
    'ref_diag_mrci_sci'       : ['int32','int32','int32','int32'],
    'ref_diag_mrci_follow'    : ['int32','int32','int32','int32','int32',
                                 'int32','int64','double','int32','double',
                                 'int32','int32','logical','int32','int32'],
    'prune_ref_space'         : ['int32','int32','int32','int32','int32'],
    'retrieve_energies'       : ['int32','int32','double'],
    'retrieve_some_energies'  : ['int32','int32','double','int32'],
    'generate_mrci_confs'     : ['int32','int32','int32','int32', 'int32',
                                 'double','logical'],
    'mrci_prune'              : ['double','int32','int32','int32',
                                 'double','int32', 'int32','int32','int32'],
    'retrieve_qcorr'          : ['int32','int32','int32','int32',
                                 'int32','int32','int32','double',
                                 'double'],
    'retrieve_filename'       : ['int32','string'],
    'retrieve_nhpar'          : ['string','int32'],
    'retrieve_hpar'           : ['string','int32','double'],
    'diag_mrci'               : ['int32','int32','int32','int32',
                                 'int32','int32','double','int32',
                                 'int32','logical','int32','int32'],
    'print_mrci_states'       : ['int32','int32','int32'],
    'print_pmrci_states'      : ['int32','int32','int32','int32','int32',
                                 'int32'],
    'refine_ref_space'        : ['int32','int32','int32','int32','int32',
                                 'double','double','int32'],
    'refine_ref_space_pt2'    : ['int32','int32','int32','int32','int32',
                                 'int32','int32','double','double','double',
                                 'double','int32'],
    'density_mrci'            : ['int32','int32','int32','double',
                                 'int32','int32'],
    'wf_mrci'                 : ['int32','int32','int32','int32',
                                 'int32','int32','int32'],
    'ndet_truncated'          : ['int32','int32','double','int32'],
    'retrieve_det_truncated'  : ['int32','int32','int32','int32','int64',
                                 'double','double'],
    'gvvpt2'                  : ['int32','int32','int32','int32','double',
                                 'int32','int32','int32','int32','int32',
                                 'int32'],
    'gvvpt2_follow'           : ['int32','int32','int32','int32','double',
                                 'int32','int32','int32','int64','double',
                                 'int32','double','int32','int32','logical',
                                 'int32','int32','int32','int32','int32',
                                 'int32', 'int32'],
    'gvvpt2_diab'             : ['int32','int32','int32','int32','double',
                                 'int32','int32','int32','int64','double',
                                 'int32','double','int32','int32','logical',
                                 'double','double','int32','int32','int32',
                                 'double','int32','int32','int32','int32'],
    'truncate_mrci_wf'        : ['int32','int32','int32','int32','int32',
                                 'double','int32']
}

bitci_intent = {
    'bitci_initialise'        : ['in','in','in','in','in','in','in',
                                 'in','in','in','in','in'],
    'bitci_finalise'          : [],
    'bitci_int_initialize'    : ['in','in','in','in','in'],
    'bitci_int_finalize'      : [],
    'get_n_int'               : ['out'],
    'override_hparam'         : ['in','in'],
    'get_hparam'              : ['in','out'],
    'generate_ref_confs'      : ['in','in','in','in','in','in','in',
                                 'in','in','out','out'],
    'ref_space_propagate'     : ['in','in','in','in','in','out','out'],
    'diag_dftcis'             : ['in','in','out','in','in'],
    'ras_guess_dftcis'        : ['in','in','out','out'],
    'ref_diag_mrci'           : ['in','out','in','in','out'],
    'ref_diag_mrci_sci'       : ['out','in','out','out'],
    'ref_diag_mrci_follow'    : ['in','out','in','in','in','in','in',
                                 'in','in','in','in','in','in','in',
                                 'out'],
    'prune_ref_space'         : ['in','in','in','out','in'],
    'retrieve_energies'       : ['in','in','out'],
    'retrieve_some_energies'  : ['in','in','out','in'],
    'generate_mrci_confs'     : ['in','in','in','out','out','in','in'],
    'mrci_prune'              : ['in','in','in','in','in','in','in',
                                 'out','out'],
    'retrieve_qcorr'          : ['in','in','in','in','in','in','in',
                                 'out','out'],
    'retrieve_filename'       : ['in','out'],
    'retrieve_nhpar'          : ['in','out'],
    'retrieve_hpar'           : ['in','in','out'],
    'diag_mrci'               : ['in','in','in','out','out','in','in',
                                 'in','in','in','in','in'],
    'print_mrci_states'       : ['in','in','in'],
    'print_pmrci_states'      : ['in','in','in','in','in','in'],
    'refine_ref_space'        : ['in','out','in','in','in','in','out',
                                 'out'],
    'refine_ref_space_pt2'    : ['in','out','in','in','in','in','in',
                                 'in','in','in','out','out'],
    'density_mrci'            : ['in','in','in','out','in','in'],
    'wf_mrci'                 : ['in','in','in','in','in','out','out'],
    'ndet_truncated'          : ['in','in','in','out'],
    'retrieve_det_truncated'  : ['in','in','in','in','out','out','in'],
    'gvvpt2'                  : ['in','in','in','in','in','in','out',
                                 'in','out','out','out'],
    'gvvpt2_follow'           : ['in','in','in','in','in','in','in',
                                 'in','in','in','in','in','in','in',
                                 'in','in','out','in','out','out',
                                 'out','out'],
    'gvvpt2_diab'             : ['in','in','in','in','in','in','in',
                                 'in','in','in','in','in','in','in',
                                 'in','in','in','in','in','in','out',
                                 'out','out','out','out'],
    'truncate_mrci_wf'        : ['in','in','in','in','in','in','out']
}


# registry of bitsi functions
bitsi_registry = {
    'bitsi_initialise'                 : ['int32','int32','int32','int32',
                                          'int32','int32','string','logical'],
    'bitsi_finalise'                   : [],
    'transition_density_mrci'          : ['int32','int32','int32','int32',
                                          'int32','int32','double','string',
                                          'string','string','string'],
    'modified_transition_density_mrci' : ['int32','int32','int32','int32',
                                          'int32','int32','double','string',
                                          'string','string','string',
                                          'string','string'],
    'redmat_mrci'                      : ['int32','int32','int32','int32',
                                          'int32','int32','double','string',
                                          'string','string','string'],
    'cgcoeff_soc'                      : ['int32','int32','double']
}

bitsi_intent   = {
    'bitsi_initialise'                 : ['in','in','in','in','in','in',
                                          'in','in'],
    'bitsi_finalise'                   : [],
    'transition_density_mrci'          : ['in','in','in','in','in','in',
                                          'out','in','in','in','in'],
    'modified_transition_density_mrci' : ['in','in','in','in','in','in',
                                          'out','in','in','in','in','in',
                                          'in'],
    'redmat_mrci'                      : ['in','in','in','in','in','in',
                                          'out','in','in','in','in'],
    'cgcoeff_soc'                      : ['in','in','out']
}

# registry of bitwf functions
bitwf_registry = {
    'bitwf_initialise' : ['int32','int32','int32','int32','int32','int32',
                          'double','int32','int32','int64','int64','string',
                          'logical'],
    'bitwf_finalise'   : [],
    'detwf'            : ['int32','string','string','int32','string',
                          'int32'],
    'detoverlap'       : ['int32','int32','int32','int32','int32','int32',
                          'int32','int32','double','double','int32','int32',
                          'logical','double'],
    'detdyson'         : ['int32','int32','int32','int32','int32','int32',
                          'int32','int32','double','double','int32',
                          'double']
}

bitwf_intent = {
    'bitwf_initialise' : ['in','in','in','in','in','in','in','in','in',
                          'in','in','in','in'],
    'bitwf_finalise'   : [],
    'detwf'            : ['in','in','in','in','in','out'],
    'detoverlap'       : ['in','in','in','in','in','in','in','in','in',
                          'in','in','in','in','out'],
    'detdyson'         : ['in','in','in','in','in','in','in','in',
                          'in','in','in','out']
}

# registry of overlap functions
overlap_registry = {
    'overlap_c' : ['int32','int32','int32','int32','int32','int32',
                   'int32','int32','int64','int64','double','double',
                   'double','double','double','int32','int32','logical',
                   'int32','double','int32','logical']
}

overlap_intent = {
    'overlap_c' : ['in','in','in','in','in','in','in','in','in','in',
                   'in','in','in','in','in','in','in','in','in','out',
                   'in','in']
}

# registry of mrsf (MRSF-TDDFT) functions
mrsf_registry = {
    'mrsf_initialise'     : ['int32','int32','int32','int64','double','double',
                             'double','double','double','double','double',
                             'int32','string','logical'],
    'mrsf_int_initialise' : ['string','string','string','string','double','string'],
    # in-memory ingestion of the packed DF tensor (precision, file name, storage,
    # budget, stamp, naux, npair, tensor as the F-contiguous (npair, naux) view)
    'mrsf_int_load_mem'   : ['string','string','string','double','string','int32','int32','dptr'],
    # MO tensor in symmetry blocks (ao2mo.BlockedTensor): file name, budget, stamp,
    # nmo, irreps, irrep of every MO, per irrep MOs / pairs / aux functions, offsets, data
    'mrsf_int_load_blocks'  : ['string','double','string','int32','int32'] + ['iptr']*5 + ['dptr'],
    'mrsf_int_reuse_blocks' : ['string','double','string','int32'],
    'mrsf_int_blocked'      : ['int32'],
    'mrsf_set_extended'   : ['logical'],
    'mrsf_set_frozen_core'  : ['int32'],
    'mrsf_set_exchange' : ['int32'],
    'mrsf_ext_initialise' : ['int32','dptr','dptr','dptr','double','double','logical','double','int32','int32','string'],
    'mrsf_get_dims'       : ['int32','int32','int32','int32'],
    'mrsf_get_ext_dims'   : ['int32','int32'],
    'mrsf_ext_parent_tables' : ['int32','int32'] + ['dptr']*13,
    # (irrep, mult, nroots, nextra, maxvec, maxiter, tol, precond, inner, nguess,
    #  xdim, ener, xvec [dptr, in: guess columns, out: tracked Ritz vectors],
    #  nvec_out, niter, iconv)
    'mrsf_diag'           : ['int32','int32','int32','int32','int32','int32',
                             'double','int32','int32','int32','int32','double','dptr',
                             'int32','int32','int32'],
    'mrsf_sigma'          : ['int32','int32','int32','int32','double','double'],
    'mrsf_diagonal'       : ['int32','int32','double'],
    # densities: occupations, amplitudes and output passed by address
    'mrsf_density'        : ['int32','dptr','int32','int32','int32','int32',
                             'dptr','dptr','dptr'],
    'mrsf_tdm'            : ['int32','dptr','int32','int32','int32','int32',
                             'int32','int32','dptr','int32','dptr','dptr','dptr'],
    'mrsf_finalise'       : [],
    'mrsf_report_timings' : [],
    'mrsf_reset_timings'  : [],
    # gradient kernels: 'dptr' = pointer to an F-contiguous float64 array
    # (passed by address, filled in place for 'out'/'inout')
    'mrsf_grad_init'      : ['string','int32'],
    'mrsf_grad_free'      : [],
    'mrsf_grad_bso'       : ['dptr'],
    'mrsf_gfock'          : ['int32','double','int32'] + ['dptr']*8,
    'mrsf_jblocks'        : ['int32'] + ['dptr']*4,
    'mrsf_grad_state'     : ['double'] + ['dptr']*15,
    'mrsf_grad_dq'        : ['dptr']*2,
    'mrsf_grad_booq'      : ['dptr'],
    'mrsf_grad_jq'        : ['int32'] + ['dptr']*3,
    'mrsf_grad_bvec'      : ['int32','int32'] + ['dptr']*2,
    'mrsf_grad_bdot'      : ['int32','int32'] + ['dptr']*2,
    'mrsf_grad_finish'    : ['double'] + ['dptr']*13,
    'mrsf_grad_reffam'    : ['double'] + ['dptr']*4,
    # grid module: XC kernel on factor-pair densities
    'mrsf_xc_init'        : ['int32']*7 + ['dptr']*5 + ['logical'],
    'mrsf_xc_init_grid'   : ['int32']*7 + ['dptr']*3 + ['logical'],
    'mrsf_xc_set_symmetry' : ['int32','int32'],
    'mrsf_xc_set_ref_kernel' : ['int32','int32','dptr','dptr'],
    'mrsf_xc_g_density'   : ['dptr'],
    'mrsf_xc_probe_begin_q' : ['int32','int32','dptr','int32','int32','int32','dptr','logical','logical'],
    'mrsf_xc_probe_super' : ['int32']*4 + ['dptr'],
    'mrsf_xc_g_potential_q' : ['int32','dptr','int32','int32','int32','dptr','int32','int32','dptr','logical'] + ['dptr']*4,
    'mrsf_xc_g_potential_q2' : ['int32','dptr','int32','int32','int32','dptr','int32','int32','dptr',
                                'int32','int32','dptr','logical','logical'] + ['dptr']*6,
    'mrsf_xc_probe_begin_q2' : ['int32','int32','dptr','int32','int32','int32','dptr','logical','logical','logical'],
    'mrsf_xc_set_hole_weights' : ['int32','dptr'],
    'mrsf_xc_clear_hole_weights' : [],
    'mrsf_xc_set_dgamma'  : ['dptr'],
    'mrsf_xc_clear_dgamma' : [],
    'mrsf_xc_g_vxc_ao'    : ['dptr'],
    'mrsf_xc_cs_from_g'   : ['double'],
    'mrsf_grad_kg'        : ['int32','dptr'],
    'mrsf_grad_fam_outer' : ['int32']*8 + ['dptr']*3,
    'mrsf_metric_rotate'  : ['int32','int32','iptr','dptr','iptr'] + ['dptr']*3,
    'mrsf_xc_add_block'   : ['int32','dptr'],
    'mrsf_xc_free'        : [],
    'mrsf_xc_begin'       : ['int32','int32','dptr','dptr','int32'],
    'mrsf_xc_block'       : ['int32','dptr'],
    'mrsf_xc_cached'      : [],
    'mrsf_xc_end'         : ['logical','logical','dptr','dptr'],
    'mrsf_xc_probe_begin' : ['int32','int32','dptr','dptr','int32'],
    'mrsf_xc_probe_block' : ['int32','int32','dptr'],
    'mrsf_xc_probe_end'   : ['dptr'],
    'mrsf_xc_timings'     : [],
    'mrsf_xc_g_set'       : ['int32','int32','dptr','dptr','dptr','logical'],
    'mrsf_xc_g_free'      : [],
    'mrsf_xc_g_potential' : ['int32','dptr','dptr','int32','dptr','dptr','dptr','dptr'],
    'mrsf_xc_gprobe_set'  : ['int32','int32','dptr','dptr','int32','dptr','logical'],
    'mrsf_xc_gprobe_get'  : ['dptr'],
    'mrsf_zvec_setup'     : ['int32','int32','dptr','dptr','dptr'],
    'mrsf_zvec_set_mask'  : ['int32','iptr'],
    'mrsf_zvec_free'      : [],
    'mrsf_zvec_factors'   : ['int32','dptr','dptr'],
    'mrsf_zvec_hessian'   : ['int32','double','dptr','dptr','logical','dptr'],
    'mrsf_zvec_apply'     : ['int32','double','logical','dptr','dptr'],
    # ncol, cx, have_xc, B, X (start/solution), nx0, tol, maxit, precond,
    # ninner, maxsub, niter, resid, hist, info, ierr
    'mrsf_zvec_solve'     : ['int32','double','logical','dptr','dptr','int32','double'] + ['int32']*5 +
                            ['dptr']*3 + ['int32'],
    'mrsf_zvec_timings'   : ['dptr'],
    'mrsf_zvec_reset_timings' : [],
    # state overlaps between two geometries (stateless)
    'mrsf_state_overlap'  : ['int32']*3 + ['dptr']*2 + ['int32']*8 + ['dptr']*2 + ['dptr']*6 + ['int32'],
    # warm-start alignment of vectors of a previous geometry (stateless)
    'mrsf_align_vectors'  : ['int32']*3 + ['dptr']*2 + ['int32']*5 + ['dptr']*4 + ['double','int32']
}

mrsf_intent = {
    'mrsf_initialise'     : ['in']*14,
    'mrsf_int_initialise' : ['in']*6,
    'mrsf_int_load_mem'   : ['in']*8,
    'mrsf_int_load_blocks'  : ['in']*11,
    'mrsf_int_reuse_blocks' : ['in']*3 + ['out'],
    'mrsf_int_blocked'      : ['out'],
    'mrsf_set_extended'   : ['in'],
    'mrsf_set_frozen_core'  : ['in'],
    'mrsf_set_exchange' : ['in'],
    'mrsf_ext_initialise' : ['in']*11,
    'mrsf_get_dims'       : ['out']*4,
    'mrsf_get_ext_dims'   : ['out']*2,
    'mrsf_ext_parent_tables' : ['in']*2 + ['out']*13,
    'mrsf_diag'           : ['in','in','out','in','in','in','in','in','in','in','in',
                             'out','inout','out','out','out'],
    'mrsf_sigma'          : ['in','in','in','in','in','out'],
    'mrsf_diagonal'       : ['in','in','out'],
    'mrsf_density'        : ['in']*8 + ['out'],
    'mrsf_tdm'            : ['in']*12 + ['out'],
    'mrsf_finalise'       : [],
    'mrsf_report_timings' : [],
    'mrsf_reset_timings'  : [],
    'mrsf_grad_init'      : ['in','out'],
    'mrsf_grad_free'      : [],
    'mrsf_grad_bso'       : ['out'],
    'mrsf_gfock'          : ['in']*7 + ['out']*4,
    'mrsf_jblocks'        : ['in']*2 + ['out']*3,
    'mrsf_grad_state'     : ['in']*3 + ['out']*13,
    'mrsf_grad_dq'        : ['in','out'],
    'mrsf_grad_booq'      : ['out'],
    'mrsf_grad_jq'        : ['in']*3 + ['out'],
    'mrsf_grad_bvec'      : ['in']*3 + ['out'],
    'mrsf_grad_bdot'      : ['in']*3 + ['out'],
    'mrsf_grad_finish'    : ['in']*9 + ['inout']*2 + ['in'] + ['out']*2,
    'mrsf_grad_reffam'    : ['in']*3 + ['out']*2,
    'mrsf_xc_init'        : ['in']*13,
    'mrsf_xc_init_grid'   : ['in']*11,
    'mrsf_xc_set_symmetry' : ['in']*2,
    'mrsf_xc_set_ref_kernel' : ['in']*4,
    'mrsf_xc_g_density'   : ['out'],
    'mrsf_xc_probe_begin_q' : ['in']*9,
    'mrsf_xc_probe_super' : ['in']*5,
    'mrsf_xc_g_potential_q' : ['in']*10 + ['out']*4,
    'mrsf_xc_g_potential_q2' : ['in']*14 + ['out']*6,
    'mrsf_xc_probe_begin_q2' : ['in']*10,
    'mrsf_xc_set_hole_weights' : ['in']*2,
    'mrsf_xc_clear_hole_weights' : [],
    'mrsf_xc_set_dgamma'  : ['in'],
    'mrsf_xc_clear_dgamma' : [],
    'mrsf_xc_g_vxc_ao'    : ['out'],
    'mrsf_xc_cs_from_g'   : ['in'],
    'mrsf_grad_kg'        : ['in','out'],
    'mrsf_grad_fam_outer' : ['in']*10 + ['out'],
    'mrsf_metric_rotate'  : ['in']*7 + ['out'],
    'mrsf_xc_add_block'   : ['in']*2,
    'mrsf_xc_free'        : [],
    'mrsf_xc_begin'       : ['in']*5,
    'mrsf_xc_block'       : ['in']*2,
    'mrsf_xc_cached'      : [],
    'mrsf_xc_end'         : ['in']*2 + ['out']*2,
    'mrsf_xc_probe_begin' : ['in']*5,
    'mrsf_xc_probe_block' : ['in']*3,
    'mrsf_xc_probe_end'   : ['out'],
    'mrsf_xc_timings'     : [],
    'mrsf_xc_g_set'       : ['in']*6,
    'mrsf_xc_g_free'      : [],
    'mrsf_xc_g_potential' : ['in']*5 + ['out']*3,
    'mrsf_xc_gprobe_set'  : ['in']*7,
    'mrsf_xc_gprobe_get'  : ['out'],
    'mrsf_zvec_setup'     : ['in']*4 + ['out'],
    'mrsf_zvec_set_mask'  : ['in']*2,
    'mrsf_zvec_free'      : [],
    'mrsf_zvec_factors'   : ['in']*2 + ['out'],
    'mrsf_zvec_hessian'   : ['in']*5 + ['out'],
    'mrsf_zvec_apply'     : ['in']*4 + ['out'],
    'mrsf_zvec_solve'     : ['in']*4 + ['inout'] + ['in']*6 + ['out']*5,
    'mrsf_zvec_timings'   : ['out'],
    'mrsf_zvec_reset_timings' : [],
    'mrsf_state_overlap'  : ['in']*20 + ['out','out'],
    'mrsf_align_vectors'  : ['in']*13 + ['inout','out','out']
}

# registry of scf (native SCF backend) functions: 'dptr' = pointer to an
# F-contiguous float64 array (zero copy), int32 arrays are copied
scf_registry = {
    # natm, nbas, nenv, atm, bas, env, nao, ao_loc, cart, lmax, nc2s,
    # c2s, c2s_off, stamp, ierr
    'scf_set_basis'     : ['int32']*5 + ['dptr'] + ['int32','int32','logical','int32','int32',
                                                   'dptr','int32','string','int32'],
    # ngrid, coords (3,ngrid), weights, ncomp, mem_budget (GB), stamp, ierr
    'scf_set_grid'      : ['int32','dptr','dptr','int32','double','string','int32'],
    # nao, naux, h, S, enuc, cderi (npair,naux), cx, nfunc, xc ids,
    # families, coefficients, nspin, nirrep, nso, irrep ids, so, ierr
    'scf_set_operator'  : ['int32','int32','dptr','dptr','double','dptr','double','int32',
                           'int32','int32','dptr','int32','int32','int32','int32','dptr','int32'],
    # nao, nalpha, nbeta, k0a, k0b, X0, opts, C, mo_energy, mo_occ,
    # mo_irrep, Fa, Fb, energies, info, ierr
    'scf_run'           : ['int32']*5 + ['dptr']*5 + ['int32'] + ['dptr']*3 + ['int32','int32'],
    # natm, natm (AO + aux), nbas (AO + aux), nenv, atm, bas, env, AO
    # shells, naux, metric (P|Q), statistics (8), ierr
    'scf_df_build'      : ['int32']*6 + ['dptr','int32','int32','dptr','dptr','int32'],
    # irrep, get (0 sizes, 1 blocks, 2 factor of the metric), pairs, aux
    # functions, blocks (pairs, aux), ierr
    'scf_df_get'        : ['int32']*4 + ['dptr','int32'],
    # nao, nmo, C, fill (1/0), irreps of the orbitals, orbitals, pairs and
    # aux functions per irrep, offsets (8,8,8), blocks, ierr
    'scf_df_mo'         : ['int32','int32','dptr','int32'] + ['iptr']*5 + ['dptr','int32'],
    # natm, natm (AO + aux), nbas (AO + aux), nenv, atm, bas, env, AO
    # shells, naux, Cholesky factor of (P|Q), nuclear charges, Fa, Fb,
    # ngrid, atoms of the grid points, opts, grad (3,natm), parts
    # (3,natm,8), qxc (ngrid), timings, ierr
    'scf_gradient'      : ['int32']*6 + ['dptr','int32','int32'] + ['dptr']*4 + ['int32','iptr'] +
                          ['dptr']*5 + ['int32'],
    # nuclear Hessian: the first 15 arguments of scf_gradient, first
    # derivatives of the weights (3 natm,ngrid), nfield, dipole integrals
    # and their derivatives (nao,nao,12), opts, parts (3 natm,3 natm,16),
    # qxc (ngrid), first-order orbitals (nao,nocc,3 natm), derivatives of
    # the dipole moment (3,3 natm), polarizability (3,3), timings, ierr
    'scf_hessian'       : ['int32']*6 + ['dptr','int32','int32'] + ['dptr']*4 + ['int32','iptr'] +
                          ['dptr','int32'] + ['dptr']*8 + ['int32'],
    # naux, metric factor, Fa, Fb, occupied orbitals, vectors, first-order
    # orbitals (nao,nocc,nvec), opts, orbitals (nao,nocc), first-order Fock
    # matrices (nao,nocc,nvec), timings, ierr
    'scf_first_order'   : ['int32'] + ['dptr']*3 + ['int32']*2 + ['dptr']*5 + ['int32'],
    # natm, natm (AO + aux), nbas (AO + aux), nenv, atm, bas, env, AO
    # shells, cart, nao, naux, nvec, forms, scale factors, ka, X, gam,
    # Dm, cv, kptr, Lf, Rf, gpq (naux,naux,nvec), opts, g3 (3,natm,nvec),
    # g2 (3,natm,nvec), statistics, ierr
    'scf_dfgrad_fam'    : ['int32']*6 + ['dptr','int32','logical','int32','int32','int32','iptr',
                                         'dptr','int32'] + ['dptr']*4 + ['iptr'] + ['dptr']*7 +
                          ['int32'],
    # natm, nbas, nenv, atm, bas, env, cart, nao, nvec, D, W (nao,nao,nvec),
    # nuclear charges, kinetic, attraction, overlap (3,natm,nvec), nuclear
    # repulsion (3,natm), ierr
    'scf_onegrad'       : ['int32']*5 + ['dptr','logical','int32','int32'] + ['dptr']*7 + ['int32'],
    # nao, ka, kb, X, nfunc, xc ids, families, coefficients, nspin, natm,
    # ngrid, coords (3,ngrid), weights, atoms of the grid points, fixed
    # grid and grid translation parts (3,natm), q (ngrid), E_xc, timings,
    # ierr
    'scf_xcgrad'        : ['int32']*3 + ['dptr','int32','int32','int32','dptr','int32','int32',
                                         'int32','dptr','dptr','iptr'] + ['dptr']*3 +
                          ['double','dptr','int32'],
    # group code (libsym), nao, operations, AO images and signs
    # (nao,nop; int32, F-ordered), natm, atom images (natm,nop), skeleton
    # grid (1/0), ierr
    'scf_set_symmetry'  : ['int32','int32','int32','iptr','iptr','int32','iptr','int32','int32'],
    # naux, operations, images and signs of the aux functions (naux,nop), ierr
    'scf_set_aux_symmetry' : ['int32','int32','iptr','iptr','int32'],
    # scf_dfgrad_fam with the petite list: nsym, simg (natm,nsym) after opts
    'scf_dfgrad_sym'    : ['int32']*6 + ['dptr','int32','logical','int32','int32','int32','iptr',
                                         'dptr','int32'] + ['dptr']*4 + ['iptr'] + ['dptr']*4 +
                          ['int32','iptr'] + ['dptr']*3 + ['int32'],
    # scf_onegrad with the petite list: nsym, simg (natm,nsym) after the
    # nuclear charges
    'scf_onegrad_sym'   : ['int32']*5 + ['dptr','logical','int32','int32'] + ['dptr']*3 +
                          ['int32','iptr'] + ['dptr']*4 + ['int32'],
    'scf_timings'       : ['dptr'],
    'scf_sym_stats'     : ['dptr'],
    'scf_petite_stats'  : ['dptr'],
    'scf_reset_timings' : [],
    'scf_free_session'  : [],
    'scf_free'          : []
}

scf_intent = {
    'scf_set_basis'     : ['in']*14 + ['out'],
    'scf_set_grid'      : ['in']*6 + ['out'],
    'scf_set_operator'  : ['in']*16 + ['out'],
    'scf_run'           : ['in']*7 + ['out']*9,
    'scf_df_build'      : ['in']*10 + ['out']*2,
    'scf_df_get'        : ['in']*2 + ['out']*4,
    'scf_df_mo'         : ['in']*4 + ['out']*7,
    'scf_gradient'      : ['in']*16 + ['out']*5,
    'scf_hessian'       : ['in']*19 + ['out']*7,
    'scf_first_order'   : ['in']*8 + ['out']*4,
    'scf_dfgrad_fam'    : ['in']*24 + ['out']*4,
    'scf_onegrad'       : ['in']*12 + ['out']*5,
    'scf_xcgrad'        : ['in']*14 + ['out']*6,
    'scf_set_symmetry'  : ['in']*8 + ['out'],
    'scf_set_aux_symmetry' : ['in']*4 + ['out'],
    'scf_dfgrad_sym'    : ['in']*26 + ['out']*4,
    'scf_onegrad_sym'   : ['in']*14 + ['out']*5,
    'scf_timings'       : ['out'],
    'scf_sym_stats'     : ['out'],
    'scf_petite_stats'  : ['out'],
    'scf_reset_timings' : [],
    'scf_free_session'  : [],
    'scf_free'          : []
}

# registry of grid (molecular quadrature grid) functions: 'dptr' = pointer
# to an F-contiguous float64 array, 'iptr' = pointer to an F-contiguous
# int32 array (both zero copy, read/written in place)
grid_registry = {
    # natm, Z, level, radial, prune, nrad_user, nang_user, npts, ierr
    'grid_size'            : ['int32','iptr','int32','int32','int32','iptr','iptr','int32','int32'],
    # natm, R(3,natm), Z, level, radial, prune, nrad_user, nang_user, npts,
    # xyz(3,npts), iatom, vol, ierr
    'grid_atomic'          : ['int32','dptr','iptr','int32','int32','int32','iptr','iptr','int32',
                              'dptr','iptr','dptr','int32'],
    # natm, R, tol, nnb(natm), nb(natm-1,natm), ierr
    'grid_neighbours'      : ['int32','dptr','double','iptr','iptr','int32'],
    # natm, R, Z, adjust, step, mu, cells, weights, npts, xyz, iatom, vol,
    # nnb, nb, w, knear, ierr
    'grid_partition'       : ['int32','dptr','iptr','int32','int32','double','int32','int32','int32',
                              'dptr','iptr','dptr','iptr','iptr','dptr','iptr','int32'],
    # natm, R, npts, xyz, perm, ierr
    'grid_sort'            : ['int32','dptr','int32','dptr','iptr','int32'],
    # natm, R, Z, adjust, step, mu, cells, npts, xyz, iatom, nnb, nb, sigma, ierr
    'grid_sigma'           : ['int32','dptr','iptr','int32','int32','double','int32','int32',
                              'dptr','iptr','iptr','iptr','dptr','int32'],
    # natm, R, Z, adjust, step, mu, cells, weights, npts, xyz, iatom, vol,
    # nnb, nb, nq, q(npts,nq), grad(3,natm,nq), ierr
    'grid_wderiv_contract' : ['int32','dptr','iptr','int32','int32','double','int32','int32','int32',
                              'dptr','iptr','dptr','iptr','iptr','int32','dptr','dptr','int32'],
    # natm, R, Z, adjust, step, mu, cells, weights, npts, xyz, iatom, vol,
    # nnb, nb, mode, q(npts), w1(3 natm,npts), H(3 natm,3 natm), ierr
    'grid_wderiv2'         : ['int32','dptr','iptr','int32','int32','double','int32','int32','int32',
                              'dptr','iptr','dptr','iptr','iptr','int32','dptr','dptr','dptr','int32'],
    # n, xyzw(4,n), ierr
    'grid_lebedev'         : ['int32','dptr','int32'],
    # scheme, n, z, r, dr, ierr
    'grid_radial'          : ['int32','int32','int32','dptr','dptr','int32']
}

grid_intent = {
    'grid_size'            : ['in']*7 + ['out','out'],
    'grid_atomic'          : ['in']*9 + ['out']*4,
    'grid_neighbours'      : ['in']*3 + ['out']*3,
    'grid_partition'       : ['in']*14 + ['out']*3,
    'grid_sort'            : ['in']*4 + ['out']*2,
    'grid_sigma'           : ['in']*12 + ['out']*2,
    'grid_wderiv_contract' : ['in']*16 + ['out']*2,
    'grid_wderiv2'         : ['in']*16 + ['out']*3,
    'grid_lebedev'         : ['in','out','out'],
    'grid_radial'          : ['in']*3 + ['out']*3
}

# registry of sym (point-group symmetry) functions: 'dptr' / 'iptr' as for
# the grid library; atoms, functions and points are numbered from 1 in the
# tables, irreps by PySCF's irrep ids
sym_registry = {
    # code, nop, ops(3,8), chi(8,8), prod(8,8), opname(3,8), irrname(3,8), ierr
    'sym_group_info'       : ['int32','int32','iptr','iptr','iptr','iptr','iptr','int32'],
    # code, natm, R(3,natm), kind, tol, img(natm,nop), nuniq, uniq, mult,
    # orbit, dev, ierr
    'sym_atom_images'      : ['int32','int32','dptr','iptr','double','iptr','int32','iptr','iptr',
                              'iptr','double','int32'],
    # code, natm, img, R(3,natm), ierr
    'sym_symmetric_coords' : ['int32','int32','iptr','dptr','int32'],
    # code, natm, img, nfn, fatom, par(3,nfn), fimg(nfn,nop), fsgn(nfn,nop), ierr
    'sym_function_tables'  : ['int32','int32','iptr','int32','iptr','iptr','iptr','iptr','int32'],
    # code, irrep, n, fimg, fsgn, A, B, ierr
    'sym_project_matrix'   : ['int32','int32','int32','iptr','iptr','dptr','dptr','int32'],
    # code, irrep, n, fimg, fsgn, ncol, Y, ierr
    'sym_project_columns'  : ['int32','int32','int32','iptr','iptr','int32','dptr','int32'],
    # code, n, fimg, fsgn, ncol, Y, irr, resid, ierr
    'sym_column_irreps'    : ['int32','int32','iptr','iptr','int32','dptr','iptr','dptr','int32'],
    # code, irrep, natm, img, nvec, v(3,natm,nvec), ierr
    'sym_project_vectors'  : ['int32','int32','int32','iptr','int32','dptr','int32'],
    # code, n, fimg, fsgn (n,nop), nso(8), idx(n,8), coef(n,8), ln(n), ierr
    'sym_so_tables'        : ['int32','int32','iptr','iptr','iptr','iptr','dptr','iptr','int32'],
    # code, irrep, nso, off(8,8), ntot, ierr
    'sym_so_layout'        : ['int32','int32','iptr','iptr','int32','int32'],
    # code, irrep, n, nso, idx, coef, A(n,n), ntot, blocks(ntot), ierr
    'sym_to_blocks'        : ['int32','int32','int32','iptr','iptr','dptr','dptr','int32','dptr','int32'],
    # code, n, nso, idx, coef, ntot, blocks(ntot), A(n,n), ierr
    'sym_from_blocks'      : ['int32','int32','iptr','iptr','dptr','int32','dptr','dptr','int32'],
    # code, npts, xyz(3,npts), tol, nuniq, index, mult, ierr
    'sym_unique_points'    : ['int32','int32','dptr','double','int32','iptr','iptr','int32'],
    # natm, nsym, simg(natm,nsym), ierr
    'sym_check_images'     : ['int32','int32','iptr','int32'],
    # natm, nsym, simg, lead(natm), ierr
    'sym_lead_atoms'       : ['int32','int32','iptr','iptr','int32'],
    # natm, nsym, simg, ordered, c, a, nb, b(nb), w(nb), ierr
    'sym_triple_weights'   : ['int32','int32','iptr','int32','int32','int32','int32','iptr','iptr',
                              'int32'],
    # natm, nsym, simg, a, nb, b(nb), w(nb), ierr
    'sym_pair_weights'     : ['int32','int32','iptr','int32','int32','iptr','iptr','int32'],
    # nsym, naux, pimg, psgn (naux,nsym), n1, ch1 (n1,nsym), n2, ch2 (n2,nsym),
    # A (n1,n2,naux), ierr
    'sym_project_fitted'   : ['int32','int32','iptr','iptr','int32','iptr','int32','iptr','dptr',
                              'int32']
}

sym_intent = {
    'sym_group_info'       : ['in'] + ['out']*7,
    'sym_atom_images'      : ['in']*5 + ['out']*7,
    'sym_symmetric_coords' : ['in']*3 + ['inout','out'],
    'sym_function_tables'  : ['in']*6 + ['out']*3,
    'sym_project_matrix'   : ['in']*6 + ['out']*2,
    'sym_project_columns'  : ['in']*6 + ['inout','out'],
    'sym_column_irreps'    : ['in']*6 + ['out']*3,
    'sym_project_vectors'  : ['in']*5 + ['inout','out'],
    'sym_so_tables'        : ['in']*4 + ['out']*5,
    'sym_so_layout'        : ['in']*3 + ['out']*3,
    'sym_to_blocks'        : ['in']*8 + ['out']*2,
    'sym_from_blocks'      : ['in']*7 + ['out']*2,
    'sym_unique_points'    : ['in']*4 + ['out']*4,
    'sym_check_images'     : ['in']*3 + ['out'],
    'sym_lead_atoms'       : ['in']*3 + ['out']*2,
    'sym_triple_weights'   : ['in']*8 + ['out']*2,
    'sym_pair_weights'     : ['in']*6 + ['out']*2,
    'sym_project_fitted'   : ['in']*8 + ['inout','out']
}

# list of existing library objects
lib_objs = {}

def lib_load(name):
    """load a library object and add it to lib_objs dictionary"""
    global lib_objs

    # if we haven't loaded the bitX object, do so now
    if name not in lib_objs.keys() and name in libraries:
        # load the appropriate library
        rel_path = '/graci/dep/lib/lib'+str(name)+'.{}'
        path_str = os.environ['GRACI'] + rel_path
        lib_path = path_str.format('so' if sys.platform != 'darwin' 
                                                      else 'dylib')

        if not os.path.isfile(lib_path):
            raise FileNotFoundError(str(name)+' library not found: '
                                    + lib_path)
        lib_objs[str(name)] = ctypes.cdll.LoadLibrary(lib_path)

    return

def lib_func(name, args):
    """call a function from a fortran library"""
    global bitci_registry, bitci_intent
    global bitsi_registry, bitsi_intent
    global bitwf_registry, bitwf_intent
    global overlap_registry, overlap_intent
    global mrsf_registry, mrsf_intent
    global scf_registry, scf_intent
    global grid_registry, grid_intent
    global sym_registry, sym_intent
    global lib_objs

    if name in bitci_registry:
        arg_list   = bitci_registry[name]
        arg_intent = bitci_intent[name]
    elif name in bitsi_registry:
        arg_list   = bitsi_registry[name]
        arg_intent = bitsi_intent[name]
    elif name in bitwf_registry:
        arg_list   = bitwf_registry[name]
        arg_intent = bitwf_intent[name]
    elif name in overlap_registry:
        arg_list   = overlap_registry[name]
        arg_intent = overlap_intent[name]
    elif name in mrsf_registry:
        arg_list   = mrsf_registry[name]
        arg_intent = mrsf_intent[name]
    elif name in scf_registry:
        arg_list   = scf_registry[name]
        arg_intent = scf_intent[name]
    elif name in grid_registry:
        arg_list   = grid_registry[name]
        arg_intent = grid_intent[name]
    elif name in sym_registry:
        arg_list   = sym_registry[name]
        arg_intent = sym_intent[name]
    else:
        sys.exit('function: '+str(name)+' not found.') 

    arg_ctype = []
    arg_ptr   = []
    for i in range(len(args)):

        # zero-copy array arguments: pass the address of an F-contiguous
        # float64 ('dptr') or int32 ('iptr') ndarray (the Fortran side
        # reads/writes it in place)
        if arg_list[i] in ('dptr', 'iptr'):
            arr = args[i]
            want = np.float64 if arg_list[i] == 'dptr' else np.int32
            if not (isinstance(arr, np.ndarray) and arr.dtype == want
                    and arr.flags['F_CONTIGUOUS']):
                sys.exit('lib_func: '+arg_list[i]+' argument '+str(i)+' of '+name+
                         ' must be an F-contiguous '+np.dtype(want).name+' ndarray')
            c_arg = arr.ctypes.data_as(ctypes.c_void_p)
            arg_ctype.append(c_arg)
            arg_ptr.append(c_arg)
            continue
        
        # if argument is a string, pad to a length of 255 characters
        if isinstance(args[i], str):
            arg = args[i].ljust(255)
        elif isinstance(args[i], list):
            arg = [iarg.ljust(255) if isinstance(iarg, str) 
                                else iarg for iarg in args[i]]
        else:
            arg = args[i]
        c_arg = convert.convert_ctypes(arg, dtype=arg_list[i])

        arg_ctype.append(c_arg)

        if isinstance(arg, (list, np.ndarray, str)):
            arg_ptr.append(c_arg)
        else:
            arg_ptr.append(ctypes.byref(c_arg))

    if name in bitci_registry:
        # this is hacky -- probably a better way
        if len(args) > 0:
            getattr(lib_objs['bitci'], name)(*arg_ptr)
        else:
            getattr(lib_objs['bitci'], name)()
    elif name in bitsi_registry:
        if len(args) > 0:
            getattr(lib_objs['bitsi'], name)(*arg_ptr)
        else:
            getattr(lib_objs['bitsi'], name)()
    elif name in bitwf_registry:
        if len(args) > 0:
            getattr(lib_objs['bitwf'], name)(*arg_ptr)
        else:
            getattr(lib_objs['bitwf'], name)()
    elif name in overlap_registry:
        if len(args) > 0:
            getattr(lib_objs['overlap'], name)(*arg_ptr)
        else:
            getattr(lib_objs['overlap'], name)()
    elif name in mrsf_registry:
        if len(args) > 0:
            getattr(lib_objs['mrsf'], name)(*arg_ptr)
        else:
            getattr(lib_objs['mrsf'], name)()
    elif name in scf_registry:
        if len(args) > 0:
            getattr(lib_objs['scf'], name)(*arg_ptr)
        else:
            getattr(lib_objs['scf'], name)()
    elif name in grid_registry:
        if len(args) > 0:
            getattr(lib_objs['grid'], name)(*arg_ptr)
        else:
            getattr(lib_objs['grid'], name)()
    elif name in sym_registry:
        if len(args) > 0:
            getattr(lib_objs['sym'], name)(*arg_ptr)
        else:
            getattr(lib_objs['sym'], name)()
            
    args_out = ()
    for i in range(len(args)):
        if arg_intent[i] in ('out', 'inout') and arg_list[i] in ('dptr', 'iptr'):
            args_out += (args[i],)
        elif arg_intent[i] == 'out':
            if isinstance(args[i], list):
                args_out += (np.ndarray((len(args[i]),), 
                          buffer=arg_ctype[i], dtype=arg_list[i]),)
            elif isinstance(args[i], np.ndarray):
                args_out += (np.ndarray((args[i].size,),
                          buffer=arg_ctype[i], dtype=arg_list[i]),)
            elif isinstance(args[i], str):
                args_out += (bytes.decode(arg_ctype[i].value),)
            else:
                args_out += (arg_ctype[i].value,)
    
    if len(args_out) == 1:
        return args_out[0]
    else:
        return args_out

#
def lib_exists(name):
    """check if the library name 'name' exists in 
       lib_objs dictionary"""
    global lib_objs

    return name in lib_objs.keys()

