"""
Module for initialising/finalising the mrsf (MRSF-TDDFT) library
"""

import numpy as np
import scipy.linalg
import graci.core.libs as libs
import graci.core.ao2mo as ao2mo

# metric of the auxiliary basis of the integrals in symmetry blocks that the
# library holds (see metric)
_held = {}


def stamp(ci_method):
    """identity of the MO integrals of a CI object (geometry + MOs)"""
    return ao2mo.mo_stamp(ci_method.scf.mol.crds, ci_method.mos)

#
def init(ci_method, fock_mo):
    """
    Initialise the mrsf library for the Mrsftddft object ci_method.
    fock_mo: (2, nmo, nmo) array of the alpha/beta spin Fock matrices
    of the reference in the MO basis of ci_method.mos
    """

    nmo   = ci_method.nmo
    nel   = ci_method.nel
    mosym = np.array(ci_method.mosym, dtype=np.int64)
    occ   = np.array(ci_method.occ_ref, dtype=float)
    moen  = np.array(ci_method.emo, dtype=float)
    fa    = np.reshape(np.asarray(fock_mo[0], dtype=float), (nmo*nmo), order='F')
    fb    = np.reshape(np.asarray(fock_mo[1], dtype=float), (nmo*nmo), order='F')
    chf   = float(ci_method.chf_eff)
    spc   = np.array(ci_method.spc_eff, dtype=float)
    escf  = float(ci_method.scf.energy)

    if ci_method.scf.mol.sym_indx <= 0:
        pgrp = 1
    else:
        pgrp = ci_method.scf.mol.sym_indx + 1

    args = (nmo, nel, int(ci_method.scf.mult), mosym, occ, moen, fa, fb,
            chf, spc, escf, pgrp, ci_method.label, ci_method.verbose)
    libs.lib_func('mrsf_initialise', args)

    return

#
def init_ints(ci_method, eri_file, mo_ints=None, mem_budget=None):
    """load the density-fitted MO integrals. With a point group and the
    native SCF: in symmetry blocks (ao2mo.BlockedTensor), from the Ao2mo
    object mo_ints if it holds them for the same geometry and MOs, else made
    here; no file is involved. Otherwise the packed tensor that mo_ints
    holds in memory (double precision) or the one in eri_file. The
    stamp (geometry + MOs) is part of the library's reuse key, so a file
    rewritten under the same name at another geometry is never mistaken
    for the loaded integrals. mem_budget (GB): budget for the exchange
    tensor decision and the work buffers (default: the section's)"""

    stmp = stamp(ci_method)
    budget = float(ci_method.mem_budget if mem_budget is None else mem_budget)
    if load_blocks(ci_method, eri_file, stmp, budget, mo_ints):
        return
    eri_mem = getattr(mo_ints, 'eri_mo', None) if mo_ints is not None else None
    if eri_mem is not None and mo_ints.stamp == stmp \
            and ci_method.precision == 'double' \
            and eri_mem.shape[1] == ci_method.nmo*(ci_method.nmo + 1)//2:
        naux, npair = eri_mem.shape
        # the C-ordered (naux, npair) array is the F-contiguous (npair, naux) matrix
        args = (ci_method.precision, eri_file, ci_method.vv_storage,
                budget, stmp, int(naux), int(npair), eri_mem.T)
        libs.lib_func('mrsf_int_load_mem', args)
        if mo_ints.file_written:
            mo_ints.release()
    else:
        ao2mo.ensure_file(eri_file)
        args = ('df', ci_method.precision, eri_file, ci_method.vv_storage,
                budget, stmp)
        libs.lib_func('mrsf_int_initialise', args)

    return

#
def load_blocks(ci_method, eri_file, stmp, budget, mo_ints):
    """the integrals in symmetry blocks: True if the library holds them now,
    False if they are not made in this form for this reference. The
    library works on a copy sorted by orbital class; the tensor in mo_ints
    is dropped"""

    own = mo_ints is not None and mo_ints.stamp == stmp
    if own and not mo_ints.is_blocked:
        return False
    if libs.lib_func('mrsf_int_reuse_blocks', (eri_file, budget, stmp, 0)) == 0:
        blk = mo_ints.blocks if own else None
        if blk is None:
            blk, note = ao2mo.blocked_tensor(ci_method.scf, ci_method.mos)
            if blk is None:
                return False
        i32 = lambda a: np.asfortranarray(a, dtype=np.int32)
        libs.lib_func('mrsf_int_load_blocks', (eri_file, budget, stmp, blk.norb, blk.sym.nop, i32(blk.irr),
                                               i32(blk.nmo), i32(blk.npair), i32(blk.naux), i32(blk.offs), blk.data))
        _held.update(L=blk.L, aux=blk.aux)
    if own:
        mo_ints.blocks = None
    return True

#
def blocked():
    """True if the library holds the integrals in symmetry blocks"""

    return libs.lib_func('mrsf_int_blocked', (0,)) != 0

#
def metric(auxmol):
    """mrsf_dfgrad.Metric of the auxiliary basis of the loaded integrals"""

    from graci.interfaces.mrsf import mrsf_dfgrad
    if blocked():
        return mrsf_dfgrad.Metric.blocked(_held['L'], _held['aux'])
    return mrsf_dfgrad.Metric(scipy.linalg.cholesky(auxmol.intor('int2c2e', hermi=1), lower=True))

#
def set_frozen_core(nfc):
    """number of doubly occupied MOs (the lowest by orbital energy)
    excluded from the response space; must precede init()"""

    libs.lib_func('mrsf_set_frozen_core', (int(nfc),))

    return

#
def set_variant(variant):
    """'mrsf' or 'cv-mrsf' (response space with the C -> V sets on all
    SOMO states); must precede init()"""

    libs.lib_func('mrsf_set_variant', ({'mrsf': 0, 'cv-mrsf': 1}[variant],))

    return

#
def cv_tables(mult):
    """coupling tables of the CV-MRSF sets G, D, S, T (and U for triplets):
    a dict with nset, theta (set), a, b (x, s, set), o (x, y, pair slot, set),
    fp (pair slot, set), w_co, w_ov (xy, z, s, set), vJ (xy, set, set), vK, cK
    (x, y, set, set); see dep/mrsf/src/cv/mrsf_cv.f90"""

    m = 5
    shapes = [('theta', (m,)), ('a', (2, 2, m)), ('b', (2, 2, m)), ('o', (2, 2, 3, m)), ('fp', (3, m)),
              ('w_co', (3, 2, 2, m)), ('w_ov', (3, 2, 2, m)), ('vJ', (3, m, m)), ('vK', (2, 2, m, m)),
              ('cK', (2, 2, m, m))]
    t = {name: np.zeros(shape, order='F') for name, shape in shapes}
    n = int(libs.lib_func('mrsf_cv_tables', (int(mult), 0) + tuple(t.values()))[0])
    for name in t:
        t[name] = t[name][..., :n]
        if name in ('vJ', 'vK', 'cK'):
            t[name] = t[name][..., :n, :]
    t['nset'] = n

    return t

#
def set_exchange(mode):
    """exchange term of the sigma vectors: 'auto' (explicit (ij|ab) tensor
    when it fits mem_budget, else the DF plane sweep), 'tensor', 'df';
    must precede init_ints()"""

    m = {'auto': 0, 'tensor': 1, 'df': 2}[str(mode).lower()]
    libs.lib_func('mrsf_set_exchange', (m,))

    return

#
def dims():
    """returns (nocca, nvirb, xdim, naux)"""

    return libs.lib_func('mrsf_get_dims', (0, 0, 0, 0))

#
def finalize():
    """finalise the mrsf library"""

    libs.lib_func('mrsf_finalise', ())

    return

#
def report_timings():
    """print the library timings of the current section and reset the
    counters (the loaded integrals are kept)"""

    libs.lib_func('mrsf_report_timings', ())

    return

#
def reset_timings():
    """reset the library timing counters without printing them"""

    libs.lib_func('mrsf_reset_timings', ())

    return
