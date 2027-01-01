"""
Overlaps between MRSF-TDDFT states of two geometries through the libmrsf
overlap module: exact overlaps (MRSF-TDDFT and CV-MRSF-TDDFT) or, for
MRSF-TDDFT only, the truncated Leibniz formula of Lee, Kim, Lee, Choi,
JCTC 15, 882 (2019). PySCF supplies the AO overlap matrix between the two
molecules; everything else is evaluated in the library.
"""
import sys
import numpy as np
from pyscf import gto
import graci.core.libs as libs

methods = {'exact': 0, 'tlf0': 1, 'tlf1': 2, 'tlf2': 3}


def _ncols(x, nC, nocca, nvirb, text):
    """columns of the amplitude vectors x (xdim, n): nocca (MRSF) or nocca + 4 nC (CV-MRSF)"""
    if x.shape[0] not in (nvirb*nocca, nvirb*(nocca + 4*nC)):
        sys.exit(text + ' have ' + str(x.shape[0]) + ' elements; expected '
                 + str(nvirb*nocca) + ' (mrsf) or ' + str(nvirb*(nocca + 4*nC)) + ' (cv-mrsf)')
    return x.shape[0] // nvirb


def state_overlap(Sao, Cb, Ck, occ_b, occ_k, mult, xb, xk, method='exact', align=True):
    """overlap matrix (nb, nk) between the bra states with compressed
    amplitudes xb (xdim, nb) in the MOs Cb (nao_b, nmo) and the ket states
    xk (xdim, nk) in Ck (nao_k, nmo); Sao (nao_b, nao_k) is the AO overlap
    matrix between the two geometries; occ_b/occ_k the reference
    occupations; align: align the ket MOs to the bra MOs within each
    orbital class (orthogonal Procrustes rotations from the MO overlap
    blocks, ket amplitudes transformed accordingly); only the TLF overlaps
    depend on it. Returns (S, ierr): ierr 0 ok, 1 orbital-class mismatch,
    3 bad method, 4 SVD failure, 8 invalid amplitude dimension, 9 TLF
    overlaps requested for CV-MRSF vectors."""
    if method not in methods:
        sys.exit('MRSF overlaps: unknown method ' + str(method) + ' (exact|tlf0|tlf1|tlf2)')
    Cb = np.asfortranarray(Cb, dtype=np.float64)
    Ck = np.asfortranarray(Ck, dtype=np.float64)
    Sao = np.asfortranarray(Sao, dtype=np.float64)
    xb = np.asfortranarray(np.reshape(xb, (xb.shape[0], -1)), dtype=np.float64)
    xk = np.asfortranarray(np.reshape(xk, (xk.shape[0], -1)), dtype=np.float64)
    nao_b, nmo = Cb.shape
    nao_k = Ck.shape[0]
    nb, nk = xb.shape[1], xk.shape[1]
    occ_b = np.asfortranarray(occ_b, dtype=np.float64)
    occ_k = np.asfortranarray(occ_k, dtype=np.float64)
    nC = int(np.sum(np.abs(occ_b - 2.0) < 1.0e-6))
    nocca, nvirb = nC + 2, nmo - nC
    ncol = [_ncols(x, nC, nocca, nvirb, 'MRSF overlaps: the ' + side + ' amplitude vectors')
            for side, x in (('bra', xb), ('ket', xk))]
    S = np.zeros((nb, nk), dtype=np.float64, order='F')
    args = (nao_b, nao_k, nmo, occ_b, occ_k, int(mult), methods[method], int(bool(align)), nb, nk,
            ncol[0], ncol[1], Cb, Ck, Sao, xb, xk, S, 0)
    S, ierr = libs.lib_func('mrsf_state_overlap', args)
    return np.array(S), int(ierr)


def align_vectors(Sao, Cb, Ck, occ_b, occ_k, mult, mode, xk):
    """warm-start transformation of the vectors xk (xdim, nk) of a previous
    geometry (MOs Ck) to the present MOs Cb: the ket MOs are aligned to the
    bra MOs within the orbital classes (orthogonal Procrustes rotations of
    the MO overlap blocks) and the vectors are transformed accordingly.
    mode 0: amplitude vectors (MRSF or CV-MRSF); mode 1: Z-vector-type
    matrices in the (nvirb, nocca) layout (no reference sign). Sao (nao_b, nao_k) is
    the AO overlap matrix between the two geometries. Returns
    (aligned vectors, dmin (3) = smallest aligned diagonal MO overlap of the
    core, SOMO and virtual classes, ierr: 0 ok, 1 class mismatch, 4 SVD
    failure, 8 bad dimension)."""
    Cb = np.asfortranarray(Cb, dtype=np.float64)
    Ck = np.asfortranarray(Ck, dtype=np.float64)
    Sao = np.asfortranarray(Sao, dtype=np.float64)
    xk = np.asfortranarray(np.reshape(xk, (np.shape(xk)[0], -1)), dtype=np.float64).copy(order='F')
    nao_b, nmo = Cb.shape
    nao_k = Ck.shape[0]
    nk = xk.shape[1]
    occ_b = np.asfortranarray(occ_b, dtype=np.float64)
    occ_k = np.asfortranarray(occ_k, dtype=np.float64)
    nC = int(np.sum(np.abs(occ_k - 2.0) < 1.0e-6))
    nocca, nvirb = nC + 2, nmo - nC
    ncol = _ncols(xk, nC, nocca, nvirb, 'MRSF warm start: the vectors')
    dmin = np.zeros(3, dtype=np.float64)
    args = (nao_b, nao_k, nmo, occ_b, occ_k, int(mult), int(mode), nk, ncol,
            Cb, Ck, Sao, xk, dmin, 0)
    xk, dmin, ierr = libs.lib_func('mrsf_align_vectors', args)
    return np.array(xk), np.array(dmin), int(ierr)


def overlap(bra, ket, trans_list, method='exact', align=True, rep='adiabatic'):
    """
    <bra_I|ket_J> for all pairs of states in trans_list, a nested list over
    [bra_irrep][ket_irrep] of [bra_st, ket_st] pairs (0-based, within-irrep
    indices) as built by Interaction.ci_pair_list(..., sym_blk=True);
    returns the same nested layout of overlap values (the layout expected
    by Overlap.build_ci_overlaps). bra and ket are Mrsftddft objects of
    two geometries (same basis, same reference occupation pattern).
    """
    nirr_bra = bra.n_irrep()
    nirr_ket = ket.n_irrep()
    out = [[[] for i in range(nirr_ket)] for j in range(nirr_bra)]
    if bra.mult != ket.mult:
        # exact by the (+ / -) mirror structure of the two manifolds
        for bi in range(nirr_bra):
            for ki in range(nirr_ket):
                out[bi][ki] = np.zeros(len(trans_list[bi][ki]))
        return out
    Sao = gto.intor_cross('int1e_ovlp', bra.scf.mol.mol_obj, ket.scf.mol.mol_obj)
    Cb, Ck = np.asarray(bra.mos), np.asarray(ket.mos)
    # all requested states of both objects in one library call
    xb_blocks, xk_blocks, boff, koff = [], [], {}, {}
    for bi in bra.irreps_nonzero():
        x = np.asarray(bra.amps[rep][bi])
        if x.shape[1] == 0:
            continue
        boff[bi] = sum(b.shape[1] for b in xb_blocks)
        xb_blocks.append(x)
    for ki in ket.irreps_nonzero():
        x = np.asarray(ket.amps[rep][ki])
        if x.shape[1] == 0:
            continue
        koff[ki] = sum(b.shape[1] for b in xk_blocks)
        xk_blocks.append(x)
    S, ierr = state_overlap(Sao, Cb, Ck, bra.occ_ref, ket.occ_ref, bra.mult,
                            np.concatenate(xb_blocks, axis=1), np.concatenate(xk_blocks, axis=1),
                            method, align)
    if ierr == 1:
        sys.exit('MRSF overlaps: the bra and ket objects have different orbital-class structures')
    if ierr == 3:
        sys.exit('MRSF overlaps: unknown method ' + str(method))
    if ierr == 4:
        sys.exit('MRSF overlaps: SVD failure in the MO alignment')
    if ierr == 8:
        sys.exit('MRSF overlaps: inconsistent amplitude dimensions')
    if ierr == 9:
        sys.exit('MRSF overlaps: CV-MRSF-TDDFT states have exact overlaps only')
    for bi in range(nirr_bra):
        for ki in range(nirr_ket):
            pairs = trans_list[bi][ki]
            vals = np.zeros(len(pairs))
            for n, (bst, kst) in enumerate(pairs):
                vals[n] = S[boff[bi] + bst, koff[ki] + kst]
            out[bi][ki] = vals
    return out
