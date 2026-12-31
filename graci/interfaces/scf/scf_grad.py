"""
Nuclear gradients of the native SCF backend ($scf gradient = true): RHF/ROHF
and RKS/ROKS (LDA, GGA, global hybrids) with density fitting. The kernels are
in libscf (graci/dep/scf/src/grad): derivative integrals come from libcint
shell by shell and are contracted as they are made; the two-electron
densities are built from the occupied-orbital slab the last Fock build left
in the library. This module supplies what the library takes from PySCF (the
AO and auxiliary shells in one set of libcint arrays, the Cholesky factor of
the auxiliary metric, the nuclear charges, the atoms of the grid points) and
adds the response of the quadrature weights (libgrid).

The gradient is that of the density-fitted energy (the auxiliary basis moves
with the atoms) and, for DFT with grid_response = true, of the quadrature
itself (grid points and weights move with the atoms), so it is the exact
derivative of the energy the SCF reports.

With a point group (D2h and subgroups, molecule in the standard orientation)
the one-electron and 3-centre derivative integrals run over the
symmetry-unique atom pairs and triples only (petite list of Dupuis and
King): the kernels weight the representative of every orbit with the size
of the orbit, and the projection of the result onto the totally symmetric
irrep is the sum over all pairs and triples. This needs densities that are
totally symmetric under the operations used: the library tests the SCF
densities and falls back to the full lists; the callers of the stateless
kernels give a sym.Subgroup under which their densities are symmetric.
"""

import sys
import time
import numpy as np
import scipy.linalg
from pyscf import gto, symm
from pyscf.grad import rhf as rhf_grad
import graci.core.libs as libs
import graci.interfaces.sym.sym as sym

# the parts of the gradient (Scf.grad_info['parts_max'] in this order)
PARTS = ['nuclear repulsion', 'kinetic', 'nuclear attraction', 'overlap',
         'DF 3-centre', 'DF 2-centre', 'XC fixed grid', 'XC grid translation',
         'XC weight response']

# statistics returned by scf_dfgrad_fam (seconds are thread averages
# except the wall times); values_all: integral values of the full list,
# operations: those of the petite list (1: full list)
DF_STATS = ['time_cint', 'time_tiles', 'time_dots', 'values', 'tasks', 'tiles', 'max_tile',
            'time_3c', 'time_2c', 'values_all', 'operations']

# error codes of the library (the higher ones: scf_hess.py)
ERRORS = {11: 'no SCF state in the library',
          12: 'the libcint arrays do not match the basis',
          13: 'the Cholesky factor of the auxiliary metric is not the factor of the DF tensor '
              '(PySCF fell back to an eigendecomposition: linearly dependent auxiliary basis)',
          14: 'the energies recomputed for the gradient differ from those of the last Fock build',
          15: 'the grid of the gradient differs from the grid of the SCF',
          20: 'the table of atom images cannot serve a petite list'}


def symmetrise(pymol, de):
    """
    Projection of the vectors de (..., natm, 3) onto the totally symmetric
    irrep of the computational point group of pymol, with the elements of
    the group where the molecule object has them (origin _symm_orig, axes
    _symm_axes); the projector is libsym's. PySCF's rhf_grad.symmetrize is
    not used: it detects the point group again from the geometry, which
    fails for molecules with a non-Abelian full point group and would not
    follow a pinned symmetry frame (Molecule.pin_symmetry)
    """
    grp = pymol.groupname
    if grp not in symm.param.OPERATOR_TABLE:
        return rhf_grad.symmetrize(pymol, de)
    try:
        return sym.Symmetry(pymol).project_vectors(de)
    except sym.SymmetryError as err:
        sys.exit('\n symmetrise: ' + str(err) + '\n')


def metric_factor(auxmol, keyword='gradient'):
    """lower Cholesky factor of the auxiliary Coulomb metric (P|Q), the
    factor PySCF uses for its DF tensor (df.incore.cholesky_eri)"""
    try:
        L = scipy.linalg.cholesky(auxmol.intor('int2c2e', hermi=1), lower=True)
    except scipy.linalg.LinAlgError:
        sys.exit('\n $scf ' + keyword + ': the auxiliary Coulomb metric is not positive '
                 'definite (linearly dependent auxiliary basis)\n')
    return np.asfortranarray(L)


def conc_arrays(pymol, auxmol):
    """the AO and auxiliary shells in one set of libcint arrays (AO atoms
    and shells first)"""
    atm, bas, env = gto.conc_env(pymol._atm, pymol._bas, pymol._env,
                                 auxmol._atm, auxmol._bas, auxmol._env)
    return (np.ascontiguousarray(atm, dtype=np.int32),
            np.ascontiguousarray(bas, dtype=np.int32),
            np.ascontiguousarray(env, dtype=float))


def library_arrays(scf_obj, mf, pymol, auxmol, cderi, unique, petite, keyword='gradient'):
    """
    what the derivative kernels take from PySCF and libgrid (arguments as
    in gradient; keyword names the calculation in the error messages):
    number of auxiliary functions, Cholesky factor of their metric (a
    dummy with the symmetry-blocked DF tensor, whose factors the library
    has), libcint arrays, nuclear charges, number of grid points (0: HF)
    and their atoms (from 1; 0: unknown), and whether the quadrature
    moves with the atoms. With petite the library gets the tables of the
    auxiliary functions.
    """
    naux = int(auxmol.nao_nr())
    if cderi is None:
        # the library has the factors of the blocks of the metric
        L = np.zeros((1, 1), order='F')
    else:
        if cderi.shape[0] != naux:
            sys.exit('\n $scf ' + keyword + ': the DF tensor has ' + str(cderi.shape[0]) + ' vectors for '
                     + str(naux) + ' auxiliary functions (linearly dependent auxiliary basis)\n')
        L = metric_factor(auxmol, keyword)
    atm, bas, env = conc_arrays(pymol, auxmol)
    zc = np.asarray(pymol.atom_charges(), dtype=float)

    # atoms of the grid points (libgrid), for the grid translation term
    is_dft = scf_obj.xc != 'hf'
    wresp = is_dft and bool(scf_obj.grid_response)
    ng, own = 0, np.zeros(1, dtype=np.int32)
    if is_dft:
        grids = mf.grids
        ng = int(grids.weights.size) if unique is None else int(unique[0].size)
        if getattr(grids, '_resp', None) is None:
            if wresp:
                sys.exit('\n $scf ' + keyword + ': the grid response needs the libgrid quadrature '
                         'grid; set grid_response = false\n')
            own = np.zeros(ng, dtype=np.int32)
        elif unique is None:
            own = np.ascontiguousarray(grids.atm_idx + 1, dtype=np.int32)
        else:
            own = np.ascontiguousarray(grids.atm_idx[unique[0]] + 1, dtype=np.int32)

    # petite list: tables of the auxiliary functions for the library
    if petite is not None:
        try:
            pimg, psgn = petite.basis_tables(auxmol)
        except sym.SymmetryError as err:
            sys.exit('\n $scf ' + keyword + ': auxiliary basis: ' + str(err) + '\n')
        ierr = libs.lib_func('scf_set_aux_symmetry', [naux, petite.nop, pimg, psgn, 0])
        if ierr != 0:
            sys.exit('\n scf_set_aux_symmetry: error ' + str(ierr) + '\n')
    return naux, L, atm, bas, env, zc, ng, own, wresp


def gradient(scf_obj, mf, pymol, auxmol, cderi, Fa, Fb, unique=None, petite=None):
    """
    gradient (natm, 3), Hartree/Bohr, in the frame of pymol, of the SCF
    state that libscf holds (call between scf_run and scf_free), and a
    dict of timings and diagnostics. auxmol: the auxiliary basis; cderi:
    PySCF's DF tensor that the library uses, or None if it uses its
    symmetry-blocked tensor. Fa, Fb: the spin Fock matrices returned by
    scf_run (F-ordered).

    unique = (indices, orbit sizes): the library session runs on these
    symmetry-unique points of the grid object (weights m_u w_u). The XC
    terms are then skeleton sums over the unique points: the fixed-grid
    and translation parts from the library, the weight response with the
    integrand m_u q_u on the unique points; their projections onto the
    totally symmetric irrep are the terms of the full grid.

    petite: the sym.Symmetry object of the molecule whose tables the
    library session has (scf_set_symmetry), or None. With it the library
    is asked for the petite list. If it finds the orbitals pure and the
    densities totally symmetric, the one-electron and 3-centre parts are
    sums over the symmetry-unique atom pairs and triples, projected here.
    """
    t_start = time.time()
    natm = pymol.natm
    naux, L, atm, bas, env, zc, ng, own, wresp = library_arrays(scf_obj, mf, pymol, auxmol, cderi, unique, petite)
    grids = mf.grids if ng > 0 else None

    opts = np.array([1.0 if wresp else 0.0, 0.0, 0.0, 0.0 if petite is None else 1.0])
    grad = np.zeros((3, natm), order='F')
    parts = np.zeros((3, natm, 8), order='F')
    qxc = np.zeros(max(ng, 1))
    tg = np.zeros(16)
    t_setup = time.time() - t_start
    (grad, parts, qxc, tg, ierr) = libs.lib_func(
        'scf_gradient', [natm, atm.shape[0], bas.shape[0], env.size, atm.ravel(), bas.ravel(), env,
                         pymol.nbas, naux, L, zc, Fa, Fb, ng, own, opts, grad, parts, qxc, tg, 0])
    if ierr != 0:
        sys.exit('\n scf_gradient: error ' + str(ierr) + ' (' + ERRORS.get(ierr, 'unknown') + ')\n')
    t_lib = time.time() - t_start - t_setup
    # petite list: operations used (0: full lists), values of the full list
    pl = libs.lib_func('scf_petite_stats', [np.zeros(10)])
    used = bool(pl[0] > 0.5)

    # response of the quadrature weights
    t0 = time.time()
    de = np.array(grad.T)
    dw = np.zeros((natm, 3))
    if wresp:
        from graci.interfaces.grid.grid import weight_response
        if unique is None:
            dw = weight_response(grids, qxc[:ng])
        else:
            dw = weight_response(grids, qxc[:ng]*unique[1], index=unique[0])
        de += dw
    t_wresp = time.time() - t0

    pall = np.ascontiguousarray(parts.transpose(2, 1, 0))
    if unique is not None or used:
        # skeleton sums: these parts and the total are projected before
        # the diagnostics (the other parts are sums over everything)
        de = symmetrise(pymol, de)
    if unique is not None:
        pall[6:8] = symmetrise(pymol, pall[6:8])
        dw = symmetrise(pymol, dw)
    if used:
        # with the 2-centre part, whose asymmetric rounding error cancels
        # that of the complete 3-centre part
        pall[1:6] = symmetrise(pymol, pall[1:6])
    pmax = [float(np.abs(pall[i]).max()) for i in range(8)] + [float(np.abs(dw).max())]
    sum_rule = float(np.abs(de.sum(axis=0)).max())
    if pymol.symmetry and unique is None and not used:
        de = symmetrise(pymol, de)

    info = {'time_total'    : float(time.time() - t_start),
            'time_library'  : float(t_lib),
            'time_setup'    : float(t_setup),
            'time_wresp'    : float(t_wresp),
            'time_prepare'  : float(tg[0]),
            'time_3c'       : float(tg[1]),
            'time_3c_cint'  : float(tg[2]),
            'time_3c_tiles' : float(tg[3]),
            'time_3c_dots'  : float(tg[4]),
            'time_2c'       : float(tg[5]),
            'time_1e'       : float(tg[6]),
            'time_xc'       : float(tg[7]),
            'time_xc_ao'    : float(tg[8]),
            'time_xc_dgemm' : float(tg[9]),
            'values_3c'     : float(tg[10]),
            'tasks_3c'      : int(tg[11]),
            'max_tile'      : int(tg[12]),
            'energy_dev'    : float(tg[14]),
            'probe_dev'     : float(tg[15]),
            'grid_response' : bool(wresp),
            'grid_unique'   : bool(unique is not None),
            # petite list: asked for, used, operations, integral values of
            # the full list of the 3-centre term, deviations of the density
            # and the energy-weighted density from their projections, largest
            # part of an occupied orbital outside its irrep
            'petite_asked'  : bool(pl[7] > 0.5),
            'petite'        : used,
            'petite_ops'    : int(pl[0]),
            'values_3c_all' : float(pl[1]),
            'petite_dev'    : [float(pl[3]), float(pl[4]), float(pl[8])],
            'sum_rule'      : sum_rule,
            'parts_max'     : pmax,
            # the parts themselves, (9, natm, 3) in the order of PARTS
            'parts'         : np.concatenate([pall, dw[None]], axis=0)}
    return de, info


# ----------------------------------------------------------------------
# stateless kernels (no SCF session): used by the MRSF gradient driver
# ----------------------------------------------------------------------
def df_gradient_vectors(pymol, auxmol, vform, sc, X=None, gam=None, Dm=None, cv=None,
                        kptr=None, Lf=None, Rf=None, gpq=None, tile_bytes=0.0, sub=None):
    """
    Density-fitted two-electron gradient terms of nvec vectors in one pass
    over the derivative integrals (libcint, contracted as they are made).
    vform[v] gives the form of the three-index density of vector v:
      1  Gamma^P = X gam^P X^T          X (nao, ka), gam (ka, ka, naux, n1)
      2  Gamma^P = Dm c_P               Dm (nao, nao, n2), cv (naux, n2)
      3  Gamma^P = L^P R^T + R L^P^T    columns kptr[v]:kptr[v+1] of
                                        Lf (nao, ktot, naux) and Rf (nao, ktot)
    (n1, n2: the vectors of form 1 and 2 in their order; all arrays
    F-ordered) and returns, as (nvec, natm, 3) arrays,
      g3[A] = -sc sum_{m in A} (grad m n|P) Gamma^P_mn
              +sc sum_{P in A} (grad m n|P) Gamma^P_mn
      g2[A] = sum_{P in A, Q} (grad P|Q) gpq_PQ,   gpq (naux, naux, nvec) symmetric
    and a dict of statistics (DF_STATS).

    sub: a sym.Subgroup under which the three-index densities of all the
    vectors are totally symmetric. The 3-centre integrals then run over
    the symmetry-unique atom triples (petite list) and g3 and g2 are projected
    onto the vectors that are totally symmetric under the subgroup. Of
    the auxiliary index of gam, cv and Lf only the functions on the atoms
    sub.lead are read; there these fitted quantities have to be symmetric
    to rounding error (sub.project_fitted), not only to the error of the
    solution of the fitting equations.
    """
    libs.lib_load('scf')
    atm, bas, env = conc_arrays(pymol, auxmol)
    natm, nao, naux = pymol.natm, pymol.nao_nr(), int(auxmol.nao_nr())
    nvec = len(vform)
    vform = np.asfortranarray(vform, dtype=np.int32)
    sc = np.asfortranarray(sc, dtype=float)
    dum = np.zeros(1)
    X, gam, Dm, cv, Lf, Rf = (dum if a is None else a for a in (X, gam, Dm, cv, Lf, Rf))
    ka = X.shape[1] if X.ndim == 2 else 1
    if kptr is None:
        kptr = np.zeros(nvec + 1)
    kptr = np.asfortranarray(kptr, dtype=np.int32)
    if gpq is None:
        gpq = np.zeros((naux, naux, nvec), order='F')
    opts = np.array([tile_bytes, 0.0, 0.0, 0.0])
    g3 = np.zeros((3, natm, nvec), order='F')
    g2 = np.zeros((3, natm, nvec), order='F')
    tg = np.zeros(16)
    head = [natm, atm.shape[0], bas.shape[0], env.size, atm.ravel(), bas.ravel(), env,
            pymol.nbas, bool(pymol.cart), nao, naux, nvec, vform, sc, ka, X, gam, Dm,
            cv, kptr, Lf, Rf, gpq, opts]
    if sub is None or sub.nsym < 2:
        name = 'scf_dfgrad_fam'
        (g3, g2, tg, ierr) = libs.lib_func(name, head + [g3, g2, tg, 0])
    else:
        name = 'scf_dfgrad_sym'
        (g3, g2, tg, ierr) = libs.lib_func(name, head + [sub.nsym, sub.simg, g3, g2, tg, 0])
    if ierr != 0:
        sys.exit('\n ' + name + ': error ' + str(ierr) + ' (' + ERRORS.get(ierr, 'unknown') + ')\n')
    stats = {k: float(tg[i]) for i, k in enumerate(DF_STATS)}
    g3 = np.ascontiguousarray(g3.transpose(2, 1, 0))
    g2 = np.ascontiguousarray(g2.transpose(2, 1, 0))
    if name == 'scf_dfgrad_sym':
        # the 2-centre term is projected as well: the rounding error of the
        # fitting equations (times the condition number of the metric) has
        # an asymmetric part that cancels between the complete 3- and
        # 2-centre terms and would be left over here
        g3 = sub.project_vectors(g3)
        g2 = sub.project_vectors(g2)
    return g3, g2, stats


def one_electron_gradient(pymol, D, W, sub=None):
    """
    One-electron gradient terms of nvec densities D (nvec, nao, nao) and
    energy-weighted densities W (nvec, nao, nao) (their symmetric parts
    are used): kinetic + nuclear attraction sum D h^x and overlap
    -sum W S^x, each (nvec, natm, 3), and the nuclear repulsion gradient
    (natm, 3). All-electron Hamiltonian (no effective core potentials).

    sub: a sym.Subgroup under which all D and W are totally symmetric:
    the integrals run over the symmetry-unique atom pairs and triples
    (petite list) and the terms are projected onto the vectors that are
    totally symmetric under the subgroup.
    """
    libs.lib_load('scf')
    natm, nao = pymol.natm, pymol.nao_nr()
    D = np.asarray(D, dtype=float)
    W = np.asarray(W, dtype=float)
    nvec = D.shape[0]
    Df = np.empty((nao, nao, nvec), order='F')
    Wf = np.empty((nao, nao, nvec), order='F')
    for v in range(nvec):
        Df[:, :, v] = 0.5*(D[v] + D[v].T)
        Wf[:, :, v] = 0.5*(W[v] + W[v].T)
    atm = np.ascontiguousarray(pymol._atm, dtype=np.int32)
    bas = np.ascontiguousarray(pymol._bas, dtype=np.int32)
    env = np.ascontiguousarray(pymol._env, dtype=float)
    zc = np.asarray(pymol.atom_charges(), dtype=float)
    gk, gv, go = (np.zeros((3, natm, nvec), order='F') for _ in range(3))
    gn = np.zeros((3, natm), order='F')
    head = [natm, pymol.nbas, env.size, atm.ravel(), bas.ravel(), env, bool(pymol.cart),
            nao, nvec, Df, Wf, zc]
    if sub is None or sub.nsym < 2:
        name = 'scf_onegrad'
        (gk, gv, go, gn, ierr) = libs.lib_func(name, head + [gk, gv, go, gn, 0])
    else:
        name = 'scf_onegrad_sym'
        (gk, gv, go, gn, ierr) = libs.lib_func(name, head + [sub.nsym, sub.simg, gk, gv, go, gn, 0])
    if ierr != 0:
        sys.exit('\n ' + name + ': error ' + str(ierr) + ' (' + ERRORS.get(ierr, 'unknown') + ')\n')
    gh = np.ascontiguousarray((gk + gv).transpose(2, 1, 0))
    gs = np.ascontiguousarray(go.transpose(2, 1, 0))
    if name == 'scf_onegrad_sym':
        gh = sub.project_vectors(gh)
        gs = sub.project_vectors(gs)
    return gh, gs, np.ascontiguousarray(gn.T)


def symmetric_unique_points(pymol, grids, X, kb, tol=1e-10):
    """
    (indices, orbit sizes, Symmetry object) for a skeleton quadrature of
    the densities of the factor X = [closed (kb columns) | open]: the
    symmetry-unique points of the grid object, if it has them and both
    densities are totally symmetric (no element differs from the
    projection by more than tol); else None
    """
    if getattr(grids, 'sym_status', 'none') != 'ok' or getattr(grids, 'sym_index', None) is None:
        return None
    try:
        S = sym.Symmetry(pymol)
        tables = S.basis_tables(pymol)
        for Y in (X[:, :kb], X[:, kb:]):
            if Y.shape[1] == 0:
                continue
            D = np.asfortranarray(Y @ Y.T)
            if np.abs(S.project_matrix(D, tables) - D).max() > tol:
                return None
    except sym.SymmetryError:
        return None
    return grids.sym_index, grids.sym_mult, S


def xc_gradient_terms(pymol, xc, grids, X, kb, unique=True):
    """
    XC gradient terms (LDA, GGA) of the spin densities D_a = X X^T,
    D_b = X_c X_c^T of X (nao, ka) = [closed | open] with kb closed columns
    (ka = kb: closed shell, D = 2 X X^T) on the grid `grids`: the
    fixed-grid part and, for a libgrid grid, the grid response (weight
    derivatives + translation of the grid points with their atoms),
    each (natm, 3); E_xc. Without the libgrid data the response is None.

    unique: with a point group (grid with symmetry-unique points) and
    totally symmetric densities the sums run over the unique points
    (weights m_u w_u) and the terms are projected onto the totally
    symmetric irrep, which gives the terms of the full grid.
    """
    from graci.interfaces.scf import scf_native
    libs.lib_load('scf')
    natm, nao = pymol.natm, pymol.nao_nr()
    X = np.asfortranarray(X, dtype=float)
    ka = X.shape[1]
    ids, fam, coefs = scf_native.libxc_components(xc)
    if grids.coords is None:
        grids.build()
    resp = getattr(grids, '_resp', None) is not None
    uniq = symmetric_unique_points(pymol, grids, X, int(kb)) if unique else None
    if uniq is None:
        xyz = np.asfortranarray(np.asarray(grids.coords, dtype=float).T)
        w = np.ascontiguousarray(grids.weights, dtype=float)
        ng = int(w.size)
        own = np.ascontiguousarray(grids.atm_idx + 1, dtype=np.int32) if resp else np.zeros(ng, dtype=np.int32)
    else:
        index, mult, S = uniq
        xyz = np.asfortranarray(np.asarray(grids.coords, dtype=float)[index].T)
        w = np.ascontiguousarray(np.asarray(grids.weights, dtype=float)[index]*mult)
        ng = int(w.size)
        own = (np.ascontiguousarray(grids.atm_idx[index] + 1, dtype=np.int32) if resp
               else np.zeros(ng, dtype=np.int32))
    defix = np.zeros((3, natm), order='F')
    detr = np.zeros((3, natm), order='F')
    q = np.zeros(ng)
    ts = np.zeros(4)
    scf_native.set_basis(pymol)
    (defix, detr, q, exc, ts, ierr) = libs.lib_func(
        'scf_xcgrad', [nao, ka, int(kb), X, len(ids), np.array(ids, dtype=np.int32),
                       np.array(fam, dtype=np.int32), np.array(coefs, dtype=float), 2 if ka > kb else 1,
                       natm, ng, xyz, w, own, defix, detr, q, 0.0, ts, 0])
    libs.lib_func('scf_free_session', [])
    if ierr != 0:
        sys.exit('\n scf_xcgrad: error ' + str(ierr) + '\n')
    response = None
    fixed = np.ascontiguousarray(defix.T)
    if uniq is not None:
        fixed = S.project_vectors(fixed)
    if resp:
        from graci.interfaces.grid.grid import weight_response
        if uniq is None:
            response = weight_response(grids, q) + detr.T
        else:
            response = S.project_vectors(weight_response(grids, q*mult, index=index) + detr.T)
    return fixed, response, float(exc)
