"""
GRaCI's native SCF backend ($scf backend = native): the SCF iterations and
the Fock builds (DF-J, DF-K with occupied-orbital factors, XC quadrature,
DIIS, symmetry-blocked diagonalisation) run in the Fortran library libscf
(graci/dep/scf). PySCF supplies the basis, the grid, the one-electron
integrals, the parsed functional and, without a point group, the DF tensor
(built by the DF object of Scf.pyscf_obj(), so that every post-SCF consumer
sees the same operator).

With a point group (use_sym, D2h and subgroups, molecule in the standard
orientation) the library gets the symmetry tables of the molecule
(libsym). The gradient integrals then run over the symmetry-unique atom
pairs and triples (petite list; $scf grad_symmetry = false switches this
off), and the XC quadrature runs on the symmetry-unique grid points:
the library gets one point of every orbit of the group with the weight
m_u w_u and projects the XC matrices onto the group (libsym); the grid
object keeps the full grid. $scf grid_symmetry = false switches this off.

J and K are made in the basis of the symmetry-adapted functions: the
library builds the DF tensor itself, block by block, from the integrals
over the auxiliary functions on symmetry-unique atoms (scf_df_build). It is
PySCF's tensor up to a rotation of the auxiliary index, so J and K are the
same operators. $scf jk_symmetry = false switches this off, and an
auxiliary basis that is linearly dependent needs PySCF's tensor as well.
The library keeps its tensor after the SCF for the MO transformation
(blocked_mo_tensor, core/ao2mo.py), which can also have it rebuilt
(checkpoint restarts); PySCF's tensor is then made only if a later step
asks for it (Scf.df_tensor).
"""

import os
import sys
import time
import numpy as np
from pyscf import df, gto
from pyscf import scf as pyscf_scf
from pyscf.dft import libxc
import graci.core.libs as libs
import graci.interfaces.scf.scf_grad as scf_grad
import graci.interfaces.scf.scf_hess as scf_hess
import graci.interfaces.sym.sym as sym

# orbital-gradient threshold when a nuclear gradient or Hessian is
# requested and conv_tol_grad is not set (their errors are linear in the
# orbital gradient)
CONV_TOL_GRAD_GRADIENT = 1e-6

# cycles with exact spin Fock matrices before the open-row shortcut
EXACT_UNTIL = 3

# the symmetry-blocked DF tensor that the library holds after an SCF:
# 'key' (tensor_key), 'sym' (Symmetry object) and 'aux' (SOBasis of the
# auxiliary functions); empty: none
_kept = {}


def check_input(scf_obj, mf):
    """hard errors for the settings the native backend does not support"""
    unsupported = []
    if scf_obj.cosmo:
        unsupported.append('cosmo')
    if scf_obj.x2c:
        unsupported.append('x2c')
    if not scf_obj.mol.use_df:
        unsupported.append('conventional (non-density-fitted) integrals')
    if np.any(np.atleast_1d(scf_obj.chk_stable)):
        unsupported.append('chk_stable')
    if scf_obj.diag_method.lower() != 'cdiis':
        unsupported.append('diag_method = ' + str(scf_obj.diag_method))
    if scf_obj.lvl_shift is not None:
        unsupported.append('lvl_shift')
    if scf_obj.damp_fac is not None:
        unsupported.append('damp_fac')
    if scf_obj.gradient and mf.mol.has_ecp():
        unsupported.append('gradients with effective core potentials')
    if scf_obj.hessian and mf.mol.has_ecp():
        unsupported.append('Hessians with effective core potentials')
    if scf_obj.xc != 'hf':
        ni = mf._numint
        xctype = ni._xc_type(scf_obj.xc)
        if xctype not in ('LDA', 'GGA'):
            unsupported.append('functional type ' + str(xctype))
        if ni.libxc.is_nlc(scf_obj.xc):
            unsupported.append('non-local correlation')
        omega = ni.rsh_and_hybrid_coeff(scf_obj.xc, spin=mf.mol.spin)[0]
        if abs(omega) > 1e-12:
            unsupported.append('range-separated functionals')
    if len(unsupported) > 0:
        # (PySCF's SCF has no gradient and no Hessian in GRaCI)
        hint = '' if scf_obj.gradient or scf_obj.hessian else \
               '\n Set backend = pyscf in the $scf section to use PySCF\'s SCF.'
        sys.exit('\n $scf backend = native (the default) does not support: ' +
                 ', '.join(unsupported) + hint + '\n')


def libxc_components(xc):
    """libxc components of the functional xc as PySCF parses it: ids,
    families (1 LDA / 2 GGA) and coefficients"""
    _, fn = libxc.parse_xc(xc)
    ids = [int(f) for f, _ in fn]
    coefs = [float(c) for _, c in fn]
    fam = [1 if libxc.xc_type(f) == 'LDA' else 2 for f in ids]
    return ids, fam, coefs


def functional(scf_obj, mf):
    """libxc components (ids, families 1 LDA / 2 GGA, coefficients) and the
    exact-exchange fraction of the functional, as PySCF parses it"""
    if scf_obj.xc == 'hf':
        return [], [], [], 1.0
    ids, fam, coefs = libxc_components(scf_obj.xc)
    cx = float(mf._numint.rsh_and_hybrid_coeff(scf_obj.xc, spin=mf.mol.spin)[2])
    return ids, fam, coefs, cx


def set_basis(pymol):
    """give the library the AO basis of pymol (libcint arrays and the
    Cartesian -> spherical tables); released by scf_free"""
    atm = np.ascontiguousarray(pymol._atm, dtype=np.int32)
    bas = np.ascontiguousarray(pymol._bas, dtype=np.int32)
    env = np.ascontiguousarray(pymol._env, dtype=float)
    aoloc = np.ascontiguousarray(pymol.ao_loc_nr(), dtype=np.int32)
    lmax = int(bas[:, 1].max())
    tabs, off, pos = [], np.zeros(lmax + 1, dtype=np.int32), 0
    for l in range(lmax + 1):
        T = np.asarray(gto.cart2sph(l), dtype=float)
        off[l] = pos
        tabs.append(T.ravel(order='F'))
        pos += T.size
    c2s = np.concatenate(tabs)
    ierr = libs.lib_func('scf_set_basis',
                         [pymol.natm, pymol.nbas, env.size, atm.ravel(), bas.ravel(), env,
                          pymol.nao_nr(), aoloc, bool(pymol.cart), lmax, c2s.size, c2s, off, '', 0])
    if ierr != 0:
        sys.exit('\n scf_set_basis: error ' + str(ierr) + '\n')


def df_tensor(mf):
    """the packed DF tensor (naux, nao(nao+1)/2) of the DF object of mf,
    built in memory (mandatory for the native backend)"""
    wdf = mf.with_df
    cderi = getattr(wdf, '_cderi', None)
    if isinstance(cderi, np.ndarray):
        return cderi
    total_mb = os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES') / 1e6
    wdf.max_memory = max(wdf.max_memory, 0.9 * total_mb)
    wdf.build()
    cderi = getattr(wdf, '_cderi', None)
    if not isinstance(cderi, np.ndarray):
        sys.exit('\n $scf backend = native (the default): the DF tensor does '
                 'not fit in memory\n backend = pyscf in the $scf section '
                 'keeps it on disk\n')
    return cderi


def symmetry_orbitals(pymol, sym_obj, tables):
    """symmetry-adapted orbitals in irrep blocks for scf_set_operator:
    (so, nso, irrid), libsym's, else (a group it does not have) PySCF's"""
    nao = pymol.nao_nr()
    if sym_obj is not None:
        so_basis = sym_obj.so_basis(tables)
        so = so_basis.matrix()
        irrid = np.nonzero(so_basis.nso[:sym_obj.nop])[0].astype(np.int32)
        nso = np.array(so_basis.nso[irrid], dtype=np.int32)
    elif pymol.symmetry:
        so = np.asfortranarray(np.hstack(pymol.symm_orb), dtype=float)
        nso = np.array([b.shape[1] for b in pymol.symm_orb], dtype=np.int32)
        irrid = np.array(pymol.irrep_id, dtype=np.int32)
    else:
        so = np.asfortranarray(np.eye(nao))
        nso = np.array([nao], dtype=np.int32)
        irrid = np.array([0], dtype=np.int32)
    return so, nso, irrid


def set_operator(h, S, enuc, B, xc, nspin, orbitals):
    """scf_set_operator with the full DF tensor B, or None: no tensor yet;
    xc: libxc_components and the exact-exchange fraction (functional);
    orbitals: symmetry_orbitals"""
    ids, fam, coefs, cx = xc
    nfunc = len(ids)
    ids_a = np.array(ids if nfunc > 0 else [0], dtype=np.int32)
    fam_a = np.array(fam if nfunc > 0 else [0], dtype=np.int32)
    coef_a = np.array(coefs if nfunc > 0 else [0.0], dtype=float)
    so, nso, irrid = orbitals
    ierr = libs.lib_func('scf_set_operator',
                         [h.shape[0], 0 if B is None else B.shape[0], h, S, enuc,
                          np.zeros((1, 1), order='F') if B is None else B.T, cx, nfunc, ids_a,
                          fam_a, coef_a, nspin, nso.size, nso, irrid, so, 0])
    if ierr != 0:
        sys.exit('\n scf_set_operator: error ' + str(ierr) + '\n')


def set_symmetry(pymol, sym_obj, tables, skeleton):
    """libsym's tables for the library session; skeleton: the grid of the
    session holds the symmetry-unique points"""
    ierr = libs.lib_func('scf_set_symmetry',
                         [sym_obj.code, pymol.nao_nr(), sym_obj.nop, tables[0], tables[1], pymol.natm,
                          sym_obj.img, 1 if skeleton else 0, 0])
    if ierr != 0:
        sys.exit('\n scf_set_symmetry: error ' + str(ierr) + '\n')


def df_blocked(pymol, auxmol, sym_obj):
    """
    the DF tensor in the basis of the symmetry-adapted functions, built in
    the library session from the integrals over the aux functions on
    symmetry-unique atoms (scf_df_build; after scf_set_operator and
    scf_set_symmetry). Returns (statistics, '') or (None, reason) if the
    full tensor has to be used
    """
    naux = int(auxmol.nao_nr())
    try:
        tables = sym_obj.basis_tables(auxmol)
        pimg, psgn = tables
    except sym.SymmetryError as err:
        return None, 'auxiliary basis: ' + str(err)
    ierr = libs.lib_func('scf_set_aux_symmetry', [naux, sym_obj.nop, pimg, psgn, 0])
    if ierr != 0:
        sys.exit('\n scf_set_aux_symmetry: error ' + str(ierr) + '\n')
    atm, bas, env = scf_grad.conc_arrays(pymol, auxmol)
    V = np.asfortranarray(auxmol.intor('int2c2e', hermi=1), dtype=float)
    stats, ierr = libs.lib_func('scf_df_build',
                                [pymol.natm, atm.shape[0], bas.shape[0], env.size, atm.ravel(), bas.ravel(),
                                 env, pymol.nbas, naux, V, np.zeros(8), 0])
    if ierr == 21:
        return None, 'linearly dependent auxiliary basis'
    if ierr != 0:
        sys.exit('\n scf_df_build: error ' + str(ierr) + '\n')
    keys = ['time_metric', 'time_int', 'time_solve', 'time_total', 'bytes', 'values', 'values_all', 'tasks']
    stats = dict(zip(keys, [float(x) for x in stats]))
    stats['aux_tables'] = tables
    return stats, ''


def tensor_key(scf_obj):
    """identity of the DF tensor of an Scf object: label, geometry, bases
    and point group"""
    pymol = scf_obj.mol.pymol()
    return (str(scf_obj.label), scf_obj.geom_hash(), pymol.nao_nr(), str(scf_obj.mol.basis),
            str(scf_obj.mol.ri_basis), str(getattr(pymol, 'groupname', 'C1')))


def release_blocked():
    """drop the tensor that the library has kept"""
    if _kept:
        _kept.clear()
        libs.lib_func('scf_free', [])


def blocked_mo_tensor(scf_obj, orbs):
    """
    The symmetry-blocked DF tensor in the basis of the orbitals
    orbs[nao, nmo] (scf_df_mo), from the tensor that the last SCF left in
    the library or, if it is not there, from a new one. Returns (dict, '')
    or (None, reason) if the full tensor has to be used (reason '': no
    native SCF, no point group or jk_symmetry off):
      sym            Symmetry object
      irr            irreps of the orbitals (0, 1, ...)
      nmo, npair, naux, offs
                     per irrep: orbitals, pairs, aux functions; offsets
                     (8, 8, 8) of the blocks (g, h), g >= h, last index
                     the irrep of the aux functions
      data           the arrays (npair, naux) of the irreps, one after the
                     other, Fortran order
      L              Cholesky factors of the blocks of the metric
      aux            SOBasis of the auxiliary functions
      rebuilt, time_ao, time_mo
    The library drops its tensor.
    """
    if str(getattr(scf_obj, 'backend', 'pyscf')).lower() != 'native' or \
            not getattr(scf_obj, 'jk_symmetry', True) or not scf_obj.mol.use_df:
        return None, ''
    libs.lib_load('scf')
    pymol = scf_obj.mol.pymol()
    t0 = time.time()
    rebuilt = _kept.get('key') != tensor_key(scf_obj)
    if rebuilt:
        release_blocked()
        sym_obj, tables, note = symmetry_tables(pymol)
        if sym_obj is None:
            return None, note
        auxmol = df.addons.make_auxmol(pymol, scf_obj.mol.ri_basis)
        S = np.asfortranarray(pymol.intor_symmetric('int1e_ovlp'), dtype=float)
        set_basis(pymol)
        set_operator(S, S, 0., None, ([], [], [], 1.), 1, symmetry_orbitals(pymol, sym_obj, tables))
        set_symmetry(pymol, sym_obj, tables, False)
        stats, note = df_blocked(pymol, auxmol, sym_obj)
        if stats is None:
            libs.lib_func('scf_free', [])
            return None, note
        _kept.update(key=tensor_key(scf_obj), sym=sym_obj, aux=sym_obj.so_basis(stats['aux_tables']))
    t1 = time.time()
    sym_obj, aux = _kept['sym'], _kept['aux']
    C = np.asfortranarray(orbs, dtype=float)
    nao, nmo = C.shape
    irr = np.zeros(nmo, dtype=np.int32)
    nm, npair, naux = [np.zeros(8, dtype=np.int32) for i in range(3)]
    offs = np.zeros((8, 8, 8), dtype=np.int32, order='F')
    ierr = libs.lib_func('scf_df_mo', [nao, nmo, C, 0, irr, nm, npair, naux, offs, np.zeros(1), 0])[-1]
    if ierr == 24:
        release_blocked()
        return None, 'orbitals that mix irreps'
    if ierr != 0:
        sys.exit('\n scf_df_mo: error ' + str(ierr) + '\n')
    data = np.empty(int(np.sum(npair.astype(np.int64)*naux)))
    ierr = libs.lib_func('scf_df_mo', [nao, nmo, C, 1, irr, nm, npair, naux, offs, data, 0])[-1]
    if ierr != 0:
        sys.exit('\n scf_df_mo: error ' + str(ierr) + '\n')
    L = []
    for g in range(sym_obj.nop):
        L.append(np.zeros((naux[g], naux[g]), order='F'))
        if naux[g] > 0:
            libs.lib_func('scf_df_get', [g, 2, 0, 0, L[g], 0])
    release_blocked()
    return {'sym': sym_obj, 'irr': irr, 'nmo': nm, 'npair': npair, 'naux': naux, 'offs': offs, 'data': data,
            'L': L, 'aux': aux, 'rebuilt': rebuilt, 'time_ao': t1 - t0, 'time_mo': time.time() - t1}, ''


def guess_factors(scf_obj, mf, pymol, guess, nalpha, nbeta):
    """start factor X0 (nao, k0a) and k0b: alpha density X0 X0^T, beta
    density from the first k0b columns (RKS: D = 2 X0 X0^T)"""
    S = pymol.intor_symmetric('int1e_ovlp')
    open_shell = nalpha > nbeta

    # a previous Scf object (another geometry, or a re-optimisation):
    # its MOs projected onto the present basis, as Scf.guess_dm
    if guess is not None:
        mol0 = guess.mol.mol_obj
        mo = pyscf_scf.addons.project_mo_nr2nr(mol0, guess.orbs, pymol)
        norm = np.einsum('pi,pi->i', mo, S @ mo)
        mo = mo / np.sqrt(norm)
        occ0 = np.asarray(guess.orb_occ)
        closed = mo[:, occ0 > 1.5]
        single = mo[:, (occ0 > 0.5) & (occ0 < 1.5)]
        if open_shell:
            return np.hstack([closed, single]), closed.shape[1]
        X = np.hstack([closed, single / np.sqrt(2.0)])
        return X, X.shape[1]

    # a restart file, else PySCF's guess density: alpha = beta = D/2,
    # natural orbitals weighted by sqrt(n/2)
    init_mos = scf_obj.make_chkfile_name(scf_obj.init_guess)
    if os.path.exists(init_mos):
        D = pyscf_scf.hf.init_guess_by_chkfile(pymol, init_mos)
    else:
        D = mf.get_init_guess(pymol, key=scf_obj.init_guess)
    D = np.asarray(D)
    if D.ndim == 3:
        D = D[0] + D[1]
    # natural orbitals: (S D S) c = n S c, i.e. S^1/2 D S^1/2 u = n u,
    # c = S^-1/2 u
    w, v = np.linalg.eigh(S)
    n, U = np.linalg.eigh((v * np.sqrt(w)) @ v.T @ D @ (v * np.sqrt(w)) @ v.T)
    C = (v / np.sqrt(w)) @ v.T @ U
    keep = n > 1e-10
    X = C[:, keep] * np.sqrt(0.5 * n[keep])
    return X, X.shape[1]


def symmetry_tables(pymol):
    """
    libsym's tables of the molecule for the library session: (Symmetry
    object, AO tables, ''), or (None, None, reason) if the molecule has
    no point group (reason '') or the tables cannot be made (not D2h or
    a subgroup, not in the standard orientation)
    """
    grp = str(getattr(pymol, 'groupname', 'C1'))
    if not getattr(pymol, 'symmetry', False) or grp.lower() == 'c1':
        return None, None, ''
    if grp not in sym.GROUPS:
        return None, None, 'point group ' + grp + ' is not D2h or a subgroup'
    try:
        sym_obj = sym.Symmetry(pymol)
        tables = sym_obj.basis_tables(pymol)
    except sym.SymmetryError as err:
        return None, None, str(err)
    return sym_obj, tables, ''


def unique_grid(scf_obj, sym_obj, grids):
    """
    the symmetry-unique points of the grid object for the skeleton
    quadrature: ((indices, orbit sizes), ''), or (None, reason) when the
    full grid has to be used (reason '' if there is no point group or
    grid_symmetry is off)
    """
    status = getattr(grids, 'sym_status', 'none')
    if not getattr(scf_obj, 'grid_symmetry', True) or status == 'none':
        return None, ''
    if status != 'ok' or getattr(grids, 'sym_index', None) is None:
        return None, str(status)
    if sym_obj is None:
        return None, 'no symmetry tables'
    return (grids.sym_index, grids.sym_mult), ''


def run(scf_obj, pymol, guess):
    """
    one native SCF for the Scf object scf_obj (molecule pymol, optional
    guess Scf object). Returns a dict with 'converged' and 'info' (cycles,
    gradient norm, timings) and, if converged, mo_coeff, mo_occ,
    mo_energy, e_tot, fock_ao, hyb, naux and the DF tensor cderi (None if
    only the symmetry-blocked tensor of the library was made); with
    scf_obj.gradient also grad (natm, 3) and grad_info, with
    scf_obj.hessian hess (3 natm, 3 natm), dip_grad (3 natm, 3) and hess_info
    """
    t_start = time.time()
    mf = scf_obj.pyscf_obj()
    check_input(scf_obj, mf)
    nao = pymol.nao_nr()
    nalpha, nbeta = pymol.nelec

    # point group (libsym's tables)
    sym_obj, tables, table_note = symmetry_tables(pymol)
    blocked = sym_obj is not None and getattr(scf_obj, 'jk_symmetry', True)
    df_note = table_note if getattr(scf_obj, 'jk_symmetry', True) else ''

    # one-electron operators and the DF tensor (cderi None: the library
    # makes the symmetry-blocked tensor below)
    h = np.asfortranarray(mf.get_hcore(), dtype=float)
    S = np.asfortranarray(pymol.intor_symmetric('int1e_ovlp'), dtype=float)
    enuc = float(pymol.energy_nuc())
    auxmol = df.addons.make_auxmol(pymol, mf.with_df.auxbasis)
    naux = int(auxmol.nao_nr())
    t0 = time.time()
    cderi = None if blocked else df_tensor(mf)
    t_df = time.time() - t0
    t_data = time.time() - t_start

    # near-linear dependencies (all nao orbitals are kept downstream)
    smin = np.linalg.eigvalsh(S)[0]

    # functional and grid
    ids, fam, coefs, cx = functional(scf_obj, mf)
    nfunc = len(ids)
    nspin = 2 if nalpha > nbeta else 1
    unique, sym_note, ng_all = None, '', 0
    if nfunc > 0:
        ncomp = 4 if 2 in fam else 1
        grids = mf.grids
        if grids.coords is None:
            grids.build()
        coords = np.ascontiguousarray(grids.coords, dtype=float)
        weights = np.ascontiguousarray(grids.weights, dtype=float)
        ng_all = int(weights.size)
        # symmetry-unique points: one point per orbit, weight m_u w_u
        unique, sym_note = unique_grid(scf_obj, sym_obj, grids)
        if unique is not None and scf_obj.hessian and not blocked:
            # the Hessian takes unique points only with blocks of irreps
            unique, sym_note = None, 'the Hessian needs jk_symmetry for the unique points'
        if unique is None and sym_note == 'no symmetry tables':
            sym_note = table_note
        if unique is not None:
            ng_all = int(unique[1].sum())
            coords = np.ascontiguousarray(coords[unique[0]])
            weights = np.ascontiguousarray(weights[unique[0]]*unique[1])

    # symmetry-adapted orbitals
    orbitals = symmetry_orbitals(pymol, sym_obj, tables)

    # start factor
    X0, k0b = guess_factors(scf_obj, mf, pymol, guess, nalpha, nbeta)
    X0 = np.asfortranarray(X0, dtype=float)

    # library session (freed at the end: the grid and the DF pointer are
    # specific to this geometry; the symmetry-blocked tensor is kept for
    # the MO transformation)
    release_blocked()
    set_basis(pymol)
    if nfunc > 0:
        ierr = libs.lib_func('scf_set_grid',
                             [weights.size, coords.T, weights, ncomp, float(scf_obj.mem_budget), '', 0])
        if ierr != 0:
            sys.exit('\n scf_set_grid: error ' + str(ierr) + '\n')
    xc = (ids, fam, coefs, cx)
    set_operator(h, S, enuc, cderi, xc, nspin, orbitals)
    # point group: tables for the petite list of the gradient integrals
    # and, with unique grid points, the skeleton quadrature
    if sym_obj is not None:
        set_symmetry(pymol, sym_obj, tables, unique is not None)
    # the DF tensor in the symmetry-adapted basis, else PySCF's
    df_stats = None
    if blocked:
        t0 = time.time()
        df_stats, df_note = df_blocked(pymol, auxmol, sym_obj)
        if df_stats is None:
            cderi = df_tensor(mf)
            set_operator(h, S, enuc, cderi, xc, nspin, orbitals)
        t_df = time.time() - t0
        t_data += t_df if df_stats is None else 0.0

    conv_tol_grad = scf_obj.conv_tol_grad
    if conv_tol_grad is None:
        conv_tol_grad = np.sqrt(scf_obj.conv_tol)
        if scf_obj.gradient or scf_obj.hessian:
            conv_tol_grad = min(conv_tol_grad, CONV_TOL_GRAD_GRADIENT)
    diis_space = scf_obj.diis_space if scf_obj.diis_space > 0 else 14
    diis_start = scf_obj.diis_start if scf_obj.diis_start is not None else 1
    opts = np.array([scf_obj.conv_tol, conv_tol_grad, scf_obj.max_iter, diis_space,
                     diis_start, 0.0, EXACT_UNTIL, 1.0 if scf_obj.verbose else 0.0])
    C = np.zeros((nao, nao), order='F')
    e = np.zeros(nao)
    occ = np.zeros(nao)
    irr = np.zeros(nao, dtype=np.int32)
    Fa = np.zeros((nao, nao), order='F')
    Fb = np.zeros((nao, nao), order='F')
    ener = np.zeros(8)
    info = np.zeros(8, dtype=np.int32)
    libs.lib_func('scf_reset_timings', [])
    t0 = time.time()
    (C, e, occ, irr, Fa, Fb, ener, info, ierr) = libs.lib_func(
        'scf_run', [nao, nalpha, nbeta, X0.shape[1], k0b, X0, opts, C, e, occ, irr, Fa, Fb,
                    ener, info, 0])
    t_run = time.time() - t0
    t = libs.lib_func('scf_timings', [np.zeros(16)])
    ts = libs.lib_func('scf_sym_stats', [np.zeros(8)])
    # nuclear gradient of the converged state, while the library still
    # holds it (occupied-orbital slab, grid, functional)
    grad, grad_info = None, None
    if ierr == 0 and info[0] == 1 and scf_obj.gradient:
        petite = sym_obj if getattr(scf_obj, 'grad_symmetry', True) else None
        grad, grad_info = scf_grad.gradient(scf_obj, mf, pymol, auxmol, cderi, Fa, Fb, unique=unique,
                                            petite=petite)
    # nuclear Hessian, likewise
    hess, dip_grad, hess_info = None, None, None
    if ierr == 0 and info[0] == 1 and scf_obj.hessian:
        petite = sym_obj if getattr(scf_obj, 'grad_symmetry', True) else None
        hess, dip_grad, hess_info = scf_hess.hessian(scf_obj, mf, pymol, auxmol, cderi, Fa, Fb, unique=unique,
                                                     petite=petite, group=sym_obj)
    if ierr == 0 and info[0] == 1 and df_stats is not None:
        libs.lib_func('scf_free_session', [])
        _kept.update(key=tensor_key(scf_obj), sym=sym_obj, aux=sym_obj.so_basis(df_stats['aux_tables']))
    else:
        libs.lib_func('scf_free', [])
    if ierr != 0:
        sys.exit('\n scf_run: error ' + str(ierr) + '\n')

    info_d = {'converged'      : bool(info[0] == 1),
              'cycles'         : int(info[1]),
              'shortcut_cycles': int(info[2]),
              'occ_rule_ok'    : bool(info[3] == 1),
              'gradient_norm'  : float(ener[6]),
              'delta_e'        : float(ener[7]),
              'time_run'       : float(t_run),
              # PySCF data, with the DF tensor if PySCF made it; the DF
              # tensor: seconds, whether it is the symmetry-blocked one of
              # the library or why not, bytes
              'time_data'      : float(t_data),
              'time_df'        : float(t_df),
              'df_blocked'     : bool(df_stats is not None),
              'df_note'        : str(df_note),
              'df_bytes'       : float(df_stats['bytes'] if df_stats is not None else cderi.nbytes),
              'time_j'         : float(t[0]),
              'time_k'         : float(t[1]),
              'time_xc'        : float(t[3]),
              'ao_cache'       : bool(t[13] > 0.5),
              'min_overlap_eig': float(smin),
              # XC quadrature: points used, points of the full grid,
              # unique points (skeleton quadrature) or the reason why not
              'grid_points'    : int(t[11]),
              'grid_points_all': int(ng_all),
              'grid_unique'    : bool(unique is not None),
              'grid_group'     : str(sym_obj.group) if sym_obj is not None else '',
              'grid_note'      : str(sym_note),
              'time_sym'       : float(ts[0]),
              'sym_projections': int(ts[1]),
              'sym_resid'      : float(ts[3]),
              'start_projected': int(info[4]),
              'start_dev'      : float(ts[4])}
    if not info_d['converged']:
        return {'converged': False, 'info': info_d}

    if scf_obj.xc == 'hf':
        hyb = (0., 0., 1.)
    else:
        hyb = tuple(float(x) for x in
                    mf._numint.rsh_and_hybrid_coeff(scf_obj.xc, spin=pymol.spin))

    return {'converged': True,
            'mo_coeff' : np.array(C),
            'mo_occ'   : np.array(occ),
            'mo_energy': np.array(e),
            'e_tot'    : float(ener[0]),
            'fock_ao'  : np.array([Fa, Fb]),
            'hyb'      : hyb,
            'naux'     : naux,
            'cderi'    : cderi,
            'grad'     : grad,
            'grad_info': grad_info,
            'hess'     : hess,
            'dip_grad' : dip_grad,
            'hess_info': hess_info,
            'info'     : info_d}
