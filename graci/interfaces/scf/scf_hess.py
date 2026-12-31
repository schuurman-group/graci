"""
Analytic nuclear Hessians of the native SCF backend ($scf hessian = true):
RHF/ROHF and RKS/ROKS (LDA, GGA, global hybrids) with density fitting. The
kernels are in libscf (graci/dep/scf/src/hess and src/response): integrals
with first and second derivatives from libcint, contracted as they are
made, the XC terms from the orbitals on the grid, and the first-order
orbitals of all displacements of an irrep from one shared subspace. An
electric field takes part in these equations as three more vectors, which
gives the derivatives of the dipole moment (IR intensities) and the static
polarizability with the accuracy of the Hessian. This module supplies what
the library takes from PySCF and libgrid (scf_grad.library_arrays) and adds
the second derivatives of the quadrature weights (libgrid).

The Hessian is that of the energy the SCF reports: the auxiliary basis and,
with grid_response = true, the grid points and weights move with the atoms.

With a point group (D2h and subgroups) all steps use it: integrals over the
symmetry-unique atom pairs and triples (grad_symmetry), grid points
(grid_symmetry), and blocks of irreps for functions, orbitals and
displacements (jk_symmetry, whose blocked DF tensor they are made from). Each
of the keywords switches off its part. Without jk_symmetry there are no
blocks, and the SCF and its Hessian use the full grid.
"""

import sys
import time
import numpy as np
import graci.core.libs as libs
import graci.interfaces.scf.scf_grad as scf_grad
import graci.interfaces.sym.sym as sym

# the parts of the Hessian (Scf.hess_info['parts_max'] in this order)
PARTS = ['nuclear repulsion', 'kinetic', 'nuclear attraction', 'overlap', 'DF 3-centre', 'DF 2-centre',
         'first-order DF tensor', 'overlap response, first order', 'overlap response, second order',
         'XC first-order weights', 'XC kernel', 'XC first-order orbitals', 'XC second-order orbitals',
         'XC second-order weights', 'orbital relaxation']

# default threshold of the linear equations (largest residual norm of a
# displacement; the error of the Hessian is quadratic in it)
HESS_TOL = 1e-4

ERRORS = dict(scf_grad.ERRORS)
ERRORS.update({15: 'the grid of the Hessian differs from the grid of the SCF',
               17: 'symmetry-unique grid points without orbitals in blocks of irreps; set grid_symmetry = false',
               18: 'the overlap matrix is not positive definite'})


def hessian(scf_obj, mf, pymol, auxmol, cderi, Fa, Fb, unique=None, petite=None, group=None, field=True):
    """
    Hessian (3 natm, 3 natm), Hartree/Bohr^2, coordinates x1 y1 z1 x2 ... in
    the frame of pymol, of the SCF state that libscf holds (call between
    scf_run and scf_free), derivatives of the dipole moment (3 natm, 3), e,
    and a dict of timings, diagnostics and the static polarizability (a.u.).
    Arguments as in scf_grad.gradient; group: the sym.Symmetry object of the
    molecule (needed with unique); field = False: only the Hessian (the
    dipole derivatives are then None; for tests).
    """
    t_start = time.time()
    natm = pymol.natm
    naux, L, atm, bas, env, zc, ng, own, wresp = scf_grad.library_arrays(
        scf_obj, mf, pymol, auxmol, cderi, unique, petite, 'hessian')

    # first derivatives of the weights of the points used
    t0 = time.time()
    w1 = np.zeros((1, 1), order='F')
    index, mult = (None, 1.0) if unique is None else unique
    if wresp:
        from graci.interfaces.grid.grid import weight_response2
        w1, _ = weight_response2(mf.grids, index=index, first=True)
        w1 *= mult
    t_weights = time.time() - t0

    tol = HESS_TOL if scf_obj.hess_tol is None else float(scf_obj.hess_tol)
    opts = np.array([0.0 if petite is None else 1.0, 0.0, 0.0, 0.0, 0.0, 1.0 if wresp else 0.0, tol, 0.0])
    # integrals (n,m,F) of r_F and (n,m,a,F) of <m|r_F d_a n>
    nao = pymol.nao_nr()
    dip = np.zeros((nao, nao, 12) if field else (1, 1, 1), order='F')
    if field:
        dip[:, :, :3] = pymol.intor('int1e_r', comp=3).T
        dip[:, :, 3:] = pymol.intor('int1e_irp', comp=9).T
    dmu, polar = np.zeros((3, 3*natm), order='F'), np.zeros((3, 3), order='F')
    ka = max(pymol.nelec)
    parts = np.zeros((3*natm, 3*natm, 16), order='F')
    qxc = np.zeros(max(ng, 1))
    x1 = np.zeros((nao, ka, 3*natm), order='F')
    th = np.zeros(48)
    t_setup = time.time() - t_start
    (parts, qxc, x1, dmu, polar, th, ierr) = libs.lib_func(
        'scf_hessian', [natm, atm.shape[0], bas.shape[0], env.size, atm.ravel(), bas.ravel(), env, pymol.nbas,
                        naux, L, zc, Fa, Fb, ng, own, w1, 3 if field else 0, dip, opts, parts, qxc, x1,
                        dmu, polar, th, 0])
    if ierr == 19:
        sys.exit('\n $scf hessian: about {:.1f} GB of memory needed, {:.1f} GB free\n'.format(th[45], th[46]))
    if ierr != 0:
        sys.exit('\n scf_hessian: error ' + str(ierr) + ' (' + ERRORS.get(ierr, 'unknown') + ')\n')
    pl = libs.lib_func('scf_petite_stats', [np.zeros(10)])

    # second derivatives of the weights
    t0 = time.time()
    if wresp:
        h = weight_response2(mf.grids, qxc[:ng]*mult, index=index)[1]
        if unique is not None:
            try:
                h = group.project_tensor(h)
            except sym.SymmetryError as err:
                sys.exit('\n $scf hessian: ' + str(err) + '\n')
        parts[:, :, 13] = h
    t_weights += time.time() - t0

    hess = parts[:, :, :15].sum(axis=2)
    asym = float(np.abs(hess - hess.T).max())
    hess = 0.5*(hess + hess.T)
    info = {'time_total'    : float(time.time() - t_start),
            'time_setup'    : float(t_setup),
            'time_weights'  : float(t_weights),
            # integrals with second derivatives; first-order quantities
            # (integrals with first derivatives, blocks, exchange tensor)
            'time_second'   : float(th[0] + th[1] + th[8] + th[9]),
            'time_first'    : float(th[10] + th[15] + th[16] + th[17] + th[18] + th[19] + th[20]),
            'time_xc'       : float(th[21]),
            # linear equations: products (two-electron, XC kernel), rest
            'time_products' : float(th[28]),
            'time_kernel'   : float(th[29]),
            'time_solver'   : float(th[30]),
            'energy_dev'    : float(th[27]),
            'converged'     : bool(th[32] > 0.5),
            'iterations'    : int(th[33]),
            'products'      : int(th[34]),
            # negative eigenvalues of the orbital Hessian in the subspace
            # (the reference is not a minimum) and its lowest eigenvalue
            'negative'      : int(th[35]),
            'lowest_eig'    : float(th[36]),
            'residual'      : float(th[37]),
            'hess_tol'      : tol,
            'memory'        : float(th[45]),
            'grid_response' : bool(wresp),
            'grid_unique'   : bool(unique is not None),
            'blocks'        : bool(cderi is None),
            'petite_asked'  : bool(petite is not None),
            'petite_ops'    : int(pl[0]),
            # largest sum over the atoms, asymmetry before symmetrisation
            'sum_rule'      : float(np.abs(hess.reshape(natm, 3, 3*natm).sum(axis=0)).max()),
            'asymmetry'     : asym,
            'parts_max'     : [float(np.abs(parts[:, :, i]).max()) for i in range(len(PARTS))]}
    if not field:
        return hess, None, info
    dip_grad = np.array(dmu).T
    info['polarizability'] = (0.5*(polar + polar.T)).tolist()
    # largest deviation of the sum over the atoms from charge x unit matrix
    info['dip_sum_rule'] = float(np.abs(dip_grad.reshape(natm, 3, 3).sum(axis=0) - pymol.charge*np.eye(3)).max())
    return hess, dip_grad, info
