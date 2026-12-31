"""
Harmonic normal modes from a nuclear Hessian.

The Hessian is mass-weighted, translations and rotations (about the
centre of mass) are projected out, and the rest is diagonalised irrep by
irrep, so that every mode has a pure label. Nothing here depends on the
electronic-structure method that made the Hessian.

Units: Hessian Hartree/Bohr^2, geometry Bohr, masses amu; frequencies
cm^-1, reduced masses amu, force constants mDyne/Angstrom, IR intensities
km/mol, dipole derivatives along a mode e/sqrt(m_e) (a.u.), zero-point
energy Hartree.
"""

import numpy as np
from pyscf.data import nist

# cm^-1 of a mode with the eigenvalue 1 Hartree/(Bohr^2 amu)
FREQ_CM = np.sqrt(nist.HARTREE2J/nist.ATOMIC_MASS)/nist.BOHR_SI/(2.e2*np.pi*nist.LIGHT_SPEED_SI)
# Hartree/Bohr^2 in mDyne/Angstrom
FORCE_MDYNE = 1.e-2*nist.HARTREE2J/nist.BOHR_SI**2
# electron masses per amu
AMU_ME = nist.ATOMIC_MASS/nist.E_MASS
# IR intensity (km/mol) of a mode with |dmu/dQ| = 1 e/sqrt(amu):
# N_A/(12 eps0 c^2) |dmu/dQ|^2, with 1/(4 pi eps0) = E_h a0/e^2
IR_KM = 1.e-3*nist.AVOGADRO*np.pi*nist.HARTREE2J*nist.BOHR_SI/(3.*nist.LIGHT_SPEED_SI**2*nist.ATOMIC_MASS)
# cm^-1 to Hartree
CM_AU = 2.e2*np.pi*nist.LIGHT_SPEED_SI*nist.HBAR/nist.HARTREE2J

# extent of a molecule about its axis, relative to the largest one, below
# which it counts as linear
LINEAR_TOL = 1.e-4


def rigid_body(crds, masses):
    """
    orthonormal basis (3 natm, nr) of the infinitesimal translations and
    rotations in mass-weighted coordinates; nr = 6, 5 for a linear
    molecule and 3 for an atom
    """
    crds, masses = np.asarray(crds, dtype=float), np.asarray(masses, dtype=float)
    natm, sqm = masses.size, np.sqrt(masses)
    trans = np.einsum('A,ij->Aji', sqm, np.eye(3)).reshape(3*natm, 3)/np.sqrt(masses.sum())
    if natm == 1:
        return trans
    x = crds - masses @ crds/masses.sum()
    rot = np.array([(sqm[:, None]*np.cross(e, x)).ravel() for e in np.eye(3)]).T
    U, s, _ = np.linalg.svd(rot, full_matrices=False)
    return np.hstack([trans, U[:, s > LINEAR_TOL*s[0]]])


def _orthonormal(A):
    """orthonormal basis of the range of A, whose singular values are 0 or
       1 (projectors applied to orthonormal vectors)"""
    if A.shape[1] == 0:
        return A
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    return U[:, s > 0.5]


def signed_frequencies(w):
    """cm^-1 from eigenvalues of the mass-weighted Hessian; imaginary
       frequencies as negative numbers"""
    return np.sign(w)*np.sqrt(np.abs(w))*FREQ_CM


def normal_modes(hess, crds, masses, dip_grad=None, symmetry=None):
    """
    Normal modes of the geometry crds (natm, 3) with the Hessian hess
    (3 natm, 3 natm) and the masses (natm,). dip_grad (3 natm, 3):
    derivatives of the dipole moment (None: no IR intensities); symmetry:
    sym.Symmetry object of the geometry (None: no point group); isotopes
    that break the symmetry reduce the group. Returns a dict, modes in the
    order of the frequencies:
      freq         frequencies, imaginary ones as negative numbers
      irrep        their irreps
      red_mass, force_const
      modes        (nmode, natm, 3) displacements of the atoms, normalised
                   to one, largest component positive
      dip_dq       (nmode, 3) derivatives of the dipole moment with respect
                   to the mass-weighted normal coordinates (or None)
      ir_int       IR intensities (or None)
      zpe          zero-point energy (real frequencies)
      n_imag       number of imaginary frequencies
      n_rigid      number of translations and rotations
      freq_raw     the n_rigid frequencies closest to zero without their
                   projection
      group        point group of the labels
    """
    crds, masses = np.asarray(crds, dtype=float).reshape(-1, 3), np.asarray(masses, dtype=float)
    natm, n = masses.size, 3*masses.size
    if symmetry is not None:
        symmetry = symmetry.restrict(crds, masses)
    sqm = np.repeat(np.sqrt(masses), 3)
    H = np.asarray(hess, dtype=float)
    H = 0.5*(H + H.T)/np.outer(sqm, sqm)

    # displacements of the irreps, orthonormal and without the rigid-body
    # ones (the atoms of an orbit have the same mass, so projectors and
    # mass-weighting commute)
    R = rigid_body(crds, masses)
    if symmetry is None:
        group, spaces = 'C1', [('a', np.eye(n))]
    else:
        group = symmetry.group
        spaces = [(str(name).lower(), symmetry.project_vectors(np.eye(n).reshape(n, natm, 3), irrep=g).reshape(n, n))
                  for g, name in enumerate(symmetry.irrep_names)]
    w, L, irrep, raw = [], [], [], []
    for name, P in spaces:
        S = _orthonormal(P)
        if S.shape[1] == 0:
            continue
        raw.append(np.linalg.eigvalsh(S.T @ H @ S))
        r = _orthonormal(P @ R)
        B = _orthonormal(S - r @ (r.T @ S))
        if B.shape[1] == 0:
            continue
        e, V = np.linalg.eigh(B.T @ H @ B)
        w.append(e)
        L.append(B @ V)
        irrep += [name]*e.size
    raw = np.concatenate(raw)
    w = np.concatenate(w) if w else np.zeros(0)
    L = np.hstack(L) if L else np.zeros((n, 0))
    if w.size != n - R.shape[1]:
        raise RuntimeError('normal modes: ' + str(w.size) + ' instead of ' + str(n - R.shape[1]) + ' modes')
    order = np.argsort(w, kind='stable')
    w, L, irrep = w[order], L[:, order], [irrep[i] for i in order]

    # Cartesian displacements x = M^-1/2 L; their sign: the first of the
    # largest components is positive
    X = L/sqm[:, None]
    for k in range(w.size):
        a = np.abs(X[:, k])
        if X[np.argmax(a > 0.999*a.max()), k] < 0.:
            X[:, k] *= -1.
    norm2 = np.sum(X**2, axis=0)
    red = 1./norm2 if w.size else np.zeros(0)
    freq = signed_frequencies(w)
    res = {'freq'       : freq,
           'irrep'      : irrep,
           'red_mass'   : red,
           'force_const': red*w*FORCE_MDYNE,
           'modes'      : (X/np.sqrt(norm2)).T.reshape(-1, natm, 3),
           'dip_dq'     : None,
           'ir_int'     : None,
           'zpe'        : float(0.5*CM_AU*freq[freq > 0.].sum()),
           'n_imag'     : int((freq < 0.).sum()),
           'n_rigid'    : int(R.shape[1]),
           'freq_raw'   : np.sort(signed_frequencies(raw[np.argsort(np.abs(raw))[:R.shape[1]]])),
           'group'      : str(group)}
    if dip_grad is not None:
        d = X.T @ np.asarray(dip_grad, dtype=float).reshape(n, 3)          # e/sqrt(amu)
        res['ir_int'] = IR_KM*np.sum(d**2, axis=1)
        res['dip_dq'] = d/np.sqrt(AMU_ME)
    return res
