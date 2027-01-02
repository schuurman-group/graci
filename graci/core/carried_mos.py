"""
Start orbitals of an SCF from the converged orbitals of another geometry.

The occupied orbitals keep their coefficients in atomic functions that
move with the atoms and rotate with the surroundings of each atom
(carried orbitals), and are then orthonormalised in the new overlap
(Loewdin). Projecting the old orbitals onto the new basis instead leaves
the core orbitals behind at the old positions of the nuclei.

The rotation of an atom A is the least-squares fit of the vectors from A
to all other atoms B, weights 1/d_AB^4,

  sum_B w_AB |u_AB(new) - R_A u_AB(old)|^2 = min,

so it is exact for a rigid rotation of the molecule and has the symmetry
of the two geometries. The rotation of the whole molecule enters with a
small weight (reg): it decides where the surroundings of an atom leave
the rotation about an axis open (linear chains).

If the atoms or their basis functions differ, or the carried orbitals are
nearly linearly dependent, the old orbitals are projected onto the new
basis.
"""

import numpy as np
from pyscf import gto
from pyscf.scf import addons

# weight of the rotation of the whole molecule in the fit for one atom
reg = 0.01

# a molecule is taken as linear if the second singular value of its fit
# matrix is below this fraction of the first
lin_thresh = 1e-3

# smallest eigenvalue of the overlap of the carried occupied orbitals
# for which they are used
ovl_thresh = 1e-3

# sample points and the pseudo-inverse of the values of the functions of
# a shell there, per (l, Cartesian functions)
_samples = {}


def start_orbitals(guess, mol):
    """
    occupied orbitals of the Scf object guess as start orbitals for the
    PySCF molecule object mol: the arrays (nao, nocc) and (nocc) of the
    orbitals and their occupations
    """
    mol0 = guess.mol.mol_obj
    occ  = np.asarray(guess.orb_occ)
    keep = occ > 1e-8
    occ  = occ[keep]
    mos  = np.asarray(guess.orbs)[:, keep]
    smat = mol.intor_symmetric('int1e_ovlp')

    if same_functions(mol0, mol):
        rots = atom_rotations(mol0.atom_coords(), mol.atom_coords())
        cmos = rotate(mol, rots, mos)
        w, v = np.linalg.eigh(cmos.T @ smat @ cmos)
        if w[0] > ovl_thresh:
            return cmos @ (v / np.sqrt(w)) @ v.T, occ

    cmos = addons.project_mo_nr2nr(mol0, mos, mol)
    norm = np.einsum('pi,pi->i', cmos, smat @ cmos)

    return cmos / np.sqrt(norm), occ


def same_functions(mol0, mol):
    """whether the atoms and the atomic functions of the PySCF molecule
    objects mol0 and mol correspond one to one"""
    if mol0.natm != mol.natm or mol0.nbas != mol.nbas or mol0.cart != mol.cart:
        return False
    if any(mol0.atom_symbol(i) != mol.atom_symbol(i) for i in range(mol.natm)):
        return False
    return all(mol0.bas_atom(b) == mol.bas_atom(b)
               and mol0.bas_angular(b) == mol.bas_angular(b)
               and np.array_equal(mol0.bas_exp(b), mol.bas_exp(b))
               and np.array_equal(mol0.bas_ctr_coeff(b), mol.bas_ctr_coeff(b))
               for b in range(mol.nbas))


def atom_rotations(xyz0, xyz):
    """rotation matrices (natm, 3, 3) of the atoms from the geometry xyz0
    to xyz"""
    natm = len(xyz)
    whole = molecule_rotation(xyz0, xyz)
    rots = np.zeros((natm, 3, 3))
    for a in range(natm):
        u = np.delete(xyz0 - xyz0[a], a, axis=0)
        v = np.delete(xyz - xyz[a], a, axis=0)
        # unit vectors with the weight 1/d^4, d^2 = |u||v|
        w = (np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1))**-3
        m = (v * w[:, None]).T @ u
        rots[a] = nearest_rotation(m + reg * np.linalg.norm(m) * whole) \
                  if natm > 1 else whole
    return rots


def molecule_rotation(xyz0, xyz):
    """rotation matrix of the whole molecule from the geometry xyz0 to
    xyz: least-squares fit; for a linear molecule the smallest rotation
    of the old axis to the new one"""
    if len(xyz) == 1:
        return np.eye(3)
    m = (xyz - xyz.mean(axis=0)).T @ (xyz0 - xyz0.mean(axis=0))
    u, s, vt = np.linalg.svd(m)
    if s[1] > lin_thresh * s[0]:
        return nearest_rotation(m)
    old, new = vt[0], u[:, 0]
    cos = old @ new
    if cos < -1.0 + 1e-10:
        # opposite directions: by 180 degrees about a normal of the axis
        nrm = np.cross(old, np.eye(3)[np.argmin(np.abs(old))])
        nrm /= np.linalg.norm(nrm)
        return 2.0 * np.outer(nrm, nrm) - np.eye(3)
    x, y, z = np.cross(old, new)
    k = np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])
    return np.eye(3) + k + k @ k / (1.0 + cos)


def nearest_rotation(m):
    """rotation matrix R (det = 1) with the largest trace of R^T m"""
    u, s, vt = np.linalg.svd(m)
    return u @ np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))]) @ vt


def rotate(mol, rots, mos):
    """orbitals with the coefficients mos (nao, nmo) in the atomic
    functions of mol after the rotations rots of the atoms, as
    coefficients in the functions themselves"""
    loc  = mol.ao_loc_nr()
    out  = np.array(mos, dtype=float)
    dmat = {}
    for b in range(mol.nbas):
        l, a = mol.bas_angular(b), mol.bas_atom(b)
        if l == 0:
            continue
        if (l, a) not in dmat:
            dmat[l, a] = shell_matrix(l, rots[a], mol.cart)
        blk = out[loc[b]:loc[b+1]].reshape(mol.bas_nctr(b), -1, out.shape[1])
        out[loc[b]:loc[b+1]] = (dmat[l, a] @ blk).reshape(-1, out.shape[1])
    return out


def shell_matrix(l, rot, cart=False):
    """
    matrix D with (rotated function m) = sum_n (function n) D[n, m] for
    the functions of a shell in the order of PySCF

    From their values at fixed points r_k of the unit sphere: (rotated
    function m)(r) = (function m)(rot^T r), so D = A^+ A' with
    A[k, n] = (function n)(r_k), A'[k, m] = (function m)(rot^T r_k)
    """
    intor = 'GTOval_cart' if cart else 'GTOval_sph'
    if (l, cart) not in _samples:
        atom = gto.M(atom='He 0 0 0', basis={'He': [[l, [1.0, 1.0]]]},
                     cart=cart, verbose=0)
        pts  = np.random.default_rng(l).normal(size=(16*(l + 1)**2, 3))
        pts /= np.linalg.norm(pts, axis=1, keepdims=True)
        _samples[l, cart] = (atom, pts, np.linalg.pinv(atom.eval_gto(intor, pts)))
    atom, pts, pinv = _samples[l, cart]

    return pinv @ atom.eval_gto(intor, pts @ rot)
