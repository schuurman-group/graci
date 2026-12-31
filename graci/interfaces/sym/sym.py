"""
Point-group symmetry from libsym: D2h and its subgroups.

The library works in the standard orientation, in which the symmetry
elements lie along x, y and z through the origin and every operation is
a sign change of coordinates. An atom then maps onto an atom, and a
basis function onto the same function of the image atom times a sign,
so that projections onto an irrep are sums over signed permutations.

Finding the point group and its axes stays with PySCF; this module
starts from a PySCF molecule that carries them (groupname, _symm_orig,
_symm_axes).

  group_tables(name)   operations, characters, irrep names and products
  Symmetry(mol)        tables of one molecule: images and orbits of the
                       atoms, images and signs of basis functions,
                       projectors (atomic vectors, matrices, columns),
                       irreps of columns, symmetry-unique points, the
                       subgroup that respects given atom labels
  SOBasis              symmetry-adapted functions of a basis and the
                       blocks of matrices in it (Symmetry.so_basis)
  Subgroup             the operations of a Symmetry object under which
                       given irreps are totally symmetric: atom images,
                       petite-list weights of pairs and triples of atoms,
                       projectors (Symmetry.subgroup)

Indices: the tables that are handed on to the Fortran libraries
(Symmetry.img, the pair from Symmetry.basis_tables) number atoms and
functions from 1; everything else here is numbered from 0. Irreps are
PySCF's irrep ids.
"""
import sys
import numpy as np
from pyscf import gto, symm
import graci.core.libs as libs

# PySCF's order of the point groups (symm.param.POINTGROUP): code = index + 1
GROUPS = ('D2h', 'C2h', 'C2v', 'D2', 'Cs', 'Ci', 'C2', 'C1')

# largest distance (Bohr) between the image of an atom and the atom it falls on
ATOM_TOL = 10.*symm.geom.TOLERANCE
# coordinates of grid points below this magnitude count as zero
POINT_TOL = 1.e-9


class SymmetryError(RuntimeError):
    """the geometry, basis or point set does not have the point group"""


def _lib(name, args):
    """libsym call; returns the outputs and the error code"""
    libs.lib_load('sym')
    out = libs.lib_func(name, args)
    if isinstance(out, tuple):
        return out[:-1], int(out[-1])
    return (), int(out)


def group_code(name):
    """library code of a point group"""
    for i, grp in enumerate(GROUPS):
        if grp.lower() == str(name).lower():
            return i + 1
    raise SymmetryError('point group ' + str(name) + ' is not D2h or one of its subgroups')


def group_tables(name):
    """
    Tables of a point group:
      nop          order of the group
      ops          (nop, 3) signs of x, y, z under the operations
      chi          (nirrep, nop) characters
      prod         (nirrep, nirrep) irrep id of the product of two irreps
      op_names, irrep_names
    """
    code = group_code(name)
    ops, chi, prod, opn, irn = [np.zeros(shape, dtype=np.int32, order='F')
                                for shape in ((3, 8), (8, 8), (8, 8), (3, 8), (3, 8))]
    out, ierr = _lib('sym_group_info', [code, 0, ops, chi, prod, opn, irn, 0])
    if ierr != 0:
        raise SymmetryError('sym_group_info: error ' + str(ierr))
    nop = int(out[0])
    text = lambda codes: ''.join(chr(c) for c in codes).strip()
    return {'code': code, 'nop': nop,
            'ops': np.ascontiguousarray(ops[:, :nop].T),
            'chi': np.ascontiguousarray(chi[:nop, :nop].T),
            'prod': np.ascontiguousarray(prod[:nop, :nop]),
            'op_names': [text(opn[:, k]) for k in range(nop)],
            'irrep_names': [text(irn[:, k]) for k in range(nop)]}


def atom_kinds(mol):
    """label of every atom: atoms of one kind have the same element and
       basis (PySCF's atom types, the ones its symmetry detection uses)"""
    kind = np.zeros(mol.natm, dtype=np.int32)
    for i, idx in enumerate(gto.mole.atom_types(mol._atom, mol._basis).values()):
        kind[idx] = i + 1
    return kind


def function_parities(mol):
    """
    Atom (numbered from 1) and parities in x, y, z about that atom of
    every basis function of mol. The parities are measured: values of
    the functions at points near their atom and at the three mirror
    images of the points, so no ordering of the harmonics is assumed.
    """
    natm, nao = mol.natm, mol.nao
    fatom = np.zeros(nao, dtype=np.int32)
    for ia, (_, _, p0, p1) in enumerate(mol.aoslice_by_atom()):
        fatom[p0:p1] = ia + 1
    par = np.zeros((3, nao), dtype=np.int32, order='F')
    if nao == 0:
        return fatom, par

    R = mol.atom_coords()
    flips = np.array([[1., 1., 1.], [-1., 1., 1.], [1., -1., 1.], [1., 1., -1.]])
    dirs = np.array([[0.613, 0.757, 0.889], [0.911, 0.523, 0.677], [0.541, 0.863, 0.719]])
    radii = (1., 0.3, 0.1, 0.03, 0.01, 0.003, 0.001)
    name = 'GTOval_cart' if mol.cart else 'GTOval_sph'
    cols = np.arange(nao)

    best = np.zeros(nao)
    vals = np.zeros((nao, 4))
    for d in dirs:
        for r in radii:
            pts = (R[:, None, :] + r*d*flips[None, :, :]).reshape(-1, 3)
            ao = mol.eval_gto(name, pts).reshape(natm, 4, nao)
            own = ao[fatom - 1, :, cols]
            mag = np.abs(own[:, 0])
            upd = mag > best
            best[upd] = mag[upd]
            vals[upd] = own[upd]

    if np.any(best <= 0.) or \
       np.any(np.abs(np.abs(vals[:, 1:]) - np.abs(vals[:, :1])) > 1.e-8*np.abs(vals[:, :1])):
        raise SymmetryError('the parities of the basis functions could not be measured')
    par[:, :] = np.where(vals[:, 1:]*vals[:, :1] > 0., 1, -1).T
    return fatom, par


class Symmetry:
    """
    Symmetry tables of one molecule (PySCF Mole with groupname D2h or a
    subgroup and its symmetry frame _symm_orig, _symm_axes).

      group, code, nop, ops, chi, prod, irrep_names   (group_tables)
      img          (natm, nop) images of the atoms, numbered from 1
      uniq         first atom of every orbit of atoms
      orbit_mult   sizes of the orbits
      orbit        orbit of every atom
      dev          largest distance of the image of an atom from the atom
      oriented     the molecule is in the standard orientation (needed
                   for the basis tables and the unique points)
    """

    def __init__(self, mol, tol=ATOM_TOL):
        self._setup(mol.groupname, mol.atom_coords(), atom_kinds(mol),
                    getattr(mol, '_symm_orig', None), getattr(mol, '_symm_axes', None), tol)

    @classmethod
    def from_geometry(cls, group, coords, kinds, orig=None, axes=None, tol=ATOM_TOL):
        """tables from a point group, coordinates (Bohr), atom labels
           (atom_kinds) and the symmetry frame (default: the standard
           orientation), without a PySCF molecule"""
        self = cls.__new__(cls)
        self._setup(group, coords, kinds, orig, axes, tol)
        return self

    def _setup(self, group, coords, kinds, orig, axes, tol):
        self.group = str(group)
        tab = group_tables(self.group)
        self.code = tab['code']
        self.nop = tab['nop']
        self.ops = tab['ops']
        self.chi = tab['chi']
        self.prod = tab['prod']
        self.op_names = tab['op_names']
        self.irrep_names = tab['irrep_names']

        coords = np.asarray(coords, dtype=float)
        self.natm = coords.shape[0]
        self.orig = np.zeros(3) if orig is None else np.array(orig, dtype=float)
        self.axes = np.eye(3) if axes is None else np.array(axes, dtype=float)
        self.oriented = bool(np.abs(self.axes - np.eye(3)).max() < 1.e-12
                             and np.abs(self.orig).max() < 1.e-12)

        R = np.asfortranarray(((coords - self.orig) @ self.axes.T).T)
        kind = np.ascontiguousarray(kinds, dtype=np.int32)
        img = np.zeros((self.natm, self.nop), dtype=np.int32, order='F')
        uniq, mult, orbit = [np.zeros(self.natm, dtype=np.int32) for i in range(3)]
        out, ierr = _lib('sym_atom_images', [self.code, self.natm, R, kind, float(tol), img, 0,
                                             uniq, mult, orbit, 0., 0])
        if ierr != 0:
            raise SymmetryError('the geometry does not have the point group ' + str(self.group))
        nuniq = int(out[1])
        self.img = img
        self.uniq = uniq[:nuniq] - 1
        self.orbit_mult = mult[:nuniq].copy()
        self.orbit = orbit - 1
        self.dev = float(out[5])

    #
    def basis_tables(self, mol):
        """
        Images (numbered from 1) and signs of the basis functions of mol
        under the operations: two int32 arrays (nfn, nop) in Fortran
        order, the form that the libraries take. mol is the molecule or
        an auxiliary molecule on the same atoms.
        """
        if not self.oriented:
            raise SymmetryError('basis tables need the molecule in the standard orientation')
        if mol.natm != self.natm:
            raise SymmetryError('basis tables: different number of atoms')
        fatom, par = function_parities(mol)
        nfn = fatom.size
        fimg = np.zeros((nfn, self.nop), dtype=np.int32, order='F')
        fsgn = np.zeros((nfn, self.nop), dtype=np.int32, order='F')
        out, ierr = _lib('sym_function_tables', [self.code, self.natm, self.img, nfn, fatom, par,
                                                 fimg, fsgn, 0])
        if ierr != 0:
            raise SymmetryError('the basis does not have the point group ' + str(self.group)
                                + ' (libsym error ' + str(ierr) + ')')
        return fimg, fsgn

    #
    def project_vectors(self, v, irrep=0):
        """
        Projection of Cartesian vectors on the atoms, v[..., natm, 3] in
        the frame of the molecule (gradients, couplings, displacements),
        onto an irrep (default: the totally symmetric one).
        """
        v = np.asarray(v, dtype=float)
        w = v.reshape(-1, self.natm, 3) @ self.axes.T
        buf = np.asfortranarray(w.transpose(2, 1, 0))
        out, ierr = _lib('sym_project_vectors', [self.code, int(irrep), self.natm, self.img,
                                                 buf.shape[2], buf, 0])
        if ierr != 0:
            raise SymmetryError('sym_project_vectors: error ' + str(ierr))
        return (buf.transpose(2, 1, 0) @ self.axes).reshape(v.shape)

    #
    def project_tensor(self, H):
        """
        Totally symmetric part of a matrix over the Cartesian displacements
        of the atoms, H[3 natm, 3 natm] (Hessians): the sum over the irreps
        of its blocks between displacements of one irrep.
        """
        n = 3*self.natm
        out = np.zeros((n, n))
        for g in range(self.nop):
            A = self.project_vectors(np.asarray(H, dtype=float).reshape(n, self.natm, 3), irrep=g)
            out += self.project_vectors(A.reshape(n, n).T.reshape(n, self.natm, 3), irrep=g).reshape(n, n).T
        return out

    #
    def symmetrise_coords(self, X):
        """
        Coordinates X[natm, 3] (frame of the molecule, symmetric within
        the tolerance) made symmetric: projected onto the point group
        and, in the frame of the group, rebuilt from the first atom of
        every orbit by exact sign changes, so that the geometry has the
        group to the last bit there
        """
        R = np.asfortranarray(((np.asarray(X, dtype=float) - self.orig) @ self.axes.T).T)
        out, ierr = _lib('sym_symmetric_coords', [self.code, self.natm, self.img, R, 0])
        if ierr != 0:
            raise SymmetryError('sym_symmetric_coords: error ' + str(ierr))
        if self.oriented:
            return np.ascontiguousarray(R.T)
        return self.orig + R.T @ self.axes

    #
    def project_matrix(self, A, tables, irrep=0):
        """projection of a matrix in a basis (tables from basis_tables)
           onto an irrep"""
        fimg, fsgn = tables
        A = np.asfortranarray(A, dtype=float)
        B = np.zeros(A.shape, order='F')
        out, ierr = _lib('sym_project_matrix', [self.code, int(irrep), A.shape[0], fimg, fsgn,
                                                A, B, 0])
        if ierr != 0:
            raise SymmetryError('sym_project_matrix: error ' + str(ierr))
        return B

    #
    def project_columns(self, Y, tables, irrep=0):
        """projection of the columns of Y[nfn, ncol] (or of one vector)
           onto an irrep"""
        fimg, fsgn = tables
        Y = np.asarray(Y, dtype=float)
        buf = np.array(Y.reshape(Y.shape[0], -1), order='F')
        out, ierr = _lib('sym_project_columns', [self.code, int(irrep), buf.shape[0], fimg, fsgn,
                                                 buf.shape[1], buf, 0])
        if ierr != 0:
            raise SymmetryError('sym_project_columns: error ' + str(ierr))
        return buf.reshape(Y.shape)

    #
    def column_irreps(self, Y, tables):
        """irrep id of every column of Y[nfn, ncol] and the norm of the
           part of the column outside that irrep"""
        fimg, fsgn = tables
        Y = np.asarray(Y, dtype=float)
        buf = np.asfortranarray(Y.reshape(Y.shape[0], -1))
        irr = np.zeros(buf.shape[1], dtype=np.int32)
        resid = np.zeros(buf.shape[1])
        out, ierr = _lib('sym_column_irreps', [self.code, buf.shape[0], fimg, fsgn, buf.shape[1],
                                               buf, irr, resid, 0])
        if ierr != 0:
            raise SymmetryError('sym_column_irreps: error ' + str(ierr))
        return irr, resid

    #
    def so_basis(self, tables):
        """symmetry-adapted functions (SOBasis) of the basis with the
           tables from basis_tables"""
        return SOBasis(self, tables)

    #
    def subgroup(self, irreps=()):
        """
        The operations under which quantities of the given irreps are
        totally symmetric, as a Subgroup; without irreps, the group
        itself
        """
        return Subgroup(self, irreps)

    #
    def restrict(self, coords, labels):
        """
        Symmetry object of the largest subgroup whose operations map every
        atom onto an atom with the same label (isotopes), or this object
        if all of them do. coords[natm, 3]: the geometry of this object.
        The axes of the subgroup are those of the group, permuted such
        that its rotation axis (the normal of the mirror plane of Cs) is z.
        """
        _, kinds = np.unique(np.asarray(labels), return_inverse=True)
        kinds = kinds.ravel()
        keep = [k for k in range(self.nop) if np.array_equal(kinds[self.img[:, k] - 1], kinds)]
        if len(keep) == self.nop:
            return self
        # operations other than the identity: number of reversed axes, 1:
        # mirror plane, 2: rotation, 3: inversion
        ops = [self.ops[k] for k in keep if self.ops[k].min() < 0]
        nrev = [int((op < 0).sum()) for op in ops]
        rot = [op for op, n in zip(ops, nrev) if n == 2]
        if len(ops) == 0:
            group, z = 'C1', 2
        elif len(ops) == 1:
            group = {1: 'Cs', 2: 'C2', 3: 'Ci'}[nrev[0]]
            z = 2 if group == 'Ci' else int(np.argmax(ops[0]*(1 if group == 'C2' else -1)))
        elif len(rot) == 3:
            group, z = 'D2', 2
        else:
            group = 'C2h' if 3 in nrev else 'C2v'
            z = int(np.argmax(rot[0]))
        axes = self.axes[[(z + 1) % 3, (z + 2) % 3, z]]
        return Symmetry.from_geometry(group, coords, kinds + 1, self.orig, axes)

    #
    def unique_points(self, coords, tol=POINT_TOL):
        """
        Symmetry-unique points of coords[npts, 3] (a point set that is
        invariant under the group, in the standard orientation): indices
        of one point per orbit, in the order of the set, and the sizes
        of the orbits. Returns None if the sizes do not add up to npts,
        that is, if the set is not invariant.
        """
        if not self.oriented:
            raise SymmetryError('unique points need the molecule in the standard orientation')
        xyz = np.asfortranarray(np.asarray(coords, dtype=float).T)
        npts = xyz.shape[1]
        index = np.zeros(npts, dtype=np.int32)
        mult = np.zeros(npts, dtype=np.int32)
        out, ierr = _lib('sym_unique_points', [self.code, npts, xyz, float(tol), 0, index, mult, 0])
        if ierr == 2:
            return None
        if ierr != 0:
            raise SymmetryError('sym_unique_points: error ' + str(ierr))
        nuniq = int(out[0])
        return index[:nuniq].astype(np.int64) - 1, mult[:nuniq].copy()


class SOBasis:
    """
    Symmetry-adapted functions (SOs) of a basis: one per orbit of functions
    and irrep that the orbit contains, with coefficients +-1/sqrt(orbit
    length), numbered within an irrep in the order of the first functions
    of the orbits.
      nso       number of SOs of every irrep, array (8,)
      idx       (nfn, 8) SO of irrep g (numbered from 1) that contains a
                function, 0: none (the form that the libraries take)
      coef      (nfn, 8) coefficient of the function in it
      length    length of the orbit of every function
    """

    def __init__(self, sym, tables):
        self.sym = sym
        fimg, fsgn = tables
        self.n = n = fimg.shape[0]
        self.nso = np.zeros(8, dtype=np.int32)
        self.idx = np.zeros((n, 8), dtype=np.int32, order='F')
        self.coef = np.zeros((n, 8), order='F')
        self.length = np.zeros(n, dtype=np.int32)
        out, ierr = _lib('sym_so_tables', [sym.code, n, fimg, fsgn, self.nso, self.idx, self.coef,
                                           self.length, 0])
        if ierr != 0:
            raise SymmetryError('sym_so_tables: error ' + str(ierr))

    #
    def matrix(self):
        """the SOs as the columns of a matrix (nfn, nfn), irrep after irrep"""
        U = np.zeros((self.n, self.n), order='F')
        k = 0
        for g in range(self.sym.nop):
            m = np.nonzero(self.idx[:, g])[0]
            U[m, k + self.idx[m, g] - 1] = self.coef[m, g]
            k += int(self.nso[g])
        return U

    #
    def layout(self, irrep=0):
        """offsets (8, 8) of the blocks (g, h), g >= h, of a matrix of the
           given irrep in its block storage (-1: no such block) and the
           size of the storage"""
        off = np.zeros((8, 8), dtype=np.int32, order='F')
        out, ierr = _lib('sym_so_layout', [self.sym.code, int(irrep), self.nso, off, 0, 0])
        if ierr != 0:
            raise SymmetryError('sym_so_layout: error ' + str(ierr))
        return off, int(out[1])

    #
    def to_blocks(self, A, irrep=0):
        """the blocks (g, h), g >= h, of the matrix A in the SO basis, one
           after the other (layout)"""
        ntot = self.layout(irrep)[1]
        blocks = np.zeros(max(ntot, 1))
        out, ierr = _lib('sym_to_blocks', [self.sym.code, int(irrep), self.n, self.nso, self.idx, self.coef,
                                           np.asfortranarray(A, dtype=float), ntot, blocks, 0])
        if ierr != 0:
            raise SymmetryError('sym_to_blocks: error ' + str(ierr))
        return blocks[:ntot]

    #
    def from_blocks(self, blocks):
        """the totally symmetric matrix with the given blocks"""
        A = np.zeros((self.n, self.n), order='F')
        blocks = np.ascontiguousarray(blocks, dtype=float)
        out, ierr = _lib('sym_from_blocks', [self.sym.code, self.n, self.nso, self.idx, self.coef,
                                             blocks.size, blocks, A, 0])
        if ierr != 0:
            raise SymmetryError('sym_from_blocks: error ' + str(ierr))
        return A


class Subgroup:
    """
    The subgroup H of the point group of a Symmetry object under which
    quantities of the given irreps are totally symmetric: the operations
    with the character +1 in all of them (the whole group for the
    totally symmetric irrep alone). It serves petite lists over atoms:
    a sum over all pairs or triples of atoms of terms that are
    contracted with densities of these irreps is the projection
    (project_vectors) of the weighted sum over the representatives.

      sym        the Symmetry object
      ops        indices of the operations of H (the identity first)
      nsym       their number
      irreps     the irreps of the group that are totally symmetric
                 under H
      simg       (natm, nsym) images of the atoms under H, numbered
                 from 1: the table that the libraries take
      lead       per atom: triples with this lead atom can be
                 representatives (it is the smallest of its images)
    """

    def __init__(self, sym, irreps=()):
        self.sym = sym
        want = sorted(set(int(g) for g in irreps))
        if any(g < 0 or g >= sym.nop for g in want):
            raise SymmetryError('subgroup: unknown irrep')
        self.ops = np.array([k for k in range(sym.nop)
                             if all(sym.chi[g, k] == 1 for g in want)], dtype=np.int64)
        self.nsym = int(self.ops.size)
        self.irreps = [g for g in range(sym.nop) if np.all(sym.chi[g, self.ops] == 1)]
        self.simg = np.asfortranarray(sym.img[:, self.ops], dtype=np.int32)
        out, ierr = _lib('sym_check_images', [sym.natm, self.nsym, self.simg, 0])
        if ierr != 0:
            raise SymmetryError('sym_check_images: error ' + str(ierr))
        lead = np.zeros(sym.natm, dtype=np.int32)
        out, ierr = _lib('sym_lead_atoms', [sym.natm, self.nsym, self.simg, lead, 0])
        if ierr != 0:
            raise SymmetryError('sym_lead_atoms: error ' + str(ierr))
        self.lead = lead.astype(bool)

    #
    def triple_weights(self, c, a, b, ordered=False):
        """
        Petite-list weights of the triples of the lead atom c with the
        atoms a and b[i] (atoms numbered from 0): the size of the orbit
        of a triple that represents its orbit, else 0. The pair (a, b)
        is unordered unless ordered is set.
        """
        b = np.ascontiguousarray(np.atleast_1d(b), dtype=np.int32) + 1
        w = np.zeros(b.size, dtype=np.int32)
        out, ierr = _lib('sym_triple_weights', [self.sym.natm, self.nsym, self.simg,
                                                1 if ordered else 0, int(c) + 1, int(a) + 1,
                                                b.size, b, w, 0])
        if ierr != 0:
            raise SymmetryError('sym_triple_weights: error ' + str(ierr))
        return w

    #
    def pair_weights(self, a, b):
        """petite-list weights of the unordered pairs of the atom a with
           the atoms b[i] (atoms numbered from 0)"""
        b = np.ascontiguousarray(np.atleast_1d(b), dtype=np.int32) + 1
        w = np.zeros(b.size, dtype=np.int32)
        out, ierr = _lib('sym_pair_weights', [self.sym.natm, self.nsym, self.simg, int(a) + 1,
                                              b.size, b, w, 0])
        if ierr != 0:
            raise SymmetryError('sym_pair_weights: error ' + str(ierr))
        return w

    #
    def characters(self, irreps):
        """characters (n, nsym) under H of quantities of the given n
           irreps of the group (int32, F-ordered)"""
        irreps = np.atleast_1d(np.asarray(irreps, dtype=np.int64))
        return np.asfortranarray(self.sym.chi[irreps][:, self.ops], dtype=np.int32)

    #
    def project_fitted(self, A, tables, ch1=None, ch2=None):
        """
        Totally symmetric projection under H, in place, of the slices
        A[:, :, Q] (F-ordered) of a fitted quantity (or the elements of a
        vector A[Q]) at the functions Q that petite lists read, those on
        the atoms `lead`; the other slices keep their values. tables:
        images and signs of the functions Q (Symmetry.basis_tables);
        ch1, ch2: characters of the first two indices (`characters`,
        times a common sign per operation if A is to be projected onto
        another irrep than the totally symmetric one).

        A solution of linear equations with the metric (P|Q) is symmetric
        only to the rounding error times the condition number of the
        metric; the sum over the representatives needs it symmetric to
        rounding error.
        """
        pimg = np.asfortranarray(tables[0][:, self.ops], dtype=np.int32)
        psgn = np.asfortranarray(tables[1][:, self.ops], dtype=np.int32)
        one = np.ones((1, self.nsym), dtype=np.int32, order='F')
        ch1 = one if ch1 is None else np.asfortranarray(ch1, dtype=np.int32)
        ch2 = one if ch2 is None else np.asfortranarray(ch2, dtype=np.int32)
        shape = (1, 1, A.shape[0]) if A.ndim == 1 else A.shape
        if shape != (ch1.shape[0], ch2.shape[0], pimg.shape[0]):
            raise SymmetryError('project_fitted: dimensions')
        out, ierr = _lib('sym_project_fitted', [self.nsym, pimg.shape[0], pimg, psgn, shape[0], ch1,
                                                shape[1], ch2, A, 0])
        if ierr != 0:
            raise SymmetryError('sym_project_fitted: error ' + str(ierr))
        return A

    #
    def project_vectors(self, v):
        """projection of Cartesian vectors on the atoms, v[..., natm, 3],
           onto the vectors that are totally symmetric under H"""
        v = np.asarray(v, dtype=float)
        out = np.zeros(v.shape)
        for g in self.irreps:
            out += self.sym.project_vectors(v, irrep=g)
        return out

    #
    def project_matrix(self, A, tables):
        """projection of a matrix in a basis (tables from
           Symmetry.basis_tables) onto the matrices that are totally
           symmetric under H"""
        out = None
        for g in self.irreps:
            B = self.sym.project_matrix(A, tables, irrep=g)
            out = B if out is None else out + B
        return out
