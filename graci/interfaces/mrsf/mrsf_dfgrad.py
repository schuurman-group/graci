"""
AO-side contraction of the density-fitted two-electron gradient term for
one or more MRSF states with hole-width factor pairs (the naux x nao^2
three-index density is never formed).

Each entry carries B-space (Cholesky aux basis) families
  Ghh(nocca,nocca,naux), Fhp(nocca,nvirb,naux), Yf(nvirb,nocca,naux), Xt(nvirb,nocca), g(naux,naux)
and its symmetrised three-index density in the raw aux basis is
  Gamma^P = sum_f (L_f^P R_f^T + R_f L_f^P^T),
  f=1: L_1^P = 1/2 (C_H Ghh^P + C_P F^P^T), R_1 = C_H ;  f=2: L_2^P = C_P Yf^P, R_2 = C_P Xt
with Ghh^P etc. the L^-T rotated families ((P|Q) = L L^T, class Metric).  The contribution to the gradient is
  dE/dR_A^x = -4 sum_{mu in A,nu,P} (nabla_x mu nu|P) Gamma^P_{mu nu}
              -2 sum_{P in A,mu nu} (mu nu|nabla_x P) Gamma^P_{mu nu}
              + sum_{P in A,Q} (nabla_x P|Q) (gamma + gamma^T)_{PQ},  gamma = L^-T g L^-1.

df_grad_factorised hands the factors to the libscf kernel (scf_dfgrad_fam):
only (nabla mu nu|P) is computed (the auxiliary-centre derivative follows
from translational invariance, (mu nu|nabla P) = -(nabla mu nu|P) - (mu nabla nu|P)),
once for all vectors, shell by shell from libcint, and contracted as it is
made. An entry with only the hole-hole family (the reference) is passed in
the occupied form Gamma^P = C_H sym(Ghh^P) C_H^T; the entries of one output
vector are concatenated as factor families.

With a point group (class Petite) the integrals run over the symmetry-unique
atom triples: the vectors are totally symmetric under a subgroup of the point
group (the whole group for the gradients of states, the operations that leave
the product of the state irreps unchanged for couplings). The kernel then
reads the factors at the auxiliary functions on the atoms that lead their
orbit only, and the rotated families are projected there: they are symmetric
only to the rounding error times the condition number of (P|Q).
"""
import time
import numpy as np
import scipy.sparse
from scipy.linalg.blas import dtrsm, dtrmm
import graci.interfaces.mrsf.mrsf_grad as mrsf_grad
import graci.interfaces.scf.scf_grad as scf_grad


# largest deviation from the point group (relative) for which the
# symmetry-unique atom triples are used
SYM_TOL = 1.e-8


class Metric:
    """
    A factor L of the auxiliary Coulomb metric, (P|Q) = L L^T, that defines
    the auxiliary basis (index Q) of the three-index MO integrals:
      Metric(L)            lower triangular Cholesky factor: PySCF's tensor
      Metric.blocked(L, aux)
                           L = U diag(L_G): the symmetry-blocked tensor
                           (ao2mo.BlockedTensor): L_G the Cholesky factors
                           of the irreps, U the symmetry-adapted auxiliary
                           functions (sym.SOBasis); Q runs irrep by irrep
    """
    def __init__(self, L):
        self.n = L.shape[0]
        self.blocks = [(0, np.asfortranarray(L, dtype=float))]
        self.U = None

    @classmethod
    def blocked(cls, L, aux):
        self = cls.__new__(cls)
        self.n = aux.n
        self.blocks, k = [], 0
        for LG in L:
            if LG.shape[0] > 0:
                self.blocks.append((k, np.asfortranarray(LG, dtype=float)))
            k += LG.shape[0]
        self.U = scipy.sparse.csr_matrix(aux.matrix())
        self.tables = (aux.nso, np.concatenate([LG.ravel(order='F') for _, LG in self.blocks]), aux.idx, aux.coef)
        return self

    @staticmethod
    def of(L):
        return L if isinstance(L, Metric) else Metric(L)

    def rotate_right(self, A, overwrite=False):
        """A(..., naux) F-ordered -> A L^-1 over the last index"""
        shape = A.shape
        n = int(np.prod(shape[:-1]))
        B = np.asfortranarray(A, dtype=float).reshape(n, shape[-1], order='F')
        if self.U is None:
            X = dtrsm(1.0, self.blocks[0][1], B, side=1, lower=1, trans_a=0, overwrite_b=int(overwrite))
        else:
            X = mrsf_grad.metric_rotate(B, *self.tables)
        return X.reshape(shape, order='F')

    def gamma(self, g):
        """L^-T g L^-1 of a two-index density g in the basis Q"""
        Y = self.rotate_right(np.asfortranarray(g, dtype=float))
        return np.asfortranarray(self.rotate_right(np.asfortranarray(Y.T)).T)

    def apply(self, v):
        """L v for the columns of v"""
        w = np.zeros(v.shape)
        for k, LG in self.blocks:
            m = LG.shape[0]
            w[k:k+m] = dtrmm(1.0, LG, v[k:k+m], side=0, lower=1)
        return w if self.U is None else self.U @ w

    def apply_t(self, v):
        """L^T v for the columns of v"""
        v = v if self.U is None else self.U.T @ v
        w = np.zeros(v.shape)
        for k, LG in self.blocks:
            m = LG.shape[0]
            w[k:k+m] = dtrmm(1.0, LG, v[k:k+m], side=0, lower=1, trans_a=1)
        return w


class Petite:
    """
    Symmetry data for a pass over the symmetry-unique atom pairs and triples.
      sub        sym.Subgroup: the operations under which all the vectors of
                 the pass are totally symmetric
      ao, aux    images and signs of the AOs and of the auxiliary functions
                 (Symmetry.basis_tables)
      chH, chP   characters of the hole and particle orbitals under sub
      rot        mask over the orbital rotations (p, q): the product of the
                 two orbitals is totally symmetric under sub, so that the
                 right-hand sides and the solutions of the Z-vector equations
                 can have an element there
    irr: irreps of the MOs; H, P: hole and particle orbitals; Rp, Rq: the
    orbitals of the rotations
    """
    def __init__(self, sub, ao, aux, irr, H, P, Rp, Rq):
        self.sub, self.ao, self.aux = sub, ao, aux
        self.chH = sub.characters(irr[H])
        self.chP = sub.characters(irr[P])
        self.rot = np.all(sub.characters(irr[Rp])*sub.characters(irr[Rq]) == 1, axis=1)

    def rotation_deviation(self, R):
        """largest element of the columns of R(rotations, nvec) outside the
        mask rot, relative to the largest element of the column"""
        big = np.abs(R).max(axis=0)
        off = np.abs(R[~self.rot]).max(axis=0, initial=0.0)
        return float((off[big > 0.0]/big[big > 0.0]).max(initial=0.0))

    def column_characters(self, X):
        """characters (nocca, nsym) of the columns of X(nvirb, nocca), found
        from their elements (the extended method stores vectors of other
        symmetries in the SOMO-hole columns), and the largest element
        outside them relative to the largest element of X"""
        nsym = self.sub.nsym
        ch = np.ones((X.shape[1], nsym), dtype=np.int32, order='F')
        big = np.abs(X).max()
        if big == 0.0:
            return ch, 0.0
        dev = 0.0
        X2 = X*X
        for k in range(nsym):
            s = self.chP[:, k]
            ch[:, k] = np.where(s @ X2 >= 0.0, 1, -1)
            wrong = s[:, None] != ch[None, :, k]
            if wrong.any():
                dev = max(dev, np.abs(X[wrong]).max()/big)
        return ch, dev

    def metric_deviation(self, L, g):
        """asymmetry of a two-index density g in the basis Q of the metric L:
        L g L^T,
        the density in the basis of the integrals (P|..), is applied to a
        probe vector and to its images (relative; no equation with the
        metric is solved, so that its condition number does not enter)"""
        L = Metric.of(L)
        v = np.random.default_rng(1).standard_normal(L.n)
        ops = self.sub.ops
        img, sgn = self.aux[0][:, ops] - 1, self.aux[1][:, ops]
        Av = L.apply(g @ L.apply_t(sgn*v[img]))
        big = np.abs(Av).max()
        return float(np.abs(Av - sgn*Av[img, 0]).max()/big) if big > 0.0 else 0.0

    def deviation(self, L, entries, vec_of, nvec):
        """largest asymmetry of the vectors of df_grad_factorised"""
        dev = 0.0
        for v in range(nvec):
            ents = [st for e, st in enumerate(entries) if vec_of[e] == v]
            if ents:
                g = sum(st['g'] for st in ents)
                dev = max(dev, self.metric_deviation(L, g + g.T))
            for st in ents:
                if not st.get('hh_only', False):
                    dev = max(dev, self.column_characters(st['Xt'])[1])
        return dev

    def densities(self, D):
        """projections of the AO matrices D (n, nao, nao) onto the matrices
        that are totally symmetric under the operations, and the largest
        deviation relative to the largest element of each matrix"""
        out, dev = np.empty(D.shape), 0.0
        for i, d in enumerate(D):
            d = 0.5*(d + d.T)
            out[i] = self.sub.project_matrix(d, self.ao)
            big = np.abs(d).max()
            if big > 0.0:
                dev = max(dev, float(np.abs(out[i] - d).max()/big))
        return out, dev


def df_grad_factorised(mol, auxmol, L, C_H, C_P, entries, vec_of=None, nvec=None, stats=None,
                       petite=None):
    """
    L: the metric (Metric, or its triangular Cholesky factor).
    entries: list of dicts with the keys g and Ghh (unless pp_only), Fhp,
    Yf, Xt; `hh_only` marks an entry with the hole-hole family alone (Ghh,
    g), `pp_only` one without the first family. vec_of[e]: the output
    vector the entry e adds to (default: one vector per entry).
    Returns an array (nvec, natm, 3); stats (a dict) receives the
    statistics of the kernel and the time of the factor preparation.
    petite: a Petite object; the vectors have to be totally symmetric under
    its operations (Petite.deviation), and the 3-centre term is made over the
    symmetry-unique atom triples and projected.
    """
    t0 = time.time()
    nao, naux = mol.nao_nr(), int(auxmol.nao_nr())
    nocca, nvirb = C_H.shape[1], C_P.shape[1]
    nent = len(entries)
    if vec_of is None:
        vec_of = list(range(nent))
    if nvec is None:
        nvec = max(vec_of) + 1
    L = Metric.of(L)
    CH = np.asfortranarray(C_H, dtype=float)
    CP = np.asfortranarray(C_P, dtype=float)

    # aux functions that the kernel reads (first, last + 1): all of them, or
    # those on the atoms that lead their orbit
    if petite is None:
        ranges = [(0, naux)]
    else:
        ranges = [(p0, p1) for lead, (_, _, p0, p1) in zip(petite.sub.lead, auxmol.aoslice_by_atom())
                  if lead and p1 > p0]

    # form of every vector: occupied form if all its entries are hh_only
    ents_of = [[e for e in range(nent) if vec_of[e] == v] for v in range(nvec)]
    vform = np.array([1 if all(entries[e].get('hh_only', False) for e in ents_of[v]) else 3
                      for v in range(nvec)], dtype=np.int32)
    n1 = int(np.count_nonzero(vform == 1))

    # factor columns of the form-3 vectors: per entry the first family
    # (nocca columns, R = C_H) unless pp_only, and the second (R = C_P Xt)
    # unless it vanishes
    def fam1(st):
        return not st.get('pp_only', False) and (bool(np.any(st['Ghh'])) or bool(np.any(st['Fhp'])))

    def fam2(st):
        return not st.get('hh_only', False) and bool(np.any(st['Xt'])) and bool(np.any(st['Yf']))

    kptr = np.zeros(nvec + 1, dtype=np.int32)
    cols = []                                                   # (entry, family, first column)
    for v in range(nvec):
        k = int(kptr[v])
        if vform[v] == 3:
            for e in ents_of[v]:
                st = entries[e]
                if fam1(st):
                    cols.append((e, 1, k)); k += nocca
                if fam2(st):
                    cols.append((e, 2, k)); k += nocca
        kptr[v + 1] = k
    ktot = int(kptr[nvec])

    gam = np.zeros((nocca, nocca, naux, max(n1, 1)), order='F')
    gpq = np.zeros((naux, naux, nvec), order='F')
    Lfac = np.empty((nao, ktot, naux), order='F') if ktot > 0 else None
    Rfac = np.empty((nao, ktot), order='F') if ktot > 0 else None

    # two-index densities gamma + gamma^T, gamma = L^-T g L^-1
    for e, st in enumerate(entries):
        Y = L.gamma(st['g'])
        gpq[:, :, vec_of[e]] += Y + Y.T
    # occupied form of the hole-hole vectors
    i1 = 0
    for v in range(nvec):
        if vform[v] != 1:
            continue
        for e in ents_of[v]:
            G = L.rotate_right(entries[e]['Ghh'])
            if petite is not None:
                petite.sub.project_fitted(G, petite.aux, petite.chH, petite.chH)
            for p0, p1 in ranges:
                gam[:, :, p0:p1, i1] += 0.5*(G[:, :, p0:p1] + G[:, :, p0:p1].transpose(1, 0, 2))
        i1 += 1
    # factor families: L_1 = 1/2 (C_H Ghh^P + C_P F^P^T), L_2 = C_P Yf^P
    for (e, f, k) in cols:
        st = entries[e]
        if f == 1:
            G = L.rotate_right(st['Ghh'])
            F = L.rotate_right(st['Fhp'])
            if petite is not None:
                petite.sub.project_fitted(G, petite.aux, petite.chH, petite.chH)
                petite.sub.project_fitted(F, petite.aux, petite.chH, petite.chP)
            for p0, p1 in ranges:
                np_ = p1 - p0
                T = 0.5*(CH @ G[:, :, p0:p1].reshape(nocca, nocca*np_, order='F'))
                FPt = np.asfortranarray(F[:, :, p0:p1].transpose(1, 0, 2))                # (a, j, P)
                T += 0.5*(CP @ FPt.reshape(nvirb, nocca*np_, order='F'))
                Lfac[:, k:k+nocca, p0:p1] = T.reshape(nao, nocca, np_, order='F')
            del G, F, FPt, T
            Rfac[:, k:k+nocca] = CH
        else:
            Y = L.rotate_right(st['Yf'])
            if petite is not None:
                # column j of Yf^P transforms as column j of its partner Xt
                petite.sub.project_fitted(Y, petite.aux, petite.chP, petite.column_characters(st['Xt'])[0])
            for p0, p1 in ranges:
                T = CP @ Y[:, :, p0:p1].reshape(nvirb, nocca*(p1 - p0), order='F')
                Lfac[:, k:k+nocca, p0:p1] = T.reshape(nao, nocca, p1 - p0, order='F')
            del Y, T
            Rfac[:, k:k+nocca] = CP @ st['Xt']
    t_prep = time.time() - t0

    g3, g2, kst = scf_grad.df_gradient_vectors(mol, auxmol, vform, np.full(nvec, 4.0), X=CH, gam=gam,
                                               kptr=kptr, Lf=Lfac, Rf=Rfac, gpq=gpq,
                                               sub=None if petite is None else petite.sub)
    if stats is not None:
        stats.update(kst)
        stats['time_prepare'] = t_prep
        stats['columns'] = ktot
    return g3 + g2
