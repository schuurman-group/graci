"""
Exchange-correlation kernel contractions of the MRSF gradient through the
libmrsf grid module: PySCF supplies the quadrature grid, the libxc
functional derivatives and the AO values on the grid once; the kernel
action on factor-pair densities (D = L R^T + R L^T with hole-width
factors) is evaluated inside the library, projected directly onto the
hole-particle and hole-hole MO blocks.

With a point group (class GridSymmetry) the grid consists of one point per
orbit, with the weights times the sizes of the orbits. The sum over it is
the full sum after a projection of the result, if the densities are totally
symmetric. For other densities the skeleton sum is made for each of their
images under the cosets of the subgroup that leaves them unchanged (class
Passes): one pass for a state, two for a pair of states of different
irreps, the order of the group for densities without symmetry. The linear
operators of the library (Z-vector products, CV kernel) do the same by
splitting the vectors into irreps (mrsf_xc_set_symmetry).
"""
import time
import numpy as np
import graci.core.libs as libs
import graci.interfaces.mrsf.mrsf_grad as mrsf_grad

# elements of a density below this fraction of the largest element do not
# count when its symmetry is determined
PART_TOL = 1.e-10
# largest part of an MO outside its irrep
MO_TOL = 1.e-8


class Passes:
    """
    The passes over the symmetry-unique points for one set of densities.
      ops      operations H of the point group that leave the densities
               unchanged
      irreps   the irreps that are totally symmetric under H
      reps     one operation of every coset of H, the identity first: the
               operations whose images of the densities make the passes
    """
    def __init__(self, chi, fixed):
        """chi: characters (irrep, operation); fixed: the irreps that occur
        in the densities"""
        self.chi = chi
        same = np.all(chi[fixed] > 0, axis=0) if fixed else np.ones(chi.shape[1], dtype=bool)
        self.ops = np.nonzero(same)[0]
        self.irreps = [g for g in range(chi.shape[0]) if np.all(chi[g, self.ops] > 0)]
        self.reps, seen = [], set()
        for R in range(chi.shape[1]):
            key = tuple(chi[self.irreps, R])
            if key not in seen:
                seen.add(key)
                self.reps.append(R)
        self.n = len(self.reps)

    def mask(self, irr_r, irr_c):
        """elements (row, column) of a matrix that is unchanged under H"""
        a, b = self.chi[irr_r][:, self.ops], self.chi[irr_c][:, self.ops]
        return a @ b.T > self.ops.size - 0.5

    def combine(self, mats, irr_r, irr_c):
        """the matrix in the MO basis from those of the passes"""
        out = np.zeros(mats[0].shape)
        for R, M in zip(self.reps, mats):
            out += (self.chi[irr_r, R][:, None]*self.chi[irr_c, R][None, :])*M
        return out*self.mask(irr_r, irr_c)/self.n


class GridSymmetry:
    """
    Point-group data of the grid work (D2h and subgroups, molecule in the
    standard orientation): S the Symmetry object, tables the images and
    signs of the AOs, irr the irreps of the MOs, H and P the hole and
    particle MOs, unique = (indices of the unique points, orbit sizes)
    """
    def __init__(self, S, tables, irr, H, P, unique):
        self.S, self.tables, self.unique = S, tables, unique
        self.group = S.group
        self.chi = np.asarray(S.chi, dtype=float)
        self.img, self.sgn = np.asarray(tables[0]) - 1, np.asarray(tables[1], dtype=float)
        self.irr = np.asarray(irr, dtype=np.int64)
        self.irrH, self.irrP = self.irr[H], self.irr[P]
        self.every = Passes(self.chi, list(range(S.nop)))

    def flip(self, A, R):
        """image of the columns of A(nao, ...) under the operation R"""
        if R == 0:
            return A
        B = np.empty_like(A)
        B[self.img[:, R]] = self.sgn[:, R].reshape((-1,) + (1,)*(A.ndim - 1))*A
        return B

    def passes(self, dens):
        """
        the passes for densities given by MO matrices: a matrix over all
        MOs or (matrix, irreps of the rows, irreps of the columns)
        """
        ents = [e if isinstance(e, tuple) else (e, self.irr, self.irr) for e in dens]
        big = max([np.abs(e[0]).max(initial=0.) for e in ents], default=0.)
        part = set()
        for A, r, c in ents:
            g = r[:, None] ^ c[None, :]
            part |= set(int(x) for x in np.unique(g[np.abs(A) > PART_TOL*big]))
        return Passes(self.chi, sorted(part))


def light_grid(grids, index, mult):
    """PySCF grid object with the points index of grids and the weights
    times mult, for PySCF's density and kernel routines"""
    from pyscf.dft import gen_grid
    g = gen_grid.Grids(grids.mol)
    g.coords, g.weights, g.non0tab = grids.coords[index], grids.weights[index]*mult, None
    return g


class XCGrid:

    def __init__(self, mf, C, occ_a, occ_b, C_H, C_P, dims, mem_budget_gb=1.0, block_bytes=1.0e6, lazy=False,
                 sym=None):
        """mf: PySCF (RO)KS object with built grids; C: MO coefficients;
        occ_a/occ_b: alpha/beta occupation vectors; C_H, C_P: hole and
        particle MO blocks; dims = (nocca, nvirb, naux). The AO values are
        cached in the library when they fit mem_budget_gb, otherwise they
        are re-evaluated block by block at every kernel call. The kernel of
        the reference density is installed at once unless lazy (then on the
        first call of ensure_ref_kernel). sym: GridSymmetry, the work is
        done on the symmetry-unique points (None: on all points)."""
        self.mf, self.mol, self.ni = mf, mf.mol, mf._numint
        self.time_kernel, self.ncalls_kernel, self.time_probe = 0.0, 0, 0.0
        self.time_init_kernel, self.time_init_cache = 0.0, 0.0
        self.C = np.asarray(C)
        self.occ_a, self.occ_b = np.asarray(occ_a, float), np.asarray(occ_b, float)
        self.ref_kernel = False
        self.dims = dims
        nocca, nvirb, naux = dims
        self.nao = C.shape[0]
        xctype = self.ni._xc_type(mf.xc)
        if xctype == 'LDA':
            self.ncomp, self.ao_deriv = 1, 0
        elif xctype == 'GGA':
            self.ncomp, self.ao_deriv = 4, 1
        else:
            raise NotImplementedError('MRSF gradients: XC type ' + xctype)
        self.sym = sym
        self.ngrid_all = mf.grids.weights.size
        grids = mf.grids if sym is None else light_grid(mf.grids, *sym.unique)
        self.grids = grids
        self.coords = grids.coords
        ngrid = grids.weights.size
        self.ngrid = ngrid
        nv = self.ncomp
        # grid blocks: ~block_bytes of AO values each
        nb = int(block_bytes/(8.0*self.nao*self.ncomp))
        nb = max(64, min(8192, (nb//64)*64))
        self.gbeg = np.arange(0, ngrid, nb)
        self.gend = np.minimum(self.gbeg + nb, ngrid)
        self.nblocks = len(self.gbeg)
        cache_bytes = 8.0*self.ncomp*ngrid*(self.nao + nocca)
        self.cache = bool(cache_bytes <= mem_budget_gb*1.0e9)
        libs.lib_func('mrsf_xc_init_grid', (self.nao, int(ngrid), self.ncomp, nv, self.nblocks,
                                            np.asarray(self.gbeg + 1, dtype=np.int32),
                                            np.asarray(self.gend, dtype=np.int32),
                                            np.asfortranarray(grids.weights),
                                            np.asfortranarray(C_H), np.asfortranarray(C_P), self.cache))
        if sym is not None:
            libs.lib_func('mrsf_xc_set_symmetry', (sym.irrH.astype(np.int32), sym.irrP.astype(np.int32)))
        if self.cache:
            t0 = time.time()
            for ib in range(self.nblocks):
                libs.lib_func('mrsf_xc_add_block', (ib + 1, self.eval_block(ib)))
            self.time_init_cache = time.time() - t0
        if not lazy:
            self.ensure_ref_kernel()

    def ensure_ref_kernel(self):
        """install the spin-resolved kernel of the reference density (needed
        by kernel() and probe_q()); computed once"""
        if self.ref_kernel:
            return
        t0 = time.time()
        nv, ngrid = self.ncomp, self.ngrid
        rho, vxc, fxc = self.ni.cache_xc_kernel(self.mol, self.grids, self.mf.xc, (self.C, self.C),
                                                (self.occ_a, self.occ_b), spin=1)
        # PySCF vxc[s,x,g], fxc[s,x,t,y,g] (C order) = Fortran (g,x,s), (g,y,t,x,s)
        vxc = np.ascontiguousarray(np.asarray(vxc).reshape(2, nv, ngrid))
        fxc = np.ascontiguousarray(np.asarray(fxc).reshape(2, nv, 2, nv, ngrid))
        libs.lib_func('mrsf_xc_set_ref_kernel', (int(ngrid), nv, vxc.T, fxc.T))
        self.ref_kernel = True
        self.time_init_kernel += time.time() - t0

    def reset_counters(self):
        self.time_kernel, self.ncalls_kernel, self.time_probe = 0.0, 0, 0.0

    @staticmethod
    def _ao_fortran(ao):
        """PySCF AO values (ncomp, nb, nao), natively stored as (ncomp, nao, nb),
        as the F-contiguous (nb, nao, ncomp) array the library expects (no copy)"""
        if ao.ndim == 2:
            ao = ao[None]
        return np.asarray(ao.transpose(0, 2, 1), order='C').T

    def eval_block(self, ib, deriv=None):
        """AO values on block ib, with derivatives up to deriv (default: those
        of the kernel), as an F-contiguous (nb, nao, ncomp) array"""
        if deriv is None:
            deriv = self.ao_deriv
        ao = self.ni.eval_ao(self.mol, self.coords[self.gbeg[ib]:self.gend[ib]], deriv=deriv)
        return self._ao_fortran(ao)

    def passes(self, dens):
        """GridSymmetry.passes, None without symmetry"""
        return None if self.sym is None else self.sym.passes(dens)

    def full_grid_only(self, name):
        if self.sym is not None:
            raise RuntimeError('XCGrid.' + name + ': not available on the symmetry-unique grid points')

    def kernel(self, Lfac, Rfac, rch, want_hp=True, want_hh=False, passes=None):
        """kernel potentials of the densities D^s_v = L R^T + R L^T,
        Lfac, Rfac: (nao, k, 2, nvec); rch (2, nvec): 1 where R is the
        hole block C_H (cached on the grid; then k = nocca).
        Returns VHP (nocca, nvirb, 2, nvec), VHH (nocca, nocca, 2, nvec)
        (zero when not requested). passes: per vector the Passes of its
        densities on the symmetry-unique points (without them, all
        operations of the group are used)."""
        if self.sym is not None:
            return self.kernel_passes(Lfac, Rfac, rch, want_hp, want_hh, passes)
        return self.kernel_sum(Lfac, Rfac, rch, want_hp, want_hh)

    def kernel_passes(self, Lfac, Rfac, rch, want_hp, want_hh, passes):
        """kernel on the symmetry-unique points: the images of all vectors
        are the vectors of one pass over the grid"""
        sym = self.sym
        nvec = Lfac.shape[3]
        rch = np.reshape(rch, (2, nvec))
        passes = [sym.every]*nvec if passes is None else passes
        todo = [(v, R) for v in range(nvec) for R in passes[v].reps]
        shape = Lfac.shape[:3] + (len(todo),)
        L, Rf = np.empty(shape, order='F'), np.empty(shape, order='F')
        for k, (v, R) in enumerate(todo):
            L[..., k], Rf[..., k] = sym.flip(Lfac[..., v], R), sym.flip(Rfac[..., v], R)
            for s in (0, 1):
                if rch[s, v] == 1:
                    # the library takes C_H for the second factor: its image
                    # is C_H times the characters of the hole MOs
                    L[:, :, s, k] *= sym.chi[sym.irrH, R]
        VHP, VHH = self.kernel_sum(L, Rf, rch[:, [v for v, _ in todo]], want_hp, want_hh)
        out = []
        for V, irr_c in ((VHP, sym.irrP), (VHH, sym.irrH)):
            W = np.zeros(V.shape[:3] + (nvec,), order='F')
            for v in range(nvec):
                ks = [k for k, (w, _) in enumerate(todo) if w == v]
                for s in (0, 1):
                    W[:, :, s, v] = passes[v].combine([V[:, :, s, k] for k in ks], sym.irrH, irr_c)
            out.append(W)
        return out[0], out[1]

    def kernel_sum(self, Lfac, Rfac, rch, want_hp, want_hh):
        """kernel: the sum over the points of the grid"""
        t0 = time.time()
        nocca, nvirb, naux = self.dims
        Lfac = np.asfortranarray(Lfac, dtype=np.float64)
        Rfac = np.asfortranarray(Rfac, dtype=np.float64)
        nao, k, two, nvec = Lfac.shape
        rch = np.asarray(np.reshape(rch, (2, nvec)), dtype=np.int32).flatten(order='F')
        libs.lib_func('mrsf_xc_begin', (nvec, k, Lfac, Rfac, rch))
        if self.cache:
            libs.lib_func('mrsf_xc_cached', ())
        else:
            for ib in range(self.nblocks):
                libs.lib_func('mrsf_xc_block', (ib + 1, self.eval_block(ib)))
        VHP = mrsf_grad.fzeros(nocca, nvirb, 2, nvec)
        VHH = mrsf_grad.fzeros(nocca, nocca, 2, nvec)
        libs.lib_func('mrsf_xc_end', (bool(want_hp), bool(want_hh), VHP, VHH))
        self.time_kernel += time.time() - t0
        self.ncalls_kernel += 1
        return VHP, VHH

    def probe_q(self, Bexp, nb, idx, S, nsuper=32, skeleton=False):
        """XC probe terms of the gradient for densities given as quadratic
        forms P = B S B^T in the basis [hole MOs (cached) | Bexp (nao, nexp)]:
        nb (2, nst) term lengths, idx (maxnb, 2, nst) 1-based basis indices
        (1..nocca the hole MOs, nocca+1.. the columns of Bexp), S (maxnb,
        maxnb, 2, nst); the terms are the alpha/beta relaxed densities of
        each state. The AO values with the derivatives needed are streamed
        from PySCF in superblocks of nsuper cache blocks and processed in
        parallel over the blocks. Returns t (nao, 3, nst+1) with entry 0 the
        reference (vxc, D) term and entry v+1 the (vxc, P_v) + (f_xc[P_v], D)
        term of state v; the gradient contributions are -2 sum_{mu in A}
        t_x(mu). On the symmetry-unique points this is the skeleton sum,
        which the caller has to ask for (skeleton) and to complete: use
        probe_atoms."""
        if not skeleton:
            self.full_grid_only('probe_q')
        t0 = time.time()
        nao = self.nao
        nb = np.asarray(nb, dtype=np.int32); idx = np.asarray(idx, dtype=np.int32)
        nst = nb.shape[1]; maxnb = idx.shape[0]
        Bexp = np.asfortranarray(np.asarray(Bexp, dtype=np.float64).reshape(nao, -1))
        nexp = Bexp.shape[1]
        if nexp == 0:
            Bexp = mrsf_grad.fzeros(nao, 1)
        S = np.asfortranarray(np.asarray(S, dtype=np.float64).reshape(maxnb, maxnb, 2, nst))
        libs.lib_func('mrsf_xc_probe_begin_q', (nst, nexp, Bexp, maxnb, nb.flatten(order='F'),
                                                idx.flatten(order='F'), S))
        ib = 0
        while ib < self.nblocks:
            ns = min(int(nsuper), self.nblocks - ib)
            g0, g1 = int(self.gbeg[ib]), int(self.gend[ib + ns - 1])
            ao = self.ni.eval_ao(self.mol, self.coords[g0:g1], deriv=self.ao_deriv + 1)
            aoF = self._ao_fortran(ao)
            libs.lib_func('mrsf_xc_probe_super', (ib + 1, ns, g1 - g0, int(aoF.shape[2]), aoF))
            ib += ns
        t = mrsf_grad.fzeros(nao, 3, nst + 1)
        libs.lib_func('mrsf_xc_probe_end', (t,))
        self.time_probe += time.time() - t0
        return t

    def probe_atoms(self, Bexp, nb, idx, S, passes=None):
        """The XC gradient terms of probe_q as vectors on the atoms: de
        (nst+1, natm, 3), entry 0 the reference term. passes: per state the
        Passes of its densities on the symmetry-unique points (without them,
        all operations are used)."""
        sym, nocca = self.sym, self.dims[0]
        first = self.mol.aoslice_by_atom()[:, 2]
        nst = np.shape(nb)[1]
        todo = [(v, 0) for v in range(nst)]
        if sym is not None:
            nb, idx, S = np.asarray(nb), np.asarray(idx), np.asarray(S)
            Bexp = np.asarray(Bexp).reshape(self.nao, -1)
            passes = [sym.every]*nst if passes is None else passes
            todo = [(v, R) for v in range(nst) for R in passes[v].reps]
            cols, ncol = [Bexp], Bexp.shape[1]
            nbx, idxx, Sx = [], [], []
            for v, R in todo:
                ix, Sv = np.array(idx[:, :, v]), np.array(S[:, :, :, v])
                if R != 0:
                    # images of the explicit columns of this state, characters
                    # for the hole MOs, which the library holds on the grid
                    hole, expl = (ix > 0) & (ix <= nocca), ix > nocca
                    fac = np.ones(ix.shape)
                    fac[hole] = sym.chi[sym.irrH[ix[hole] - 1], R]
                    used = np.unique(ix[expl])
                    cols.append(sym.flip(Bexp[:, used - nocca - 1], R))
                    ix[expl] = nocca + 1 + ncol + np.searchsorted(used, ix[expl])
                    ncol += used.size
                    Sv *= fac[:, None, :]*fac[None, :, :]
                nbx.append(nb[:, v]); idxx.append(ix); Sx.append(Sv)
            Bexp = np.hstack(cols)
            nb, idx, S = np.stack(nbx, axis=1), np.stack(idxx, axis=2), np.stack(Sx, axis=3)
        t = self.probe_q(Bexp, nb, idx, S, skeleton=True)
        out = -2.0*np.add.reduceat(t, first, axis=0).transpose(2, 0, 1)
        if sym is None:
            return out
        ref = sym.S.project_vectors(out[0])
        de = np.zeros((nst + 1,) + ref.shape)
        de[0] = ref
        for v in range(nst):
            ks = [i for i, (w, _) in enumerate(todo) if w == v]
            for g in passes[v].irreps:
                x = sum(sym.chi[g, todo[i][1]]*out[i + 1] for i in ks)
                de[v + 1] += sym.S.project_vectors(x, irrep=g)/passes[v].n
        return de

    def print_timings(self):
        """library-side timers of the grid kernel (diagnostics)"""
        libs.lib_func('mrsf_xc_timings', ())

    def free(self):
        libs.lib_func('mrsf_xc_free', ())


# ----------------------------------------------------------------------
# per-SCF grid session: one library grid initialisation (AO cache, hole
# MOs; kernel installed on first use), shared by the stability check and
# the gradients of one SCF object. The grid module is a process singleton,
# so one session is live at a time; a new geometry or new orbitals (stamp)
# replace it.
# ----------------------------------------------------------------------
_live = {'session': None}


def _stamp(ci):
    from graci.core.ao2mo import mo_stamp
    return mo_stamp(ci.scf.mol.crds, ci.mos)


def get_session(ci, mem_budget, block_bytes=1.0e6):
    """the grid session of the SCF object of the Mrsftddft object ci
    (created on first use with the given memory budget for the AO cache)"""
    key = (ci.scf.label, _stamp(ci))            # geometry + orbitals: the same SCF data, whatever the object
    sess = _live['session']
    if sess is not None and sess.key == key:
        return sess
    if sess is not None:
        sess.free()
    sess = GridSession(ci, key, mem_budget, block_bytes)
    _live['session'] = sess
    return sess


def free_session():
    sess = _live['session']
    if sess is not None:
        sess.free()
    _live['session'] = None


def grid_symmetry(scf, mf, C, H, P):
    """(GridSymmetry, '') of the grid of mf and the MOs C, or (None, reason)
    when the work is done on all points (reason '' without a point group or
    with $scf grid_symmetry = false)"""
    from graci.interfaces.scf import scf_native
    S, tables, note = scf_native.symmetry_tables(mf.mol)
    unique, note_grid = scf_native.unique_grid(scf, S, mf.grids)
    if unique is None:
        return None, (note or note_grid) if getattr(scf, 'grid_symmetry', True) else ''
    irr, resid = S.column_irreps(C, tables)
    if resid.max() > MO_TOL:
        return None, 'an orbital mixes irreps (%.1e)' % resid.max()
    return GridSymmetry(S, tables, irr, H, P, unique), ''


class GridSession:

    def __init__(self, ci, key, mem_budget, block_bytes):
        scf = ci.scf
        self.scf, self.key, self.valid = scf, key, True
        self.mf = scf.pyscf_obj()
        C = np.asarray(ci.mos)
        occ = np.asarray(ci.occ_ref, dtype=float)
        self.C, self.nmo, self.nao = C, C.shape[1], C.shape[0]
        self.Cidx = np.where(np.abs(occ - 2.0) < 1e-6)[0]
        self.Oidx = np.where(np.abs(occ - 1.0) < 1e-6)[0]
        self.Vidx = np.where(np.abs(occ) < 1e-6)[0]
        self.H = np.concatenate([self.Cidx, self.Oidx])
        self.P = np.concatenate([self.Oidx, self.Vidx])
        self.nocca, self.nvirb = len(self.H), len(self.P)
        self.naux = int(ci.naux)
        self.occ_a = (occ > 0.5).astype(float)
        self.occ_b = (occ > 1.5).astype(float)
        self.is_dft = str(scf.xc).lower() != 'hf'
        self.x_ref = float(scf.hyb[2])
        self.xcgrid = None
        self.time_init = 0.0
        self.sym_note = ''
        if self.is_dft:
            t0 = time.time()
            sym, self.sym_note = grid_symmetry(scf, self.mf, C, self.H, self.P)
            self.xcgrid = XCGrid(self.mf, C, self.occ_a, self.occ_b, C[:, self.H], C[:, self.P],
                                 (self.nocca, self.nvirb, self.naux), mem_budget, block_bytes, lazy=True, sym=sym)
            self.time_init = time.time() - t0

    @property
    def cache(self):
        return self.xcgrid is not None and self.xcgrid.cache

    def free(self):
        if self.xcgrid is not None:
            self.xcgrid.free()
            self.xcgrid = None
        self.valid = False
