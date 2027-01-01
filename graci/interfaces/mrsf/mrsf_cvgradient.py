"""
Analytic nuclear gradients of CV-MRSF-TDDFT states: the response part of a
state on top of the MRSF gradient driver (mrsf_gradient.GradientDriver),
which does the Z-vector, the canonical multipliers of the frozen core and
the contraction with the derivative integrals.

With the sets y_m of C -> V excitations and the matrices Z_m = y_m + w_m,
w_m the partners of y_m in the MRSF slots x (dep/mrsf/src/cv/mrsf_cv.f90),
the excitation energy is, as a functional of the orbitals,
  omega = Tr Fa Ta + Tr Fb Tb - c sum_m K[Z_m]
          + 2c sum_m theta_m j(y_m).j(y_m + 2 w_m)
          + sum_k sum_pq AJ_k(p,q) (pq|k)
          + sum_xy sum_pq AK_xy(p,q) (p O_x|q O_y)
  K[Z] = sum Z(a,i) Z(b,j) (ab|ij),  j(y)^Q = sum B^Q_ai y(a,i),
with k and xy = O1O1, O2O2, O1O2. Every term besides -c K[Z_m] and the
Coulomb terms has two SOMOs in its integrals and is collected in the MO
matrices AJ_k and AK_xy. Fa and Fb are the only place where the XC
functional enters.

The particle-particle parts of Ta, Tb and AJ_k are sums of products of the
columns of Z_m, which makes them part of the second family of the
three-index density, Yf_m X Z_m^T: they are written as
  Ta: sum_m Z_m wa Z_m^T,  Tb: sum_m Z_m wb Z_m^T   (weights of the core and
                                                     the SOMO columns)
  AJ_k: sum_mn cJ_k(m,n) Z_m 1_C Z_n^T + Z_S 1_O mJ_k 1_O Z_S^T
on all particles; their elements with a SOMO are taken off the hole-hole
and particle-hole parts ("effective" densities).

All terms are quadratic in the state vector, as the derivative couplings
require (see GradientDriver.run); the amplitudes of the driver are the
vectors (nvirb, ncol) of the energy code.
"""
import sys
import numpy as np

import graci.interfaces.mrsf.mrsf_init as mrsf_init
import graci.interfaces.mrsf.mrsf_grad as mrsf_grad
from graci.interfaces.mrsf.mrsf_gradient import GradientDriver, _sym

W = np.sqrt(0.5)                         # pair states <-> the other states
# pairs of SOMOs k = 0, 1, 2
PAIRS = ((0, 0), (1, 1), (0, 1))
KXY = ((0, 2), (2, 1))
# sets: G, D, S, T, and U (triplets), the C -> V slots of x
G, D, S = 0, 1, 2
# weights of the core and the SOMO columns of Z_m in Ta and Tb
WA = np.array([0.5, 0.0])
WB = np.array([0.5, 1.0/3.0])


class CVGradientDriver(GradientDriver):

    def __init__(self, ci):
        super().__init__(ci)
        self.tab = mrsf_init.cv_tables(self.mult)
        self.ncol = int(ci.ncol)
        self.nset = self.tab['nset']
        nC, n = self.nC, self.nmo
        # MO indices of the classes as open meshes
        self.ixC = np.ix_(self.Cidx, self.Cidx)
        self.ixV = np.ix_(self.Vidx, self.Vidx)
        self.ixH = np.ix_(self.H, self.H)
        self.ixP = np.ix_(self.P, self.P)
        self.ixVH = np.ix_(self.Vidx, self.H)
        # coefficients of the particle-particle part of AJ_k
        tb, c = self.tab['b'], self.x_resp
        self.cJ = c*self.tab['vJ'][:, :self.nset, :self.nset]
        inv = np.linalg.inv(tb[:, :, S])
        self.mJ = np.zeros((3, 2, 2))
        for x in (0, 1):
            for z in (0, 1):
                m = c*np.einsum('sm,tm->st', tb[x], tb[z])
                m[x, z] -= c
                self.mJ[KXY[x][z]] += 0.5*(inv.T @ (m + m.T) @ inv)
        self.Bk = np.stack([self.Bso[:, self.Oidx[x], y] for x, y in PAIRS], axis=1)     # (naux, 3)

    # ------------------------------------------------------------------
    # amplitudes and densities
    # ------------------------------------------------------------------
    def expanded_amplitudes(self, istate):
        """state vector (nvirb, ncol) of adiabatic state istate (0-based):
        [x | y_G y_D y_S y_T], with the pair states in the slots OO
        (O1, O1), G (O1, O2), D (O2, O1) of x (particle, hole)"""
        irr, st = self.ci.state_sym(istate)
        X = np.array(self.ci.amps['adiabatic'][irr][:, st].reshape(self.nvirb, self.ncol, order='F'))
        for k in self.Cf:
            h = self.Hloc[k]
            cols = [h] + [self.nocca + m*self.nC + h for m in range(4)]
            if np.abs(X[:, cols]).max() > 1e-12:
                sys.exit('CV-MRSF gradients: amplitudes on frozen holes (inconsistent frozen core)')
        return X

    def split(self, X):
        """x(C -> O) (2, nC), x(O -> V) (2, nV), the pair slots OO, G, D and
        the sets y (nV, nC, nset)"""
        nC, nh = self.nC, self.nocca
        xCO, xOV = X[:2, :nC], X[2:, nC:nh].T
        xp = np.array([X[0, nC], X[0, nC + 1], X[1, nC]])
        y = np.zeros((self.nV, nC, self.nset))
        for m in range(4):
            y[:, :, m] = X[2:, nh + m*nC:nh + (m + 1)*nC]
        if self.nset == 5:
            y[:, :, 4] = X[2:, :nC]
            xp[1:] = 0.0
        return xCO, xOV, xp, y

    def state_densities(self, X):
        """the matrices of the energy functional for a state vector X: dict
        with Ta, Tb, AJ (3, nmo, nmo), AK (3, nmo, nmo), the stacks Z, Zj =
        y + 2 w, Y = y (nvirb, nocca, nset) and wov = x(O -> V)"""
        t, c, s, ns, n = self.tab, self.x_resp, self.s, self.nset, self.nmo
        C, V, O = self.Cidx, self.Vidx, self.Oidx
        nC = self.nC
        xCO, xOV, xp, y = self.split(X)
        x2 = W*np.array([[xp[0], 0.0], [0.0, -s*xp[0]]]) + np.array([[0.0, xp[1]], [xp[2], 0.0]])
        # partners of the sets
        Z = np.zeros((self.nvirb, self.nocca, ns), order='F')
        Z[2:, :nC] = y
        Z[:2, :nC] = np.einsum('xsm,si->xim', t['a'], xCO)
        Z[2:, nC:] = np.einsum('xsm,sa->axm', t['b'], xOV)
        Z[:2, nC:] = W*np.einsum('xypm,p->xym', t['o'], xp)
        A, B, OO = Z[:2, :nC], Z[2:, nC:], Z[:2, nC:]
        Yo = np.zeros_like(Z); Yo[2:, :nC] = y

        Ta, Tb, AJ, AK = np.zeros((n, n)), np.zeros((n, n)), np.zeros((3, n, n)), np.zeros((3, n, n))

        def add(M, r, q, v):
            M[np.ix_(np.atleast_1d(r), np.atleast_1d(q))] += v

        def sym(M, r, q, v):
            add(M, r, q, v)
            add(M, q, r, v.T)
        # MRSF densities of the slots x, without C -> V
        Xm = np.zeros((self.nvirb, self.nocca))
        Xm[:2, :nC] = xCO; Xm[2:, nC:] = xOV.T; Xm[:2, nC:] = x2
        Ta[self.ixH] -= Xm.T @ Xm
        Tb[self.ixP] += Xm @ Xm.T
        # x - y: Fp = Fb - c K_O/2 (particles), Fh = Fa + c K_O/2 (holes)
        yC = y.transpose(0, 2, 1).reshape(self.nV*ns, nC)             # (a m, i)
        yV = y.reshape(self.nV, nC*ns)                                # (a, i m)
        vo = yV @ A.reshape(2, nC*ns).T
        co = -np.einsum('ajm,axm->jx', y, B)
        vc = y @ (W*(t['fp'].T @ xp))
        sym(Tb, V, O, vo); sym(Tb, V, C, vc); sym(Ta, C, O, co)
        for k in (0, 1):
            sym(AK[k], V, O, -0.5*c*vo); sym(AK[k], V, C, -0.5*c*vc); sym(AK[k], C, O, 0.5*c*co)
        # y - y: Fbar and the energies of the pair states
        N = np.einsum('ajm,ajn->mn', y, y)
        d, o = N[G, G] - N[D, D], np.sqrt(2.0)*(N[D, S] - N[G, S])
        for T in (Ta, Tb):
            T[self.ixV] += 0.5*(yV @ yV.T)
            T[self.ixC] -= 0.5*(yC.T @ yC)
            add(T, O, O, 0.5*np.array([[d, o], [o, -d]]))
        for m in range(ns):
            for k in range(m + 1):
                f = 1.0 if k == m else 2.0
                vJ, vK, cK = t['vJ'][:, m, k], t['vK'][:, :, m, k], t['cK'][:, :, m, k]
                if not (vJ.any() or vK.any()):
                    continue
                Mv, Mc = f*c*(y[:, :, m] @ y[:, :, k].T), f*c*(y[:, :, m].T @ y[:, :, k])
                for q, (x, z) in enumerate(PAIRS):
                    if vJ[q]:
                        AJ[q][self.ixV] += vJ[q]*_sym(Mv)
                        AJ[q][self.ixC] -= vJ[q]*_sym(Mc)
                    if x == z:
                        AK[q][self.ixV] += vK[x, z]*_sym(Mv)
                        AK[q][self.ixC] += cK[x, z]*_sym(Mc)
                    else:
                        AK[q][self.ixV] += vK[0, 1]*Mv + vK[1, 0]*Mv.T
                        AK[q][self.ixC] += cK[0, 1]*Mc + cK[1, 0]*Mc.T
        o1, o2 = O
        g, h = N[G, G] + N[D, D], c*np.sqrt(0.5)*(N[G, S] + N[D, S])
        AJ[0][o1, o1] += 0.5*c*g; AJ[1][o2, o2] += 0.5*c*g; AJ[0][o2, o2] -= c*g
        for q, v in ((0, -h), (1, h), (2, 0.5*c*g - c*N[G, D] + c*N[S, S])):
            AJ[q][o1, o2] += v; AJ[q][o2, o1] += v
        # integrals with three SOMOs
        tv = c*np.einsum('kzsm,aim,si->kza', t['w_co'], y, xCO)
        tc = c*np.einsum('kzsm,aim,sa->kzi', t['w_ov'], y, xOV)
        for q in range(3):
            sym(AJ[q], O, V, tv[q]); sym(AJ[q], O, C, tc[q])
        # pairing terms of the MRSF slots (spin-pair couplings c)
        k = s*c
        for M, q, r, v in ((AK[0], C, C, np.outer(xCO[1], xCO[1])), (AK[1], C, C, np.outer(xCO[0], xCO[0])),
                           (AK[2], C, C, -2.0*np.outer(xCO[0], xCO[1])),
                           (AK[0], V, V, np.outer(xOV[1], xOV[1])), (AK[1], V, V, np.outer(xOV[0], xOV[0])),
                           (AK[2], V, V, -2.0*np.outer(xOV[0], xOV[1])),
                           (AK[2], C, V, 2.0*(np.outer(xCO[0], xOV[1]) - np.outer(xCO[1], xOV[0]))),
                           (AK[2], V, C, 2.0*(np.outer(xOV[0], xCO[1]) - np.outer(xOV[1], xCO[0])))):
            add(M, q, r, k*v)
        # exchange -c K[x] of the slots x, and + c K[w_m], which -c K[Z_m] has too much
        for f, r, l, p in [(-c, xCO, xOV.T, x2)] + [(c, A[..., m], B[..., m], OO[..., m]) for m in range(ns)]:
            for x in (0, 1):
                for z in (0, 1):
                    q = KXY[x][z]
                    add(AJ[q], C, C, f*_sym(np.outer(r[x], r[z])))
                    add(AJ[q], V, V, f*_sym(np.outer(l[:, x], l[:, z])))
                    add(AJ[q], O, O, f*_sym(np.outer(p[x], p[z])))
                    sym(AJ[q], O, C, f*np.outer(p[x], r[z]))
                    for u in (0, 1):
                        sym(AJ[KXY[u][z]], O[x], V, f*p[x, u]*l[None, :, z])
                    M = 2.0*f*np.outer(l[:, z], r[x])
                    if x == z:
                        sym(AK[q], V, C, 0.5*M)
                    elif x == 0:
                        add(AK[2], V, C, M)
                    else:
                        add(AK[2], C, V, M.T)
        return {'Ta': Ta, 'Tb': Tb, 'AJ': AJ, 'AK': AK, 'Z': Z, 'Y': Yo, 'Zj': 2.0*Z - Yo, 'xOV': xOV, 'y': y}

    def T_densities(self, X):
        d = self.state_densities(X)
        return d['Ta'], d['Tb']

    def effective(self, d):
        """the hole-hole and virtual-hole parts of Ta, Tb and AJ_k without the
        elements of their particle-particle parts (see the header); returns
        (HHa, HHb, Za, Zb, AJhh (nocca, nocca, 3), AJvh (nvirb, nocca, 3)),
        the particle-hole parts with empty SOMO rows"""
        nC, ns, Z = self.nC, self.nset, d['Z']
        ZC, ZO = Z[:, :nC].reshape(self.nvirb, -1, order='F'), Z[:, nC:].reshape(self.nvirb, -1, order='F')
        PC, PO = ZC @ ZC.T, ZO @ ZO.T

        def rest(M, PP):
            M = np.array(M)
            M[self.ixP] -= PP
            big = np.abs(M[self.ixV]).max(initial=0.0)
            if big > 1e-10*max(1.0, np.abs(PP).max(initial=0.0)):
                sys.exit('CV-MRSF gradients: inconsistent particle-particle densities (%.1e)' % big)
            vh = np.zeros((self.nvirb, self.nocca))
            vh[2:] = M[self.ixVH]
            return M[self.ixH], vh
        HHa, Za = rest(d['Ta'], WA[0]*PC)
        HHb, Zb = rest(d['Tb'], WB[0]*PC + WB[1]*PO)
        hh, vh = np.zeros((self.nocca, self.nocca, 3)), np.zeros((self.nvirb, self.nocca, 3))
        ZS = Z[:, nC:, S]
        for k in range(3):
            ZCc = np.einsum('ajn,mn->ajm', Z[:, :nC], self.cJ[k]).reshape(self.nvirb, -1, order='F')
            hh[:, :, k], vh[:, :, k] = rest(d['AJ'][k], ZCc @ ZC.T + ZS @ self.mJ[k] @ ZS.T)
        return HHa, HHb, Za, Zb, hh, vh

    def fam_bytes_state(self):
        """memory of the per-state families kept between the two passes"""
        ns, nh, np_ = self.nset, self.nocca, self.nvirb
        return 8.0*self.naux*((1 + ns)*nh*nh + (1 + ns)*nh*np_ + self.naux)

    # ------------------------------------------------------------------
    # pass 1: the large families and the terms with two SOMOs
    # ------------------------------------------------------------------
    def exchange_pass(self, sd):
        """the exchange -c sum_m K[Z_m] and the additions of all other terms
        to the families that do not depend on the Z-vector"""
        d, c = sd['d'], self.x_resp
        nC, nh, ns, dims = self.nC, self.nocca, self.nset, self.dims
        Z = d['Z']
        with self.tm('rhs: state (exchange)'):
            sd['st'] = st = mrsf_grad.state(c, Z, dims, None)
        with self.tm('rhs: state (small terms)'):
            HHa, HHb, Za, Zb, AJhh, AJvh = sd['eff']
            Ghh, Fhp, Yf, Bk = st['Ghh'], st['Fhp'], st['Yf'], self.Bk
            # Coulomb vectors of the particle-particle densities of both
            # spins and of AJ_k
            wt = WA + WB
            st['jT'] = wt[0]*np.einsum('qmm->q', st['jC']) + wt[1]*np.einsum('qxxm->q', st['jO'])
            app = np.einsum('kmn,qmn->qk', self.cJ, st['jC']) + np.einsum('kxy,qxy->qk', self.mJ, st['jO'][..., S])
            st['aJ'] = aJ = app + mrsf_grad.jq_of(AJhh, 2.0*AJvh, dims)
            # their pairs with the reference density and with (..|O_x O_y)
            for m in range(ns):
                mats, vecs = [np.hstack([wt[0]*Z[:, :nC, m], wt[1]*Z[:, nC:, m]])], [st['dq']]
                for k in range(3):
                    M = np.zeros((self.nvirb, nh))
                    M[:, :nC] = np.einsum('ajn,n->aj', Z[:, :nC], self.cJ[k, m])
                    if m == S:
                        M[:, nC:] = Z[:, nC:, m] @ self.mJ[k]
                    if M.any():
                        mats.append(M); vecs.append(Bk[:, k])
                mrsf_grad.fam_outer(Yf[..., m], 0, self.nvirb, 0, nh, [0.25*M for M in mats], vecs)
            st['gpp'] += 0.5*(np.column_stack([st['jT'], app]) @ np.column_stack([st['dq'], Bk]).T)
            mrsf_grad.fam_outer(Ghh, 0, nh, 0, nh, [0.5*AJhh[:, :, k] for k in range(3)], list(Bk.T))
            mrsf_grad.fam_outer(Fhp, 0, nh, 0, self.nvirb, [AJvh[:, :, k].T for k in range(3)], list(Bk.T))
            for k, (x, z) in enumerate(PAIRS):
                Ghh[nC + x, nC + z] += 0.5*aJ[:, k]
            # AK_xy: V_x(p,Q) = dE/dB^Q_{p O_x}
            AK, B = d['AK'], self.Bso
            V = np.stack([2.0*(AK[0] @ B[:, :, 0].T) + AK[2] @ B[:, :, 1].T,
                          2.0*(AK[1] @ B[:, :, 1].T) + AK[2].T @ B[:, :, 0].T], axis=2)
            st['Vx'] = V
            for x in (0, 1):
                Ghh[:, nC + x] += 0.5*V[self.H, :, x]
                Fhp[nC + x, 2:] += 0.5*V[self.Vidx, :, x]
            # Coulomb terms 2c theta_m j(y_m).j(y_m + 2 w_m)
            sets = [m for m in range(ns) if self.tab['theta'][m] != 0.0]
            st['jy'] = jy = mrsf_grad.jq_of(None, d['Y'][:, :, sets], dims)
            st['jz'] = jz = mrsf_grad.jq_of(None, d['Zj'][:, :, sets], dims)
            mats = [c*d['Y'][:, :, m].T for m in sets] + [c*d['Zj'][:, :, m].T for m in sets]
            mrsf_grad.fam_outer(Fhp, 0, nh, 0, self.nvirb, mats, list(jz.T) + list(jy.T))
            sd['sets'] = sets

    # ------------------------------------------------------------------
    # generalised Fock matrix of the excitation energy
    # ------------------------------------------------------------------
    def vv_factors(self, d):
        """AO factors Wa (nao, ka), Wb of the virtual-virtual parts of Ta and
        Tb: C_V T C_V^T = W W^T; Wb = [Wa | C_V x(O -> V)]"""
        y = d['y'].reshape(self.nV, -1)
        y = y[:, np.any(y != 0.0, axis=0)]
        CV = self.C[:, self.Vidx]
        Wa = CV @ (W*y)
        return Wa, np.hstack([Wa, CV @ d['xOV'].T])

    def mean_field(self, sd):
        """G^a (columns H) and G^b (columns C) of the densities Ta, Tb"""
        d, st, x = sd['d'], sd['st'], self.x_ref
        HHa, HHb, Za, Zb = sd['eff'][:4]
        H, P, V = self.H, self.P, self.Vidx
        pa, pb, ha, hb = mrsf_grad.gfock(x, self.dims, HHa, Za, Zb, st['jT'], True, True)
        # hole-hole part of the beta density: J - x K for G^b, J for G^a
        pb2, pa2, hb2, ha2 = mrsf_grad.gfock(x, self.dims, HHb, None, None, None, True, True)
        # exchange of the particle-particle parts (KT: all and SOMO columns)
        HP, HH = st['KT_HP'], st['KT_HH']
        ka = [WA[0]*(K[:, :, 0] - K[:, :, 1]) + WA[1]*K[:, :, 1] for K in (HP, HH)]
        kb = [WB[0]*(K[:, :, 0] - K[:, :, 1]) + WB[1]*K[:, :, 1] for K in (HP, HH)]
        pa = (pa + pa2)[:, :, 0] - x*ka[0]; pb = (pb + pb2)[:, :, 0] - x*kb[0]
        ha = (ha + ha2)[:, :, 0] - x*ka[1]; hb = (hb + hb2)[:, :, 0] - x*kb[1]
        if self.is_dft:
            passes = [self.xcgrid.passes([d['Ta'], d['Tb']])]
            CH, CV = self.C[:, H], self.C[:, V]
            L = np.stack([CH @ (0.5*T[self.ixH]) + CV @ T[self.ixVH] for T in (d['Ta'], d['Tb'])], axis=2)
            R = np.stack([CH, CH], axis=2)
            VHP, VHH = self.xcgrid.kernel(L[..., None], R[..., None], [[1], [1]], True, True, passes=passes)
            Wa, Wb = self.vv_factors(d)
            R = np.zeros((self.nao, Wb.shape[1], 2, 1))
            R[:, :Wa.shape[1], 0, 0] = Wa; R[:, :, 1, 0] = Wb
            VHP2, VHH2 = self.xcgrid.kernel(0.5*R, R, [[0], [0]], True, True, passes=passes)
            VHP, VHH = VHP + VHP2, VHH + VHH2
            pa += VHP[:, :, 0, 0]; pb += VHP[:, :, 1, 0]
            ha += VHH[:, :, 0, 0]; hb += VHH[:, :, 1, 0]
        Ga = np.zeros((self.nmo, self.nmo)); Gb = np.zeros((self.nmo, self.nmo))
        Ga[np.ix_(P, H)] = pa.T; Ga[self.ixH] = ha
        Gb[np.ix_(P, H)] = pb.T; Gb[self.ixH] = hb
        return Ga, Gb

    def gfock_state(self, sd):
        """F_pq = d omega / dT_pq"""
        d, st, c = sd['d'], sd['st'], self.x_resp
        H, P, O, Vi = self.H, self.P, self.Oidx, self.Vidx
        nmo, naux = self.nmo, self.naux
        F = 2.0*(self.fa @ d['Ta'] + self.fb @ d['Tb'])
        with self.tm('rhs: gfock_omega (mean field)'):
            Ga, Gb = self.mean_field(sd)
        F[:, H] += 2.0*Ga[:, H]
        F[:, self.Cidx] += 2.0*Gb[:, self.Cidx]
        # exchange of the Z_m
        F[:, H] += self.cols_H(st['LaH'], st['LaP'])
        Lb = np.zeros((nmo, self.nvirb))
        Lb[H] = st['LbH']; Lb[Vi] = st['LbP'][2:]
        F[:, P] += Lb
        with self.tm('rhs: gfock_omega (small terms)'):
            # AK_xy
            B, V = self.Bso, st['Vx']
            F += B[:, :, 0].T @ V[:, :, 0].T + B[:, :, 1].T @ V[:, :, 1].T
            Fo = mrsf_grad.bdot(V[self.Cidx], 'core', nmo, naux) + mrsf_grad.bdot(V[Vi], 'virt', nmo, naux)
            for z in (0, 1):
                Fo += B[:, :, z].T @ V[O[z]]
            F[:, O] += Fo
            # AJ_k and the Coulomb terms, one set of Coulomb matrices
            ns = len(sd['sets'])
            JHH, JHP, JPP = mrsf_grad.jblocks(np.hstack([self.Bk, st['jz'], st['jy']]), self.dims)
            J = [self.full_from_blocks(JHH[:, :, v], JHP[:, :, v], JPP[:, :, v]) for v in range(3 + 2*ns)]
            for k, (x, z) in enumerate(PAIRS):
                F += 2.0*(J[k] @ d['AJ'][k])
                F[:, O[x]] += B[:, :, z].T @ st['aJ'][:, k]
                F[:, O[z]] += B[:, :, x].T @ st['aJ'][:, k]
            for i, m in enumerate(sd['sets']):
                for Jm, M in ((J[3 + i], d['Y'][:, :, m]), (J[3 + ns + i], d['Zj'][:, :, m])):
                    F[:, H] += 2.0*c*(Jm[:, P] @ M)
                    F[:, P] += 2.0*c*(Jm[:, H] @ M.T)
        return F

    # ------------------------------------------------------------------
    # per-state stages
    # ------------------------------------------------------------------
    def prepare_state(self, ist, Xt=None, extra=None):
        """pass 1 of a state (see GradientDriver.prepare_state); Xt: state
        vector (nvirb, ncol) used instead of that of state ist"""
        with self.tm('rhs: densities'):
            X = self.expanded_amplitudes(ist) if Xt is None else np.array(Xt)
            d = self.state_densities(X)
            sd = {'ist': ist, 'd': d, 'eff': self.effective(d)}
        self.exchange_pass(sd)
        sd['Fo'] = self.gfock_state(sd)
        with self.tm('rhs: zeta'):
            sd['zeta'] = self.zeta(sd['Fo'] if extra is None else sd['Fo'] + extra)
            sd['Fzeta'] = self.gfock_zeta(sd['zeta']) if self.N else np.zeros((self.nmo, self.nmo))
        return sd

    def finish_state(self, sd, z):
        """pass 2 of a state (see GradientDriver.finish_state)"""
        C, d, st = self.C, sd['d'], sd['st']
        with self.tm('fam: gfock_z'):
            Fz = self.gfock_z(z)
        with self.tm('fam: W/densities'):
            Wm = 0.5*C @ _sym(sd['Fo'] + Fz + sd['Fzeta']) @ C.T
            pa, pb = self.pz_densities(z)
            pzeta = self.zeta_density(sd['zeta'])
            Pa, Pb = d['Ta'] + pa + pzeta, d['Tb'] + pb + pzeta
            Za, Zb = self.z_to_local(z)
        with self.tm('fam: finish'):
            # the hole-hole part of the beta density goes with the alpha
            # density, and its exchange with the SOMOs is taken off again
            HHa, HHb, Ea, Eb = sd['eff'][:4]
            hb = np.array(pzeta)
            hb[self.ixH] += HHb
            self.zeta_exchange_fix(st['Ghh'], hb)
            wpp = np.column_stack([WA + WB, WA])
            g = mrsf_grad.finish(self.x_ref, st, HHa + HHb + 2.0*pzeta[self.ixH], d['Z'], Za + Ea, Zb + Eb,
                                 self.occH, self.dims, wpp)[0]
        entries = [{'Xt': d['Z'][:, :, m], 'Yf': st['Yf'][..., m], 'pp_only': True} for m in range(self.nset)]
        entries[0].update(Ghh=st['Ghh'], Fhp=st['Fhp'], g=g, pp_only=False)
        with self.tm('fam: P_factors/AO'):
            fac = None
            if self.is_dft:
                fac = self.P_forms(d, Za, Zb, pzeta)
                sd['passes'] = self.xcgrid.passes([Pa, Pb])
            P_ao = (C @ Pa @ C.T, C @ Pb @ C.T)
        return entries, Wm, P_ao, fac

    def P_forms(self, d, Za, Zb, pzeta):
        """relaxed densities as quadratic forms P = B S B^T (see
        GradientDriver.P_quadratic) in the basis [C_H | C_P Za | C_P Zb | Wb],
        Za, Zb with the virtual-hole parts of Ta, Tb"""
        CH, CP, h = self.C[:, self.H], self.C[:, self.P], self.nocca
        Wa, Wb = self.vv_factors(d)
        ka, kb = Wa.shape[1], Wb.shape[1]
        forms, cols, pz = {}, [], pzeta[self.ixH]
        for s, (T, Zs, kw) in enumerate(((d['Ta'], Za, ka), (d['Tb'], Zb, kb))):
            Zt = np.array(Zs)
            Zt[2:] += T[self.ixVH]
            cols.append(CP @ Zt)
            n = 2*h + kw
            Sm = np.zeros((n, n))
            Sm[:h, :h] = T[self.ixH] + pz
            Sm[h:2*h, :h] = np.eye(h); Sm[:h, h:2*h] = np.eye(h)
            Sm[2*h:, 2*h:] = np.eye(kw)
            idx = np.concatenate([np.arange(h), h + s*h + np.arange(h), 3*h + np.arange(kw)]) + 1
            forms['ab'[s]] = (n, idx, Sm)
        return np.hstack(cols + [Wb]), forms
