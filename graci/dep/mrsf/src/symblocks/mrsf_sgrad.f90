!**********************************************************************
! mrsf_sgrad: the kernels of mrsf_gradient with the integrals in
! symmetry blocks (mrsf_sblocks); same arguments and results, i.e.
! arrays in the local hole / particle order with the full range of
! auxiliary functions (ordered irrep by irrep).
!
! Loops over the auxiliary functions are shared among the threads with
! sequential BLAS on the blocks. hh matrices are used in the irrep-
! sorted order of the holes ("sorted"): block (k,l) at (h0(k),h0(l)).
! Particle-hole matrices are split into their symmetries (phset_t with
! one vector); the products of an auxiliary function of irrep G with the
! part S have the symmetry L = G x S.
!**********************************************************************
module mrsf_sgrad

  use mrsf_constants
  use mrsf_global
  use mrsf_io
  use mrsf_sblocks
  use mrsf_sexch
  !$ use omp_lib

  implicit none

contains

!######################################################################
! hh_sort: hole-hole matrix in the sorted order; act(k,l): block (k,l)
! has a non-zero element
!######################################################################
  subroutine hh_sort(A, As, act)

    real(dp), intent(in)  :: A(nocca,nocca)
    real(dp), intent(out) :: As(nocca,nocca)
    logical, intent(out)  :: act(8,8)
    integer(is)           :: k, l

    do l = 1, nocca
       As(:,l) = A(hs,hs(l))
    enddo
    act = .false.
    do l = 1, nir
       do k = 1, nir
          if (nhi(k) == 0 .or. nhi(l) == 0) cycle
          act(k,l) = any(As(h0(k)+1:h0(k)+nhi(k),h0(l)+1:h0(l)+nhi(l)) /= 0.0_dp)
       enddo
    enddo

  end subroutine hh_sort

!######################################################################
! active_parts: the symmetries S with a non-zero element
!######################################################################
  subroutine active_parts(s, n, la)
    type(phset_t), intent(in) :: s
    integer(is), intent(out)  :: n, la(8)
    integer(is)               :: k
    n = 0
    la = 0
    do k = 1, nir
       if (s%nv(k) == 0 .or. nph(k) == 0) cycle
       n = n + 1
       la(n) = k
    enddo
  end subroutine active_parts

  function threads() result(n)
    integer(is) :: n
    n = 1
    !$ n = omp_get_max_threads()
  end function threads

!######################################################################
! sg_bso: B^Q_{p,O_x} for all MOs p
!######################################################################
  subroutine sg_bso(Bso)

    real(dp), intent(out) :: Bso(naux,nmo,2)
    integer(is)           :: x, p

    do x = 1, 2
       !$omp parallel do private(p) schedule(static)
       do p = 1, nmo
          if (Hinv(p) > 0) then
             call sb_hh(Hinv(p), nC+x, Bso(1,p,x))
          else
             call sb_ph(Pinv(p), nC+x, Bso(1,p,x))
          endif
       enddo
       !$omp end parallel do
    enddo

  end subroutine sg_bso

!######################################################################
! sg_booq: the hole-hole block B^Q_hh'
!######################################################################
  subroutine sg_booq(B)

    real(dp), intent(out) :: B(nocca,nocca,naux)
    integer(is)           :: l, q, GG, h, k, j, o

    !$omp parallel do private(l, q, GG, h, k, j, o) schedule(static)
    do l = 1, naux
       GG = qirr(l)
       q = l - q0(GG)
       B(:,:,l) = 0.0_dp
       do h = 1, nir
          k = smul(h, GG)
          do j = 1, nhi(h)
             o = ohh(h,GG) + (j-1)*nhi(k)
             B(hs(h0(k)+1:h0(k)+nhi(k)),hs(h0(h)+j),l) = bhh(GG)%B(o+1:o+nhi(k),q)
          enddo
       enddo
    enddo
    !$omp end parallel do

  end subroutine sg_booq

!######################################################################
! sg_jq: Coulomb vectors of hole-hole and particle-hole matrices
!######################################################################
  subroutine sg_jq(nvec, Ahh, Ahp, jq)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: Ahh(nocca,nocca,nvec), Ahp(nvirb,nocca,nvec)
    real(dp), intent(out)   :: jq(naux,nvec)
    type(phset_t)           :: s

    jq = 0.0_dp
    call sb_jq_hh(nvec, Ahh, 1.0_dp, jq)
    call ph_pack(nvec, nocca, nocca, Ahp, s)
    call sb_jq_ph(s, 1.0_dp, jq)

  end subroutine sg_jq

!######################################################################
! sg_jblocks: Coulomb matrices on the HH, HP and PP blocks
!######################################################################
  subroutine sg_jblocks(nvec, jq, JHH, JHP, JPP)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: jq(naux,nvec)
    real(dp), intent(out)   :: JHH(nocca,nocca,nvec), JHP(nocca,nvirb,nvec), JPP(nvirb,nvirb,nvec)
    type(phset_t)           :: s

    call sb_j_hh(nvec, jq, JHH)
    call sb_j_ph(nvec, jq, s)
    JHP = 0.0_dp
    call ph_add_t(s, 1.0_dp, JHP)
    call sb_j_pp(nvec, jq, JPP)

  end subroutine sg_jblocks

!######################################################################
! sg_gfock: Coulomb and exchange parts of the spin Fock response (gfock
! of mrsf_gradient; flags 1 Ahh, 2 Za, 4 Zb, 8 jq_add, 16 HP, 32 HH)
!######################################################################
  subroutine sg_gfock(nvec, cx, flags, Ahh, Za, Zb, jq_add, Ghpa, Ghpb, Ghha, Ghhb)

    integer(is), intent(in) :: nvec, flags
    real(dp), intent(in)    :: cx
    real(dp), intent(in)    :: Ahh(nocca,nocca,nvec), Za(nvirb,nocca,nvec), &
                               Zb(nvirb,nocca,nvec), jq_add(naux,nvec)
    real(dp), intent(out)   :: Ghpa(nocca,nvirb,nvec), Ghpb(nocca,nvirb,nvec), &
                               Ghha(nocca,nocca,nvec), Ghhb(nocca,nocca,nvec)

    logical               :: hasA, hasZa, hasZb, hasJ, wantHP, wantHH
    type(phset_t)         :: s, r
    real(dp), allocatable :: jq(:,:), Kh(:,:,:), Kp(:,:,:)
    integer(is)           :: v

    hasA   = iand(flags, 1_is) /= 0
    hasZa  = iand(flags, 2_is) /= 0
    hasZb  = iand(flags, 4_is) /= 0
    hasJ   = iand(flags, 8_is) /= 0
    wantHP = iand(flags, 16_is) /= 0
    wantHH = iand(flags, 32_is) /= 0

    if (wantHP) then
       Ghpa = 0.0_dp; Ghpb = 0.0_dp
    endif
    allocate(jq(naux,nvec))
    jq = 0.0_dp
    if (hasJ) jq = jq_add
    if (hasA) call sb_jq_hh(nvec, Ahh, 1.0_dp, jq)
    if (hasZa) then
       call ph_pack(nvec, nocca, nocca, Za, s)
       call sb_jq_ph(s, 2.0_dp, jq)
       if (wantHP) then
          call sx_kph(s, r)
          call ph_add_t(r, -cx, Ghpa)
          call sx_kx(s, r)
          call ph_add_t(r, -cx, Ghpa)
       endif
    endif
    if (hasZb) then
       call ph_pack(nvec, nocca, nocca, Zb, s)
       call sb_jq_ph(s, 2.0_dp, jq)
       if (wantHP) then
          call sx_kph(s, r)
          call ph_add_t(r, -cx, Ghpb)
          call sx_kx(s, r)
          call ph_add_t(r, -cx, Ghpb)
       endif
    endif
    if (wantHP) then
       call sb_j_ph(nvec, jq, s)
       call ph_add_t(s, 1.0_dp, Ghpa)
       call ph_add_t(s, 1.0_dp, Ghpb)
    endif
    if (wantHH) then
       call sb_j_hh(nvec, jq, Ghha)
       Ghhb = Ghha
    endif
    deallocate(jq)

    ! exchange of A on HP and HH, of Z on HH
    if (hasA .or. (wantHH .and. (hasZa .or. hasZb))) then
       allocate(Kh(nocca,nocca,2), Kp(nvirb,nocca,2))
       do v = 1, nvec
          call hole_exchange(hasA, hasZa, wantHP .and. hasA, wantHH, Ahh(1,1,v), Za(1,1,v), Kp(1,1,1), Kh(1,1,1))
          if (wantHP .and. hasA) call add_sorted_t(-cx, Kp(1,1,1), Ghpa(1,1,v))
          if (wantHH) call add_sorted_hh(-cx, Kh(1,1,1), Ghha(1,1,v))
          if (wantHH .and. hasZb) then
             call hole_exchange(.false., .true., .false., .true., Ahh(1,1,v), Zb(1,1,v), Kp(1,1,2), Kh(1,1,2))
             call add_sorted_hh(-cx, Kh(1,1,2), Ghhb(1,1,v))
          endif
       enddo
       deallocate(Kh, Kp)
    endif

  end subroutine sg_gfock

  subroutine add_sorted_t(fac, Ks, F)
    real(dp), intent(in)    :: fac, Ks(nvirb,nocca)
    real(dp), intent(inout) :: F(nocca,nvirb)
    integer(is)             :: k, l
    do k = 1, nvirb
       do l = 1, nocca
          F(hs(l),ps(k)) = F(hs(l),ps(k)) + fac*Ks(k,l)
       enddo
    enddo
  end subroutine add_sorted_t

  subroutine add_sorted_hh(fac, Ks, F)
    real(dp), intent(in)    :: fac, Ks(nocca,nocca)
    real(dp), intent(inout) :: F(nocca,nocca)
    integer(is)             :: k, l
    do l = 1, nocca
       do k = 1, nocca
          F(hs(k),hs(l)) = F(hs(k),hs(l)) + fac*Ks(k,l)
       enddo
    enddo
  end subroutine add_sorted_hh

!######################################################################
! hole_exchange (one vector, results in the sorted order):
!   W1 = B^Q_HH A, W2 = B^Q_HP Z
!   Kp(a,i) = sum_Q [W1 B^Q_HP](i,a)
!   Kh      = sum_Q [W1 B^Q_HH + W2 B^Q_HH + (W2 B^Q_HH)^T]
!######################################################################
  subroutine hole_exchange(hasA, hasZ, doP, doH, A, Z, Kp, Kh)

    logical, intent(in)   :: hasA, hasZ, doP, doH
    real(dp), intent(in)  :: A(nocca,nocca), Z(nvirb,nocca)
    real(dp), intent(out) :: Kp(nvirb,nocca), Kh(nocca,nocca)

    real(dp), allocatable :: As(:,:), W1(:,:), W2(:,:), R1(:,:), R2(:,:), P(:,:)
    type(phset_t)         :: s
    integer(is)           :: l, q, GG, ki, kj, kl, g, na, la(8), t, Sy
    logical               :: act(8,8), a1(8,8), a2(8,8)

    allocate(As(nocca,nocca))
    act = .false.
    na = 0
    if (hasA) call hh_sort(A, As, act)
    if (hasZ) then
       call ph_pack(1_is, nocca, nocca, Z, s)
       call active_parts(s, na, la)
    endif
    Kp = 0.0_dp
    Kh = 0.0_dp
    !$omp parallel private(l, q, GG, ki, kj, kl, g, t, Sy, a1, a2, W1, W2, R1, R2, P)
    call blas_sequential()
    allocate(W1(nocca,nocca), W2(nocca,nocca), R1(nocca,nocca), R2(nocca,nocca), P(nvirb,nocca))
    R1 = 0.0_dp; R2 = 0.0_dp; P = 0.0_dp
    !$omp do schedule(dynamic,4)
    do l = 1, naux
       GG = qirr(l)
       q = l - q0(GG)
       a1 = .false.; a2 = .false.
       if (hasA) then
          do kj = 1, nir
             ki = smul(kj, GG)
             do kl = 1, nir
                if (.not. act(kj,kl) .or. nhi(ki) == 0) cycle
                call dgemm('N','N', nhi(ki), nhi(kl), nhi(kj), 1.0_dp, bhh(GG)%B(ohh(kj,GG)+1,q), nhi(ki), &
                     As(h0(kj)+1,h0(kl)+1), nocca, 0.0_dp, W1(h0(ki)+1,h0(kl)+1), nocca)
                a1(ki,kl) = .true.
             enddo
          enddo
       endif
       do t = 1, na
          Sy = la(t)
          do kl = 1, nir
             g = smul(kl, Sy)
             ki = smul(g, GG)
             if (nhi(kl) == 0 .or. npi(g) == 0 .or. nhi(ki) == 0) cycle
             call dgemm('T','N', nhi(ki), nhi(kl), npi(g), 1.0_dp, bph(GG)%B(oph(ki,GG)+1,q), npi(g), &
                  s%z(zpos(s,Sy,kl)+1), npi(g), 0.0_dp, W2(h0(ki)+1,h0(kl)+1), nocca)
             a2(ki,kl) = .true.
          enddo
       enddo
       do kl = 1, nir
          kj = smul(kl, GG)       ! holes / particles that couple to kl
          do ki = 1, nir
             if (a1(ki,kl)) then
                if (doP .and. npi(kj) > 0) call dgemm('N','T', npi(kj), nhi(ki), nhi(kl), 1.0_dp, &
                     bph(GG)%B(oph(kl,GG)+1,q), npi(kj), W1(h0(ki)+1,h0(kl)+1), nocca, 1.0_dp, &
                     P(p0(kj)+1,h0(ki)+1), nvirb)
                if (doH .and. nhi(kj) > 0) call dgemm('N','N', nhi(ki), nhi(kj), nhi(kl), 1.0_dp, &
                     W1(h0(ki)+1,h0(kl)+1), nocca, bhh(GG)%B(ohh(kj,GG)+1,q), nhi(kl), 1.0_dp, &
                     R1(h0(ki)+1,h0(kj)+1), nocca)
             endif
             if (a2(ki,kl) .and. doH .and. nhi(kj) > 0) call dgemm('N','N', nhi(ki), nhi(kj), nhi(kl), 1.0_dp, &
                  W2(h0(ki)+1,h0(kl)+1), nocca, bhh(GG)%B(ohh(kj,GG)+1,q), nhi(kl), 1.0_dp, &
                  R2(h0(ki)+1,h0(kj)+1), nocca)
          enddo
       enddo
    enddo
    !$omp end do
    !$omp critical
    if (doP) Kp = Kp + P
    if (doH) Kh = Kh + R1 + R2 + transpose(R2)
    !$omp end critical
    deallocate(W1, W2, R1, R2, P)
    call blas_restore()
    !$omp end parallel
    deallocate(As)

  end subroutine hole_exchange

!######################################################################
! sg_state: per-state exchange-channel quantities (grad_state)
!   T = B_PP X, Y = X B_HH (kept for all Q), S = B_HP X, U = sum X^T T
! The matrices X_m of the nset sets are split into their symmetries; the
! list of all these parts (set pm, symmetry psym) is the outer loop
!######################################################################
  subroutine sg_state(nset, cx, dqf, Xt, LaH, LaP, LbH, LbP, Ghh, Fhp, Yf, Sq, gpp, KT_HP, KT_HH, jC, jO)

    integer(is), intent(in) :: nset
    real(dp), intent(in)  :: cx, dqf(naux), Xt(nvirb,nocca,nset)
    real(dp), intent(out) :: LaH(nocca,nocca), LaP(nvirb,nocca), LbH(nocca,nvirb), LbP(nvirb,nvirb)
    real(dp), intent(out) :: Ghh(nocca,nocca,naux), Fhp(nocca,nvirb,naux), &
                             Yf(nvirb,nocca,naux,nset), Sq(nocca,nocca,naux,nset), gpp(naux,naux)
    real(dp), intent(out) :: KT_HP(nocca,nvirb,2), KT_HH(nocca,nocca,2), jC(naux,nset,nset), &
                             jO(naux,2,2,nset)

    type(phset_t)         :: x(nset)
    type(sarr_t)          :: tc(8,8*nset), yc(8,8*nset)          ! (G, part)
    integer(is)           :: pm(8*nset), psym(8*nset)
    real(dp), allocatable :: buf(:,:), sm(:), U(:,:), S(:,:,:), jT(:)
    integer(is) :: np, na, la(8), p1, p2, S1, S2, L1, L2, l, q, GG, G2, ki, kj, kl, g, h, me, nthr
    integer(is) :: o1, o2, o3, o4, o5, o6, o7, o8, ntot, i, j, a, k, o, m, n, ix, iy, jx, jy, oT, oX
    logical     :: au(8,8), as(8,8,nset)
    real(dp)    :: f
    real(dp), external :: ddot

    np = 0
    do m = 1, nset
       call ph_pack(1_is, nocca, nocca, Xt(1,1,m), x(m))
       call active_parts(x(m), na, la)
       do k = 1, na
          np = np + 1
          pm(np) = m
          psym(np) = la(k)
       enddo
    enddo
    do p1 = 1, np
       do GG = 1, nir
          L1 = smul(GG, psym(p1))
          allocate(tc(GG,p1)%B(max(nph(L1),1),max(nqi(GG),1)), yc(GG,p1)%B(max(nph(L1),1),max(nqi(GG),1)))
       enddo
    enddo

    ! accumulators in the sorted order: LaH, LaP, LbH, LbP, and for all
    ! and for the SOMO columns KHP, KHH
    o1 = 0; o2 = o1 + nocca**2; o3 = o2 + nvirb*nocca; o4 = o3 + nocca*nvirb
    o5 = o4 + nvirb**2; o6 = o5 + nocca*nvirb; o7 = o6 + nocca**2; o8 = o7 + nocca*nvirb
    ntot = o8 + nocca**2
    nthr = threads()
    allocate(buf(ntot,nthr), sm(ntot))
    jC = 0.0_dp; jO = 0.0_dp

    !$omp parallel private(U, S, p1, p2, S1, S2, L1, L2, l, q, GG, ki, kj, kl, g, h, me, i, j, a, k, o, &
    !$omp&                 m, n, ix, iy, jx, jy, oT, oX, au, as)
    call blas_sequential()
    me = 1
    !$ me = omp_get_thread_num() + 1
    buf(:,me) = 0.0_dp
    allocate(U(nocca,nocca), S(nocca,nocca,nset))
    !$omp do schedule(dynamic,4)
    do l = 1, naux
       GG = qirr(l)
       q = l - q0(GG)
       U = 0.0_dp; S = 0.0_dp
       au = .false.; as = .false.
       do p1 = 1, np
          m  = pm(p1)
          S1 = psym(p1)
          L1 = smul(GG, S1)
          tc(GG,p1)%B(:,q) = 0.0_dp
          yc(GG,p1)%B(:,q) = 0.0_dp
          do kj = 1, nir
             if (nhi(kj) == 0) cycle
             g  = smul(kj, L1)
             h  = smul(kj, S1)
             kl = smul(kj, GG)
             ki = smul(h, GG)
             ! T[g,kj] = B[g,h] X[h,kj]
             if (npi(g) > 0 .and. npi(h) > 0) then
                if (g >= h) then
                   call dgemm('N','N', npi(g), nhi(kj), npi(h), 1.0_dp, bpp(GG)%B(opp(h,GG)+1,q), npi(g), &
                        x(m)%z(zpos(x(m),S1,kj)+1), npi(h), 0.0_dp, tc(GG,p1)%B(oph(kj,L1)+1,q), npi(g))
                else
                   call dgemm('T','N', npi(g), nhi(kj), npi(h), 1.0_dp, bpp(GG)%B(opp(g,GG)+1,q), npi(h), &
                        x(m)%z(zpos(x(m),S1,kj)+1), npi(h), 0.0_dp, tc(GG,p1)%B(oph(kj,L1)+1,q), npi(g))
                endif
             endif
             ! Y[g,kj] = X[g,kl] B[kl,kj]
             if (npi(g) > 0 .and. nhi(kl) > 0) call dgemm('N','N', npi(g), nhi(kj), nhi(kl), 1.0_dp, &
                  x(m)%z(zpos(x(m),S1,kl)+1), npi(g), bhh(GG)%B(ohh(kj,GG)+1,q), nhi(kl), 0.0_dp, &
                  yc(GG,p1)%B(oph(kj,L1)+1,q), npi(g))
             ! S[ki,kj] = B[h,ki]^T X[h,kj]
             if (npi(h) > 0 .and. nhi(ki) > 0) then
                call dgemm('T','N', nhi(ki), nhi(kj), npi(h), 1.0_dp, bph(GG)%B(oph(ki,GG)+1,q), npi(h), &
                     x(m)%z(zpos(x(m),S1,kj)+1), npi(h), 0.0_dp, S(h0(ki)+1,h0(kj)+1,m), nocca)
                as(ki,kj,m) = .true.
             endif
          enddo
       enddo
       do p2 = 1, np
          m  = pm(p2)
          S2 = psym(p2)
          L2 = smul(GG, S2)
          do p1 = 1, np
             n  = pm(p1)
             S1 = psym(p1)
             ! U[ki,kj] += X[g,ki]^T T[g,kj] (parts of the same set)
             if (n == m) then
                do kj = 1, nir
                   g = smul(kj, L2)
                   ki = smul(g, S1)
                   if (nhi(kj) == 0 .or. npi(g) == 0 .or. nhi(ki) == 0) cycle
                   call dgemm('T','N', nhi(ki), nhi(kj), npi(g), 1.0_dp, x(m)%z(zpos(x(m),S1,ki)+1), npi(g), &
                        tc(GG,p2)%B(oph(kj,L2)+1,q), npi(g), 1.0_dp, U(h0(ki)+1,h0(kj)+1), nocca)
                   au(ki,kj) = .true.
                enddo
                ! jO: T(:,O_x) . X(:,O_y)
                do iy = 1, 2
                   jy = hirr(nC+iy)
                   g  = smul(jy, S1)
                   do ix = 1, 2
                      jx = hirr(nC+ix)
                      if (smul(jx, L2) /= g .or. npi(g) == 0) cycle
                      oT = oph(jx,L2) + (hpos(nC+ix)-1)*npi(g) + 1
                      oX = zpos(x(m),S1,jy) + (hpos(nC+iy)-1)*npi(g) + 1
                      jO(l,ix,iy,m) = jO(l,ix,iy,m) + ddot(npi(g), tc(GG,p2)%B(oT,q), 1, x(m)%z(oX), 1)
                   enddo
                enddo
             endif
             ! jC: T(:,core) . X_n(:,core)
             if (n > m .or. S1 /= L2) cycle
             do kj = 1, nir
                g = smul(kj, L2)
                if (npi(g) == 0) cycle
                do j = 1, nhi(kj)
                   if (hs(h0(kj)+j) > nC) cycle
                   o = (j-1)*npi(g) + 1
                   jC(l,m,n) = jC(l,m,n) + ddot(npi(g), tc(GG,p2)%B(oph(kj,L2)+o,q), 1, x(n)%z(zpos(x(n),S1,kj)+o), 1)
                enddo
             enddo
          enddo
       enddo
       ! LaH[kl,kj] += B[kl,ki] U[ki,kj], LaP[g,kj] += B[g,ki] U[ki,kj]
       do kj = 1, nir
          do ki = 1, nir
             if (.not. au(ki,kj)) cycle
             kl = smul(ki, GG)
             if (nhi(kl) > 0) call dgemm('N','N', nhi(kl), nhi(kj), nhi(ki), 1.0_dp, bhh(GG)%B(ohh(ki,GG)+1,q), &
                  nhi(kl), U(h0(ki)+1,h0(kj)+1), nocca, 1.0_dp, buf(o1+h0(kl)+1+h0(kj)*nocca,me), nocca)
             if (npi(kl) > 0) call dgemm('N','N', npi(kl), nhi(kj), nhi(ki), 1.0_dp, bph(GG)%B(oph(ki,GG)+1,q), &
                  npi(kl), U(h0(ki)+1,h0(kj)+1), nocca, 1.0_dp, buf(o2+p0(kl)+1+h0(kj)*nvirb,me), nvirb)
          enddo
       enddo
       ! LbH += S Y^T, KHP += S T^T, LbP += T Y^T, KHH += S S^T
       do p1 = 1, np
          m  = pm(p1)
          S1 = psym(p1)
          L1 = smul(GG, S1)
          do kj = 1, nir
             g = smul(kj, L1)
             if (nhi(kj) == 0 .or. npi(g) == 0) cycle
             do ki = 1, nir
                if (.not. as(ki,kj,m)) cycle
                call dgemm('N','T', nhi(ki), npi(g), nhi(kj), 1.0_dp, S(h0(ki)+1,h0(kj)+1,m), nocca, &
                     yc(GG,p1)%B(oph(kj,L1)+1,q), npi(g), 1.0_dp, buf(o3+h0(ki)+1+p0(g)*nocca,me), nocca)
                call dgemm('N','T', nhi(ki), npi(g), nhi(kj), 1.0_dp, S(h0(ki)+1,h0(kj)+1,m), nocca, &
                     tc(GG,p1)%B(oph(kj,L1)+1,q), npi(g), 1.0_dp, buf(o5+h0(ki)+1+p0(g)*nocca,me), nocca)
             enddo
             do p2 = 1, np
                if (pm(p2) /= m) cycle
                L2 = smul(GG, psym(p2))
                h = smul(kj, L2)
                if (npi(h) == 0) cycle
                call dgemm('N','T', npi(h), npi(g), nhi(kj), 1.0_dp, tc(GG,p2)%B(oph(kj,L2)+1,q), npi(h), &
                     yc(GG,p1)%B(oph(kj,L1)+1,q), npi(g), 1.0_dp, buf(o4+p0(h)+1+p0(g)*nvirb,me), nvirb)
             enddo
          enddo
          ! the SOMO columns of KHP
          do ix = 1, 2
             kj = hirr(nC+ix)
             g  = smul(kj, L1)
             if (npi(g) == 0) cycle
             j = hpos(nC+ix)
             do ki = 1, nir
                if (.not. as(ki,kj,m)) cycle
                call dgemm('N','T', nhi(ki), npi(g), 1, 1.0_dp, S(h0(ki)+1,h0(kj)+j,m), nocca, &
                     tc(GG,p1)%B(oph(kj,L1)+(j-1)*npi(g)+1,q), npi(g), 1.0_dp, &
                     buf(o7+h0(ki)+1+p0(g)*nocca,me), nocca)
             enddo
          enddo
       enddo
       do m = 1, nset
          do kj = 1, nir
             do ki = 1, nir
                if (.not. as(ki,kj,m)) cycle
                do kl = 1, nir
                   if (as(kl,kj,m)) call dgemm('N','T', nhi(ki), nhi(kl), nhi(kj), 1.0_dp, &
                        S(h0(ki)+1,h0(kj)+1,m), nocca, S(h0(kl)+1,h0(kj)+1,m), nocca, 1.0_dp, &
                        buf(o6+h0(ki)+1+h0(kl)*nocca,me), nocca)
                enddo
             enddo
          enddo
          do ix = 1, 2
             j = h0(hirr(nC+ix)) + hpos(nC+ix)
             call dgemm('N','T', nocca, nocca, 1, 1.0_dp, S(1,j,m), nocca, S(1,j,m), nocca, 1.0_dp, &
                  buf(o8+1,me), nocca)
          enddo
       enddo
       ! the arrays of the driver
       do j = 1, nocca
          do i = 1, nocca
             Ghh(hs(i),hs(j),l) = -0.5_dp*cx*U(i,j)
             Sq(hs(i),hs(j),l,:) = S(i,j,:)
          enddo
       enddo
       Fhp(:,:,l) = 0.0_dp
       if (dqf(l) /= 0.0_dp) then
          Yf(:,:,l,:) = 0.25_dp*dqf(l)*Xt
       else
          Yf(:,:,l,:) = 0.0_dp
       endif
       do p1 = 1, np
          m  = pm(p1)
          L1 = smul(GG, psym(p1))
          do kj = 1, nir
             g = smul(kj, L1)
             do j = 1, nhi(kj)
                k = hs(h0(kj)+j)
                o = oph(kj,L1) + (j-1)*npi(g)
                do a = 1, npi(g)
                   Yf(ps(p0(g)+a),k,l,m) = Yf(ps(p0(g)+a),k,l,m) - 0.25_dp*cx*yc(GG,p1)%B(o+a,q)
                enddo
             enddo
          enddo
       enddo
    enddo
    !$omp end do
    deallocate(U, S)
    call blas_restore()
    !$omp end parallel
    call sum_threads(ntot, nthr, buf, sm)
    deallocate(buf)
    LaH = 0.0_dp; LaP = 0.0_dp; LbH = 0.0_dp; KT_HP = 0.0_dp; KT_HH = 0.0_dp
    call add_sorted_hh(-2.0_dp*cx, sm(o1+1), LaH)
    call add_sorted_hh(1.0_dp, sm(o6+1), KT_HH(1,1,1))
    call add_sorted_hh(1.0_dp, sm(o8+1), KT_HH(1,1,2))
    do j = 1, nocca
       do a = 1, nvirb
          LaP(ps(a),hs(j)) = -2.0_dp*cx*sm(o2+a+(j-1)*nvirb)
          LbH(hs(j),ps(a)) = -2.0_dp*cx*sm(o3+j+(a-1)*nocca)
          KT_HP(hs(j),ps(a),1) = sm(o5+j+(a-1)*nocca)
          KT_HP(hs(j),ps(a),2) = sm(o7+j+(a-1)*nocca)
       enddo
    enddo
    !$omp parallel do private(j, a) schedule(static)
    do j = 1, nvirb
       do a = 1, nvirb
          LbP(ps(a),ps(j)) = -2.0_dp*cx*sm(o4+a+(j-1)*nvirb)
       enddo
    enddo
    !$omp end parallel do
    deallocate(sm)
    do m = 1, nset
       do n = 1, m-1
          jC(:,n,m) = jC(:,m,n)
       enddo
    enddo

    ! gpp(Q,Q') = 2 sum_m T_m^Q . Yf_m^Q' = -cx/2 sum_m T_m^Q . Y_m^Q' + dqf(Q')/2 jT(Q)
    allocate(jT(naux))
    jT = 0.0_dp
    do m = 1, nset
       jT = jT + jC(:,m,m) + jO(:,1,1,m) + jO(:,2,2,m)
    enddo
    !$omp parallel do private(l, f) schedule(static)
    do l = 1, naux
       f = 0.5_dp*dqf(l)
       if (f /= 0.0_dp) then
          gpp(:,l) = f*jT
       else
          gpp(:,l) = 0.0_dp
       endif
    enddo
    !$omp end parallel do
    deallocate(jT)
    do L1 = 1, nir
       if (nph(L1) == 0) cycle
       do p2 = 1, np
          GG = smul(L1, psym(p2))
          do p1 = 1, np
             if (pm(p1) /= pm(p2)) cycle
             G2 = smul(L1, psym(p1))
             if (nqi(GG) == 0 .or. nqi(G2) == 0) cycle
             call dgemm('T','N', nqi(GG), nqi(G2), nph(L1), -0.5_dp*cx, tc(GG,p2)%B, nph(L1), &
                  yc(G2,p1)%B, nph(L1), 1.0_dp, gpp(q0(GG)+1,q0(G2)+1), naux)
          enddo
       enddo
    enddo

  end subroutine sg_state

!######################################################################
! sg_finish: z-dependent and mean-field contributions to the families
! and the metric matrix (grad_finish)
!######################################################################
  subroutine sg_finish(nset, cx, dq, jT, Ta, Xt, wpp, Za, Zb, Sq, occH, Ghh, Fhp, gpp, g, pq)

    integer(is), intent(in) :: nset
    real(dp), intent(in)    :: cx, dq(naux), jT(naux), Ta(nocca,nocca), Xt(nvirb,nocca,nset), wpp(2,2)
    real(dp), intent(in)    :: Za(nvirb,nocca), Zb(nvirb,nocca), Sq(nocca,nocca,naux,nset)
    real(dp), intent(in)    :: occH(nocca)
    real(dp), intent(inout) :: Ghh(nocca,nocca,naux), Fhp(nocca,nvirb,naux)
    real(dp), intent(in)    :: gpp(naux,naux)
    real(dp), intent(out)   :: g(naux,naux), pq(naux)

    type(phset_t)         :: x(nset), za1, zb1, zs
    real(dp), allocatable :: Ts(:,:), S(:,:), Wa(:,:), Wb(:,:), Fa(:,:), Fb(:,:), Zt(:,:)
    integer(is) :: nx(nset), lx(8,nset), n1, l1(8), n2, l2(8), l, q, GG, ki, kj, kl, ga, t, Sy, i, j, a, io, m
    integer(is) :: cls(nocca)
    logical     :: act(8,8), as(8,8), am(8,8), af(8,8)
    real(dp)    :: f

    do m = 1, nset
       call ph_pack(1_is, nocca, nocca, Xt(1,1,m), x(m))
       call active_parts(x(m), nx(m), lx(1,m))
    enddo
    call ph_pack(1_is, nocca, nocca, Za, za1)
    call ph_pack(1_is, nocca, nocca, Zb, zb1)
    call active_parts(za1, n1, l1)
    call active_parts(zb1, n2, l2)
    allocate(Ts(nocca,nocca), Zt(nvirb,nocca))
    call hh_sort(Ta, Ts, act)
    Zt = Za + Zb
    call ph_pack(1_is, nocca, nocca, Zt, zs)
    ! class of the sorted holes: 1 core, 2 SOMO
    do i = 1, nocca
       cls(i) = merge(1, 2, hs(i) <= nC)
    enddo

    ! Coulomb vector of the relaxed density
    pq = jT
    call sb_jq_hh(1_is, Ta, 1.0_dp, pq)
    call sb_jq_ph(zs, 2.0_dp, pq)

    !$omp parallel private(S, Wa, Wb, Fa, Fb, l, q, GG, ki, kj, kl, ga, t, Sy, i, j, a, io, m, as, am, af, f)
    call blas_sequential()
    allocate(S(nocca,nocca), Wa(nocca,nocca), Wb(nocca,nocca), Fa(nvirb,nocca), Fb(nvirb,nocca))
    !$omp do schedule(dynamic,4)
    do l = 1, naux
       GG = qirr(l)
       q = l - q0(GG)
       ! J-type pieces
       if (dq(l) /= 0.0_dp) then
          Ghh(:,:,l) = Ghh(:,:,l) + 0.5_dp*dq(l)*Ta
          do a = 1, nvirb
             do i = 1, nocca
                Fhp(i,a,l) = Fhp(i,a,l) + dq(l)*Zt(a,i)
             enddo
          enddo
       endif
       do i = 1, nocca
          Ghh(i,i,l) = Ghh(i,i,l) + 0.5_dp*pq(l)*occH(i)
       enddo

       ! Wa = Ta B_HH + B_HP Za, Wb = B_HP Zb
       Wa = 0.0_dp; Wb = 0.0_dp
       am = .false.
       do kl = 1, nir
          kj = smul(kl, GG)
          do ki = 1, nir
             if (.not. act(ki,kj) .or. nhi(kl) == 0) cycle
             call dgemm('N','N', nhi(ki), nhi(kl), nhi(kj), 1.0_dp, Ts(h0(ki)+1,h0(kj)+1), nocca, &
                  bhh(GG)%B(ohh(kl,GG)+1,q), nhi(kj), 1.0_dp, Wa(h0(ki)+1,h0(kl)+1), nocca)
             am(ki,kl) = .true.
          enddo
       enddo
       do t = 1, n1
          Sy = l1(t)
          call bhp_z(za1, Sy, GG, q, Wa, am)
       enddo
       do t = 1, n2
          Sy = l2(t)
          call bhp_z(zb1, Sy, GG, q, Wb, am)
       enddo
       do kl = 1, nir
          do ki = 1, nir
             if (.not. (am(ki,kl) .or. am(kl,ki))) cycle
             do j = h0(kl)+1, h0(kl)+nhi(kl)
                do i = h0(ki)+1, h0(ki)+nhi(ki)
                   f = Wa(i,j) + Wa(j,i)
                   if (cls(i) == 1) f = f + Wb(i,j)
                   if (cls(j) == 1) f = f + Wb(j,i)
                   Ghh(hs(i),hs(j),l) = Ghh(hs(i),hs(j),l) - 0.5_dp*cx*f
                enddo
             enddo
          enddo
       enddo

       ! Fa(a,i) = [B_HH Za^T + sum_m (S_m wpp) X_m^T](i,a), Fb = [B_HH Zb^T](i,a) (rows i in C)
       af = .false.
       Fa = 0.0_dp; Fb = 0.0_dp
       do t = 1, n1
          call z_bhh(za1, l1(t), GG, q, Fa, af)
       enddo
       do t = 1, n2
          call z_bhh(zb1, l2(t), GG, q, Fb, af)
       enddo
       do m = 1, nset
          call hh_sort(Sq(1,1,l,m), S, as)
          do j = 1, nocca
             do i = 1, nocca
                S(i,j) = wpp(cls(j),cls(i))*S(i,j)
             enddo
          enddo
          do t = 1, nx(m)
             Sy = lx(t,m)
             do kj = 1, nir
                ga = smul(kj, Sy)
                if (npi(ga) == 0) cycle
                do ki = 1, nir
                   if (.not. as(ki,kj)) cycle
                   call dgemm('N','T', npi(ga), nhi(ki), nhi(kj), 1.0_dp, x(m)%z(zpos(x(m),Sy,kj)+1), npi(ga), &
                        S(h0(ki)+1,h0(kj)+1), nocca, 1.0_dp, Fa(p0(ga)+1,h0(ki)+1), nvirb)
                   af(ga,ki) = .true.
                enddo
             enddo
          enddo
       enddo
       do ga = 1, nir
          do ki = 1, nir
             if (.not. af(ga,ki)) cycle
             do a = p0(ga)+1, p0(ga)+npi(ga)
                do i = h0(ki)+1, h0(ki)+nhi(ki)
                   io = hs(i)
                   f = Fa(a,i)
                   if (io <= nC) f = f + Fb(a,i)
                   Fhp(io,ps(a),l) = Fhp(io,ps(a),l) - cx*f
                enddo
             enddo
          enddo
       enddo
    enddo
    !$omp end do
    deallocate(S, Wa, Wb, Fa, Fb)
    call blas_restore()
    !$omp end parallel
    deallocate(Ts, Zt)

    !$omp parallel do private(l) schedule(static)
    do l = 1, naux
       g(:,l) = gpp(:,l)
    enddo
    !$omp end parallel do
    call add_metric(Ghh, g, Fhp)

  end subroutine sg_finish

!######################################################################
! bhp_z: W[ki,kj] += B^Q[g,ki]^T Z[g,kj] for one part of Z (sorted W)
! z_bhh: F[g,ki] += Z[g,kj] B^Q[kj,ki]
!######################################################################
  subroutine bhp_z(z, Sy, GG, q, W, am)
    type(phset_t), intent(in) :: z
    integer(is), intent(in)   :: Sy, GG, q
    real(dp), intent(inout)   :: W(nocca,nocca)
    logical, intent(inout)    :: am(8,8)
    integer(is)               :: kj, g, ki
    do kj = 1, nir
       g = smul(kj, Sy)
       ki = smul(g, GG)
       if (nhi(kj) == 0 .or. npi(g) == 0 .or. nhi(ki) == 0) cycle
       call dgemm('T','N', nhi(ki), nhi(kj), npi(g), 1.0_dp, bph(GG)%B(oph(ki,GG)+1,q), npi(g), &
            z%z(zpos(z,Sy,kj)+1), npi(g), 1.0_dp, W(h0(ki)+1,h0(kj)+1), nocca)
       am(ki,kj) = .true.
    enddo
  end subroutine bhp_z

  subroutine z_bhh(z, Sy, GG, q, F, af)
    type(phset_t), intent(in) :: z
    integer(is), intent(in)   :: Sy, GG, q
    real(dp), intent(inout)   :: F(nvirb,nocca)
    logical, intent(inout)    :: af(8,8)
    integer(is)               :: kj, g, ki
    do kj = 1, nir
       g = smul(kj, Sy)
       ki = smul(kj, GG)
       if (nhi(kj) == 0 .or. npi(g) == 0 .or. nhi(ki) == 0) cycle
       call dgemm('N','N', npi(g), nhi(ki), nhi(kj), 1.0_dp, z%z(zpos(z,Sy,kj)+1), npi(g), &
            bhh(GG)%B(ohh(ki,GG)+1,q), nhi(kj), 1.0_dp, F(p0(g)+1,h0(ki)+1), nvirb)
       af(g,ki) = .true.
    enddo
  end subroutine z_bhh

!######################################################################
! add_metric: g(Q,Q') += sum_HH B^Q Ghh^Q' + sum_HP B^Q Fhp^Q'. The
! arrays are collected in the layout of bhh, bph for up to 24 functions
! Q' at a time; irreps G without a non-zero element are left out
!######################################################################
  subroutine add_metric(Ghh, g, Fhp)

    real(dp), intent(in)           :: Ghh(nocca,nocca,naux)
    real(dp), intent(inout)        :: g(naux,naux)
    real(dp), intent(in), optional :: Fhp(nocca,nvirb,naux)

    integer(is), parameter :: nb = 24
    real(dp), allocatable  :: c(:,:)
    integer(is)            :: l0, l1, l, GG, h, k, j, i, a, o, mr

    mr = max(maxval(nhh(1:nir)), maxval(nph(1:nir)), 1_is)
    !$omp parallel private(c, l0, l1, l, GG, h, k, j, i, a, o)
    call blas_sequential()
    allocate(c(mr,nb))
    !$omp do schedule(dynamic,1)
    do l0 = 1, naux, nb
       l1 = min(l0 + nb - 1, naux)
       do GG = 1, nir
          if (nqi(GG) == 0) cycle
          if (nhh(GG) > 0) then
             do l = l0, l1
                do h = 1, nir
                   k = smul(h, GG)
                   do j = 1, nhi(h)
                      o = ohh(h,GG) + (j-1)*nhi(k)
                      do i = 1, nhi(k)
                         c(o+i,l-l0+1) = Ghh(hs(h0(k)+i),hs(h0(h)+j),l)
                      enddo
                   enddo
                enddo
             enddo
             if (any(c(1:nhh(GG),1:l1-l0+1) /= 0.0_dp)) call dgemm('T','N', nqi(GG), l1-l0+1, nhh(GG), 1.0_dp, &
                  bhh(GG)%B, nhh(GG), c, mr, 1.0_dp, g(q0(GG)+1,l0), naux)
          endif
          if (.not. present(Fhp) .or. nph(GG) == 0) cycle
          do l = l0, l1
             do h = 1, nir
                k = smul(h, GG)
                do a = 1, npi(k)
                   o = oph(h,GG) + a
                   do j = 1, nhi(h)
                      c(o+(j-1)*npi(k),l-l0+1) = Fhp(hs(h0(h)+j),ps(p0(k)+a),l)
                   enddo
                enddo
             enddo
          enddo
          if (any(c(1:nph(GG),1:l1-l0+1) /= 0.0_dp)) call dgemm('T','N', nqi(GG), l1-l0+1, nph(GG), 1.0_dp, &
               bph(GG)%B, nph(GG), c, mr, 1.0_dp, g(q0(GG)+1,l0), naux)
       enddo
    enddo
    !$omp end do
    deallocate(c)
    call blas_restore()
    !$omp end parallel

  end subroutine add_metric

!######################################################################
! sg_reffam: families of the reference two-electron energy (grad_reffam)
!######################################################################
  subroutine sg_reffam(cx, dq, occH, Ghh, g)

    real(dp), intent(in)  :: cx, dq(naux), occH(nocca)
    real(dp), intent(out) :: Ghh(nocca,nocca,naux), g(naux,naux)
    integer(is)           :: l, i

    call sg_booq(Ghh)
    !$omp parallel do private(l, i) schedule(static)
    do l = 1, naux
       Ghh(1:nC,1:nC,l) = 2.0_dp*Ghh(1:nC,1:nC,l)
       Ghh(:,:,l) = -0.5_dp*cx*Ghh(:,:,l)
       do i = 1, nocca
          Ghh(i,i,l) = Ghh(i,i,l) + 0.5_dp*dq(l)*occH(i)
       enddo
       g(:,l) = 0.0_dp
    enddo
    !$omp end parallel do
    call add_metric(Ghh, g)

  end subroutine sg_reffam

!######################################################################
! sg_bvec: out(Q,t,v) = sum_{q in cls} B^Q_tq U(q,v), cls = 1 doubly
! occupied, 2 virtual orbitals (grad_bvec)
!######################################################################
  subroutine sg_bvec(nvu, cls, ncl, U, out)

    integer(is), intent(in) :: nvu, cls, ncl
    real(dp), intent(in)    :: U(ncl,nvu)
    real(dp), intent(out)   :: out(naux,nmo,nvu)

    real(dp), allocatable :: Us(:,:), Oh(:,:), Op(:,:)
    logical               :: act(8)
    integer(is)           :: l, q, GG, h, k, v, i

    call class_sort(nvu, cls, ncl, U, Us, act)
    out = 0.0_dp
    !$omp parallel private(Oh, Op, l, q, GG, h, k, v, i)
    call blas_sequential()
    allocate(Oh(nocca,nvu), Op(nvirb,nvu))
    !$omp do schedule(static)
    do l = 1, naux
       GG = qirr(l)
       q = l - q0(GG)
       Oh = 0.0_dp; Op = 0.0_dp
       do h = 1, nir
          if (.not. act(h)) cycle
          k = smul(h, GG)
          call block_times(cls, GG, q, h, k, nvu, Us, Oh, Op)
       enddo
       do v = 1, nvu
          do i = 1, nocca
             out(l,Hmap(hs(i)),v) = Oh(i,v)
          enddo
          do i = 1, nvirb
             if (ps(i) > 2) out(l,Pmap(ps(i)),v) = Op(i,v)
          enddo
       enddo
    enddo
    !$omp end do
    deallocate(Oh, Op)
    call blas_restore()
    !$omp end parallel
    deallocate(Us)

  end subroutine sg_bvec

!######################################################################
! class_sort: vectors on the doubly occupied (cls = 1) or virtual (2)
! orbitals in the sorted order of all holes / particles
!######################################################################
  subroutine class_sort(nvu, cls, ncl, U, Us, act)

    integer(is), intent(in)            :: nvu, cls, ncl
    real(dp), intent(in)               :: U(ncl,nvu)
    real(dp), allocatable, intent(out) :: Us(:,:)
    logical, intent(out)               :: act(8)
    integer(is)                        :: k, g

    act = .false.
    if (cls == 1) then
       allocate(Us(nocca,nvu))
       Us = 0.0_dp
       do k = 1, nocca
          if (hs(k) <= nC) Us(k,:) = U(hs(k),:)
       enddo
       do g = 1, nir
          act(g) = any(Us(h0(g)+1:h0(g)+nhi(g),:) /= 0.0_dp)
       enddo
    else
       allocate(Us(nvirb,nvu))
       Us = 0.0_dp
       do k = 1, nvirb
          if (ps(k) > 2) Us(k,:) = U(ps(k)-2,:)
       enddo
       do g = 1, nir
          act(g) = any(Us(p0(g)+1:p0(g)+npi(g),:) /= 0.0_dp)
       enddo
    endif

  end subroutine class_sort

!######################################################################
! block_times: Oh += B^Q[holes k, h] Us[h], Op += B^Q[particles k, h]
! Us[h], h: holes (cls = 1) or particles (cls = 2) of the irrep h
!######################################################################
  subroutine block_times(cls, GG, q, h, k, nvu, Us, Oh, Op)

    integer(is), intent(in) :: cls, GG, q, h, k, nvu
    real(dp), intent(in)    :: Us(:,:)
    real(dp), intent(inout) :: Oh(nocca,nvu), Op(nvirb,nvu)

    if (cls == 1) then
       if (nhi(k) > 0) call dgemm('N','N', nhi(k), nvu, nhi(h), 1.0_dp, bhh(GG)%B(ohh(h,GG)+1,q), nhi(k), &
            Us(h0(h)+1,1), nocca, 1.0_dp, Oh(h0(k)+1,1), nocca)
       if (npi(k) > 0) call dgemm('N','N', npi(k), nvu, nhi(h), 1.0_dp, bph(GG)%B(oph(h,GG)+1,q), npi(k), &
            Us(h0(h)+1,1), nocca, 1.0_dp, Op(p0(k)+1,1), nvirb)
    else
       if (nhi(k) > 0) call dgemm('T','N', nhi(k), nvu, npi(h), 1.0_dp, bph(GG)%B(oph(k,GG)+1,q), npi(h), &
            Us(p0(h)+1,1), nvirb, 1.0_dp, Oh(h0(k)+1,1), nocca)
       if (npi(k) == 0) return
       if (k >= h) then
          call dgemm('N','N', npi(k), nvu, npi(h), 1.0_dp, bpp(GG)%B(opp(h,GG)+1,q), npi(k), &
               Us(p0(h)+1,1), nvirb, 1.0_dp, Op(p0(k)+1,1), nvirb)
       else
          call dgemm('T','N', npi(k), nvu, npi(h), 1.0_dp, bpp(GG)%B(opp(k,GG)+1,q), npi(h), &
               Us(p0(h)+1,1), nvirb, 1.0_dp, Op(p0(k)+1,1), nvirb)
       endif
    endif

  end subroutine block_times

!######################################################################
! sg_bdot: out(t,w) = sum_Q sum_{s in cls} B^Q_ts W(s,Q,w) (grad_bdot)
!######################################################################
  subroutine sg_bdot(nw, cls, ncl, W, out)

    integer(is), intent(in) :: nw, cls, ncl
    real(dp), intent(in)    :: W(ncl,naux,nw)
    real(dp), intent(out)   :: out(nmo,nw)

    real(dp), allocatable :: Us(:,:), Oh(:,:), Op(:,:), Sh(:,:), Sp(:,:)
    logical               :: act(8)
    integer(is)           :: l, q, GG, h, i

    allocate(Sh(nocca,nw), Sp(nvirb,nw))
    Sh = 0.0_dp; Sp = 0.0_dp
    !$omp parallel private(Us, Oh, Op, act, l, q, GG, h)
    call blas_sequential()
    allocate(Oh(nocca,nw), Op(nvirb,nw))
    Oh = 0.0_dp; Op = 0.0_dp
    !$omp do schedule(static)
    do l = 1, naux
       GG = qirr(l)
       q = l - q0(GG)
       call class_sort(nw, cls, ncl, W(:,l,:), Us, act)
       do h = 1, nir
          if (act(h)) call block_times(cls, GG, q, h, smul(h, GG), nw, Us, Oh, Op)
       enddo
       deallocate(Us)
    enddo
    !$omp end do
    !$omp critical
    Sh = Sh + Oh
    Sp = Sp + Op
    !$omp end critical
    deallocate(Oh, Op)
    call blas_restore()
    !$omp end parallel
    out = 0.0_dp
    do i = 1, nocca
       out(Hmap(hs(i)),:) = Sh(i,:)
    enddo
    do i = 1, nvirb
       if (ps(i) > 2) out(Pmap(ps(i)),:) = Sp(i,:)
    enddo
    deallocate(Sh, Sp)

  end subroutine sg_bdot

!######################################################################
! sg_rotate: B = A L^-1 over the last index, (P|Q) = L L^T with
! L = U diag(L_G): families in the symmetry-adapted auxiliary basis
! (irrep by irrep) -> auxiliary functions, B = (A diag(L_G^-1)) U^T.
!   LG       the triangular factors L_G, one full square after the other
!   idx, cf  the symmetry-adapted function of every irrep that contains
!            an auxiliary function (0: none) and the coefficient
! A task is a range of rows; its copy (at most 1 MB) stays in the
! second-level cache for the solves and the sums over the irreps.
!######################################################################
  subroutine sg_rotate(n, nq, nso, LG, idx, cf, A, B)

    integer(is), intent(in) :: n, nq, nso(8), idx(nq,8)
    real(dp), intent(in)    :: LG(*), cf(nq,8), A(n,nq)
    real(dp), intent(out)   :: B(n,nq)
    integer(is), parameter  :: nb = 128
    real(dp), allocatable   :: W(:,:)
    integer(is)             :: i0, m, g, q, k, off(8), pos(8)

    off(1) = 0
    pos(1) = 1
    do g = 2, 8
       off(g) = off(g-1) + nso(g-1)
       pos(g) = pos(g-1) + nso(g-1)**2
    enddo

    !$omp parallel private(W, i0, m, g, q, k)
    call blas_sequential()
    allocate(W(nb,nq))
    !$omp do schedule(static)
    do i0 = 1, n, nb
       m = min(nb, n-i0+1)
       do q = 1, nq
          W(1:m,q) = A(i0:i0+m-1,q)
       enddo
       do g = 1, 8
          if (nso(g) > 0) call dtrsm('R', 'L', 'N', 'N', m, nso(g), 1.0_dp, LG(pos(g)), nso(g), &
               W(1,off(g)+1), nb)
       enddo
       do q = 1, nq
          B(i0:i0+m-1,q) = 0.0_dp
          do g = 1, 8
             if (idx(q,g) == 0) cycle
             k = off(g) + idx(q,g)
             B(i0:i0+m-1,q) = B(i0:i0+m-1,q) + cf(q,g)*W(1:m,k)
          enddo
       enddo
    enddo
    !$omp end do
    deallocate(W)
    call blas_restore()
    !$omp end parallel

  end subroutine sg_rotate

end module mrsf_sgrad
