!**********************************************************************
! mrsf_cv: CV-MRSF-TDDFT, the response matrix with all excitations
! C -> V that a triplet reference gives (Lashkaripour, Choi 2026, in the
! form that is invariant under rotations within C, V and {O1,O2})
!
!   A = W o { Fbar + c [two-electron CI part - mean field] } + dv terms
!   Fbar = (Fa+Fb)/2,   dv = Fa - Fb + c K_O,   K_O = sum_x (p O_x|O_x q)
!   W = 1/sqrt2 between the pair states (O -> O) and all others, else 1
!
! Vector [x | y_G y_D y_S y_T]: x the MRSF slots, y_m(a,i) the excitation
! i -> a on top of
!   G = O1 -> O2 slot, D = O2 -> O1 slot, S = [O1O1 - O2O2]/sqrt2 pair
!   state (singlets: i -> a singlet, triplets: i -> a triplet coupled),
!   T = triplet pair state (singlets: i -> a triplet, triplets: singlet)
! Triplets have a fifth set U, T with i -> a triplet: it is the C -> V
! part of x. For singlets the C -> V part of x is masked.
!
! Every set is embedded with its x partners in one matrix on P x H:
!   Z_m(a,i)     = y_m(a,i)
!   Z_m(O_x,i)   = sum_s ta(x,s,m) x(O_s,i)
!   Z_m(a,O_x)   = sum_s tb(x,s,m) x(a,O_s)
!   Z_m(O_x,O_y) = 1/sqrt2 sum_p to(x,y,p,m) x_p      (p = OO, G, D)
! In short Z_m = E_m(x) + y_m. The couplings of y_m with x and with
! itself are then
!   sigma(y_m) = {c [2 theta_m J - K] Z_m}(V,C) + small terms
!   sigma(x)   = E_m^T {c [2 theta_m J - K] y_m} + small terms.
! One exchange product K[Z_m] per set serves both: K[E_m(x)], needed on
! the SOMO rows and columns only, is subtracted by a small product
! (somo_exchange). Small terms: integrals with two or three SOMOs,
!   x - y_m:   P(a,s,m), Q(i,s,m), FpVC   (Fock elements and (xy|za), (xy|zi))
!   y_m - y_n: Mv(a,b) delta_ij + delta_ab Mc(i,j)
! The x - x block is that of MRSF-TDDFT. The XC functional enters through
! Fa and Fb only.
!**********************************************************************
module mrsf_cv

  use mrsf_constants
  use mrsf_global
  use mrsf_io
  use mrsf_space
  use mrsf_kernels
  use mrsf_sblocks, only: sb_ready, sb_hh, sb_ph, sb_j_hh, sb_jq_ph, sb_j_ph, phset_t, &
       ph_pack, ph_add

  implicit none

  integer(is), parameter :: sG = 1, sD = 2, sS = 3, sT = 4, sU = 5, mset = 5
  ! index of a pair of SOMOs in the arrays with (11, 22, 12)
  integer(is), parameter :: ixy(2,2) = reshape((/ 1, 3, 3, 2 /), (/ 2, 2 /))

  ! coupling tables of one manifold (cv_tables)
  integer(is) :: nk = 0                        ! sets, with U
  integer(is) :: npr = 0                       ! pair slots: 3 (OO, G, D) or 1 (OO)
  integer(is) :: mt0 = 0, mt1 = -1             ! sets with theta = 1
  real(dp)    :: ta(2,2,mset), tb(2,2,mset), to(2,2,3,mset), tfp(3,mset)
  real(dp)    :: wco(3,2,2,mset), wov(3,2,2,mset)
  real(dp)    :: tvj(3,mset,mset), tvk(2,2,mset,mset), tck(2,2,mset,mset)

  ! integrals over the SOMOs and matrices of the small terms; the virtual
  ! and core orbitals of P, Q, FpVC, Mv and Mc are sorted by irrep
  logical                  :: cv_ready = .false.
  integer(is)              :: cv_nload = -1, cv_mult = 0
  real(dp), allocatable    :: Bxx(:,:)         ! (naux,3)           B^Q_{O_x O_y}
  real(dp), allocatable    :: Jvv(:,:,:)       ! (nV,nV,3)          (ab|O_x O_y)
  real(dp), allocatable    :: Jhh(:,:,:)       ! (nocca,nocca,3)    (ij|O_x O_y)
  real(dp), allocatable    :: Khv(:,:,:,:)     ! (nocca,nV,2,2)     (i O_y|O_x b), indices i,b,y,x
  integer(is), allocatable :: vs(:), cs(:)     ! sorted position -> V, C index
  integer(is)              :: vo(0:63), vn(0:63), co(0:63), cn(0:63)
  real(dp), allocatable    :: P(:,:,:)         ! (nV,2,nk)
  real(dp), allocatable    :: Q(:,:,:)         ! (nC,2,nk)
  real(dp), allocatable    :: FpVC(:,:)        ! (nV,nC)
  integer(is)              :: npair = 0
  integer(is)              :: pm(15), pn(15)   ! pairs of sets m <= n
  logical                  :: pmat(15)         ! Mv, Mc not zero
  real(dp), allocatable    :: Mv(:,:,:), Mc(:,:,:)
  real(dp)                 :: epair(mset,mset)

contains

!######################################################################
! cv_free
!######################################################################
  subroutine cv_free()

    if (allocated(Bxx)) deallocate(Bxx, Jvv, Jhh, Khv)
    if (allocated(P)) deallocate(vs, cs, P, Q, FpVC, Mv, Mc)
    cv_ready = .false.
    cv_nload = -1
    cv_mult  = 0

  end subroutine cv_free

!######################################################################
! cv_tables: coupling coefficients of one manifold
!######################################################################
  subroutine cv_tables(mult)

    integer(is), intent(in) :: mult
    real(dp), parameter     :: h2 = sqrt(0.5_dp), q2 = sqrt(0.125_dp), t2 = 3.0_dp*q2
    real(dp), parameter     :: r2 = sqrt(2.0_dp), s3 = sqrt(3.0_dp), s32 = sqrt(1.5_dp)
    real(dp)                :: f, g, e(2,2), d(2,2)
    integer(is)             :: m

    f = merge(1.0_dp, -1.0_dp, mult == 1)
    e = reshape((/ 1.0_dp, 0.0_dp, 0.0_dp,  1.0_dp /), (/ 2, 2 /))
    d = reshape((/ 1.0_dp, 0.0_dp, 0.0_dp, -1.0_dp /), (/ 2, 2 /))
    nk  = merge(4, 5, mult == 1)
    npr  = merge(3, 1, mult == 1)
    mt0 = merge(sG, sT, mult == 1)
    mt1 = merge(sS, sT, mult == 1)

    ! embedding of the C -> O and O -> V slots
    ta = 0.0_dp; tb = 0.0_dp
    ta(2,1,sG) = -1.0_dp
    tb(1,2,sG) = f
    ta(1,2,sD) = -1.0_dp
    tb(2,1,sD) = f
    ta(:,:,sS) = -h2*d
    tb(:,:,sS) = f*h2*d
    ta(:,:,sT) = merge(s32, -h2, mult == 1)*e
    tb(:,:,sT) = merge(s32,  h2, mult == 1)*e
    ta(:,:,sU) = e
    tb(:,:,sU) = e

    ! three-SOMO integrals (xy|z a) and (xy|z i), index (xy,z,s,m)
    wco = 0.0_dp; wov = 0.0_dp
    wco(3,1,1,sG) =  0.5_dp; wco(1,2,1,sG) = -1.0_dp; wco(2,2,1,sG) =  0.5_dp
    wco(3,2,2,sG) = -1.0_dp
    wco(3,1,1,sD) = -1.0_dp
    wco(1,1,2,sD) =  0.5_dp; wco(2,1,2,sD) = -1.0_dp; wco(3,2,2,sD) =  0.5_dp
    wco(1,1,1,sS) = -q2;     wco(3,2,1,sS) =  t2
    wco(3,1,2,sS) = -t2;     wco(2,2,2,sS) =  q2
    wov(3,1,1,sG) =  f
    wov(1,1,2,sG) = -0.5_dp*f; wov(2,1,2,sG) = f; wov(3,2,2,sG) = -0.5_dp*f
    wov(3,1,1,sD) = -0.5_dp*f; wov(1,2,1,sD) = f; wov(2,2,1,sD) = -0.5_dp*f
    wov(3,2,2,sD) =  f
    wov(1,1,1,sS) =  q2*f;   wov(3,2,1,sS) = -t2*f
    wov(3,1,2,sS) =  t2*f;   wov(2,2,2,sS) = -q2*f
    do m = sT, sU
       g = merge(1.0_dp, merge(s32, -h2, mult == 1), m == sU)
       wco(1,1,1,m) = 0.5_dp*g; wco(3,2,1,m) = 0.5_dp*g
       wco(3,1,2,m) = 0.5_dp*g; wco(2,2,2,m) = 0.5_dp*g
       g = merge(1.0_dp, merge(s32, h2, mult == 1), m == sU)
       wov(1,1,1,m) = 0.5_dp*g; wov(3,2,1,m) = 0.5_dp*g
       wov(3,1,2,m) = 0.5_dp*g; wov(2,2,2,m) = 0.5_dp*g
    enddo

    ! pair slots
    to = 0.0_dp; tfp = 0.0_dp
    if (mult == 1) then
       to(2,1,1,sG) = -1.0_dp
       to(:,:,2,sG) =  h2*d
       to(1,2,1,sD) =  1.0_dp
       to(:,:,3,sD) = -h2*d
       to(1,2,2,sS) = -1.0_dp
       to(2,1,3,sS) =  1.0_dp
       to(:,:,1,sT) =  s32*d
       to(1,2,2,sT) =  s3
       to(2,1,3,sT) =  s3
       tfp(2,sG) = r2
       tfp(3,sD) = r2
       tfp(1,sS) = r2
    else
       to(2,1,1,sG) = -1.0_dp
       to(1,2,1,sD) = -1.0_dp
       to(:,:,1,sS) = -h2*d
       to(:,:,1,sU) =  e
       tfp(1,sT) = r2
    endif

    ! couplings between the sets: (ab|xy) and (aO_x|bO_y); the integrals
    ! (ij|xy) have the coefficients -tvj
    tvj = 0.0_dp; tvk = 0.0_dp; tck = 0.0_dp
    call put(sG, sG, (/ 1.0_dp, -1.0_dp, 0.0_dp /), -0.5_dp*d,  0.5_dp*d)
    call put(sD, sD, (/ -1.0_dp, 1.0_dp, 0.0_dp /),  0.5_dp*d, -0.5_dp*d)
    call put(sG, sS, (/ 0.0_dp, 0.0_dp, -r2 /),  h2*unit(2,1), -h2*unit(1,2))
    call put(sD, sS, (/ 0.0_dp, 0.0_dp,  r2 /), -h2*unit(1,2),  h2*unit(2,1))
    if (mult == 1) then
       call put(sG, sT, (/ 0.0_dp, 0.0_dp, 0.0_dp /), -s32*unit(2,1), s32*unit(1,2))
       call put(sD, sT, (/ 0.0_dp, 0.0_dp, 0.0_dp /), -s32*unit(1,2), s32*unit(2,1))
       call put(sS, sT, (/ 0.0_dp, 0.0_dp, 0.0_dp /), -s32*h2*d, s32*h2*d)
       call put(sT, sT, (/ 0.0_dp, 0.0_dp, 0.0_dp /), e, e)
    else
       call put(sG, sT, (/ 0.0_dp, 0.0_dp, 0.0_dp /),  h2*unit(2,1), -h2*unit(1,2))
       call put(sD, sT, (/ 0.0_dp, 0.0_dp, 0.0_dp /),  h2*unit(1,2), -h2*unit(2,1))
       call put(sS, sT, (/ 0.0_dp, 0.0_dp, 0.0_dp /),  0.5_dp*d, -0.5_dp*d)
       call put(sG, sU, (/ 0.0_dp, 0.0_dp, 0.0_dp /), -unit(2,1), -unit(1,2))
       call put(sD, sU, (/ 0.0_dp, 0.0_dp, 0.0_dp /), -unit(1,2), -unit(2,1))
       call put(sS, sU, (/ 0.0_dp, 0.0_dp, 0.0_dp /), -h2*d, -h2*d)
       call put(sT, sU, (/ 0.0_dp, 0.0_dp, 0.0_dp /), -h2*e, h2*e)
       call put(sU, sU, (/ 0.0_dp, 0.0_dp, 0.0_dp /), 0.5_dp*e, 0.5_dp*e)
    endif

  contains

    pure function unit(i, j) result(u)
      integer(is), intent(in) :: i, j
      real(dp)                :: u(2,2)
      u = 0.0_dp
      u(i,j) = 1.0_dp
    end function unit

    subroutine put(m, n, vj, vk, ck)
      integer(is), intent(in) :: m, n
      real(dp), intent(in)    :: vj(3), vk(2,2), ck(2,2)
      tvj(:,m,n) = vj;   tvj(:,n,m) = vj
      tvk(:,:,m,n) = vk; tvk(:,:,n,m) = transpose(vk)
      tck(:,:,m,n) = ck; tck(:,:,n,m) = transpose(ck)
    end subroutine put

  end subroutine cv_tables

!######################################################################
! cv_setup: integrals over the SOMOs (once per integral load) and the
! matrices of the small terms for one manifold
!######################################################################
  subroutine cv_setup(mult)

    integer(is), intent(in) :: mult

    if (nset /= 4) call mrsf_error('cv_setup: no CV-MRSF session')
    if (.not. allocated(FbarMO)) call mrsf_error('cv_setup: Fock matrices missing')
    if (cv_ready .and. cv_nload == nload .and. cv_mult == mult) return
    if (cv_nload /= nload) then
       call cv_free()
       call somo_integrals()
       cv_nload = nload
    endif
    call cv_tables(mult)
    call small_terms()
    cv_mult  = mult
    cv_ready = .true.

  end subroutine cv_setup

  subroutine somo_integrals()

    real(dp), allocatable :: J(:,:,:)
    integer(is)           :: x, y, blk, Q0, nql, i

    allocate(Bxx(naux,3), Jvv(nV,nV,3), Jhh(nocca,nocca,3), Khv(nocca,nV,2,2))
    if (sb_ready) then
       do y = 1, 2
          do x = 1, y
             call sb_hh(nC+x, nC+y, Bxx(1,ixy(x,y)))
          enddo
       enddo
       call sb_j_hh(3_is, Bxx, Jhh)
    else
       do blk = 1, nblk
          Q0  = (blk-1)*nQ
          nql = min(nQ, naux-Q0)
          do y = 1, 2
             do x = 1, y
                Bxx(Q0+1:Q0+nql,ixy(x,y)) = Boo(1:nql,nC+x,nC+y,blk)
             enddo
          enddo
       enddo
       Jhh = 0.0_dp
       do blk = 1, nblk
          Q0  = (blk-1)*nQ
          nql = min(nQ, naux-Q0)
          call dgemm('T','N', nocca*nocca, 3, nql, 1.0_dp, Boo(1,1,1,blk), nQ, Bxx(Q0+1,1), naux, &
               1.0_dp, Jhh, nocca*nocca)
       enddo
    endif
    allocate(J(nvirb,nvirb,3))
    call coulomb_pp(3_is, Bxx, J)
    Jvv = J(3:nvirb,3:nvirb,:)
    deallocate(J)
    do x = 1, 2
       do y = 1, 2
          Khv(1:nC,:,y,x) = Np(1:nC,1:nV,y,x)
          do i = 1, 2
             call dgemv('T', naux, nV, 1.0_dp, Bvo(1,1,x), naux, Bxx(1,ixy(i,y)), 1, 0.0_dp, &
                  Khv(nC+i,1,y,x), nocca)
          enddo
       enddo
    enddo

  end subroutine somo_integrals

  subroutine small_terms()

    integer(is)           :: x, y, z, s, k, m, n, a, b, i, j, g, ip
    real(dp)              :: oo4(3,3), ooc(3), c, d, e0, e1
    real(dp), allocatable :: Fvo(:,:), Fco(:,:)

    if (allocated(P)) deallocate(vs, cs, P, Q, FpVC, Mv, Mc)
    allocate(vs(nV), cs(nC), P(nV,2,nk), Q(nC,2,nk), FpVC(nV,nC))
    c = chf

    ! orbitals sorted by irrep
    vo = 0; vn = 0; co = 0; cn = 0
    k = 0
    do g = 0, 63
       vo(g) = k
       do a = 1, nV
          if (mosym(Pmap(2+a)) /= g) cycle
          k = k + 1
          vs(k) = a
       enddo
       vn(g) = k - vo(g)
    enddo
    if (k /= nV) call mrsf_error('cv_setup: irrep ids out of range')
    k = 0
    do g = 0, 63
       co(g) = k
       do i = 1, nC
          if (mosym(Hmap(i)) /= g) cycle
          k = k + 1
          cs(k) = i
       enddo
       cn(g) = k - co(g)
    enddo

    ! Fock elements Fb - c K_O/2 (V-O, V-C) and Fa + c K_O/2 (C-O); both
    ! are Fbar -+ dv/2
    allocate(Fvo(nV,2), Fco(nC,2))
    do x = 1, 2
       do a = 1, nV
          Fvo(a,x) = FbPP(2+a,x) - 0.5_dp*c*(Khv(nC+1,a,x,1) + Khv(nC+2,a,x,2))
       enddo
       do i = 1, nC
          Fco(i,x) = FaHH(i,nC+x)
          do y = 1, 2
             Fco(i,x) = Fco(i,x) + 0.5_dp*c*dot_product(Bco(:,i,y), Bxx(:,ixy(x,y)))
          enddo
       enddo
    enddo
    do j = 1, nC
       i = cs(j)
       do b = 1, nV
          a = vs(b)
          FpVC(b,j) = FbetaVC(a,i) - 0.5_dp*c*(Np(i,a,1,1) + Np(i,a,2,2))
       enddo
    enddo

    ! x - y: vectors P (C -> O slots) and Q (O -> V slots)
    P = 0.0_dp; Q = 0.0_dp
    do m = 1, nk
       do s = 1, 2
          do b = 1, nV
             a = vs(b)
             do x = 1, 2
                P(b,s,m) = P(b,s,m) + ta(x,s,m)*Fvo(a,x)
             enddo
             ! (xy|z a) = Khv(x,a,y,z)
             do z = 1, 2
                P(b,s,m) = P(b,s,m) + c*(wco(1,z,s,m)*Khv(nC+1,a,1,z) + wco(2,z,s,m)*Khv(nC+2,a,2,z) &
                     + wco(3,z,s,m)*Khv(nC+1,a,2,z))
             enddo
          enddo
       enddo
    enddo
    do j = 1, nC
       i = cs(j)
       do z = 1, 2
          do k = 1, 3
             ooc(k) = dot_product(Bxx(:,k), Bco(:,i,z))
          enddo
          do m = 1, nk
             do s = 1, 2
                Q(j,s,m) = Q(j,s,m) - tb(z,s,m)*Fco(i,z) + c*dot_product(wov(:,z,s,m), ooc)
             enddo
          enddo
       enddo
    enddo

    ! pair energies relative to the triplet
    call dgemm('T','N', 3, 3, naux, 1.0_dp, Bxx, naux, Bxx, naux, 0.0_dp, oo4, 3)
    epair = 0.0_dp
    d  = FbarMO(iO1,iO1) - FbarMO(iO2,iO2)
    e0 = c*(0.5_dp*(oo4(1,1) + oo4(2,2)) - oo4(1,2) + oo4(3,3))
    e1 = c*isqrt2*(oo4(2,3) - oo4(1,3))
    epair(sG,sG) =  d + e0
    epair(sD,sD) = -d + e0
    epair(sS,sS) = 2.0_dp*c*oo4(3,3)
    epair(sG,sD) = -c*oo4(3,3)
    epair(sG,sS) = -sqrt(2.0_dp)*FbarMO(iO1,iO2) + e1
    epair(sD,sS) =  sqrt(2.0_dp)*FbarMO(iO1,iO2) + e1
    epair(sD,sG) = epair(sG,sD)
    epair(sS,sG) = epair(sG,sS)
    epair(sS,sD) = epair(sD,sS)

    ! y - y: Mv with the pair energies on its diagonal, and Mc
    npair = 0
    do n = 1, nk
       do m = 1, n
          npair = npair + 1
          pm(npair) = m; pn(npair) = n
          pmat(npair) = m == n .or. any(tvj(:,m,n) /= 0.0_dp) .or. any(tvk(:,:,m,n) /= 0.0_dp) &
               .or. any(tck(:,:,m,n) /= 0.0_dp)
       enddo
    enddo
    allocate(Mv(nV,nV,npair), Mc(nC,nC,npair))
    !$omp parallel do private(ip, m, n, a, b, i, j, x, y, k) schedule(dynamic,1)
    do ip = 1, npair
       if (.not. pmat(ip)) cycle
       m = pm(ip); n = pn(ip)
       Mv(:,:,ip) = 0.0_dp; Mc(:,:,ip) = 0.0_dp
       do k = 1, 3
          if (tvj(k,m,n) == 0.0_dp) cycle
          do b = 1, nV
             Mv(:,b,ip) = Mv(:,b,ip) + c*tvj(k,m,n)*Jvv(vs,vs(b),k)
          enddo
          do j = 1, nC
             Mc(:,j,ip) = Mc(:,j,ip) - c*tvj(k,m,n)*Jhh(cs,cs(j),k)
          enddo
       enddo
       do y = 1, 2
          do x = 1, 2
             if (tvk(x,y,m,n) /= 0.0_dp) then
                do b = 1, nV
                   Mv(:,b,ip) = Mv(:,b,ip) + c*tvk(x,y,m,n)*Mp(vs,vs(b),x,y)
                enddo
             endif
             if (tck(x,y,m,n) /= 0.0_dp) then
                do j = 1, nC
                   Mc(:,j,ip) = Mc(:,j,ip) + c*tck(x,y,m,n)*Gp(cs,cs(j),x,y)
                enddo
             endif
          enddo
       enddo
       if (m == n) then
          do b = 1, nV
             do a = 1, nV
                Mv(a,b,ip) = Mv(a,b,ip) + FbarMO(Pmap(2+vs(a)),Pmap(2+vs(b)))
             enddo
          enddo
          do j = 1, nC
             do i = 1, nC
                Mc(i,j,ip) = Mc(i,j,ip) - FbarMO(Hmap(cs(i)),Hmap(cs(j)))
             enddo
          enddo
       endif
       do a = 1, nV
          Mv(a,a,ip) = Mv(a,a,ip) + epair(m,n)
       enddo
    enddo
    !$omp end parallel do
    deallocate(Fvo, Fco)

  end subroutine small_terms

!######################################################################
! set_columns: first column - 1 of set m in a vector
!######################################################################
  pure function set_col0(m) result(j0)
    integer(is), intent(in) :: m
    integer(is)             :: j0
    j0 = merge(0, nocca + (m-1)*nC, m == sU)
  end function set_col0

!######################################################################
! cv_sigma: A X except for the spin-pairing terms within x, which are
! the same as in MRSF-TDDFT; X(nvirb,ncol,nvec) without elements in the
! masked slots; irrep >= 0: all vectors belong to this irrep
!######################################################################
  subroutine cv_sigma(nvec, mult, irrep, X, S)

    integer(is), intent(in) :: nvec, mult, irrep
    real(dp), intent(in)    :: X(nvirb,ncol,nvec)
    real(dp), intent(out)   :: S(nvirb,ncol,nvec)

    real(dp), allocatable :: Z(:,:,:,:), R(:,:,:,:), xp(:,:)
    integer(is)           :: m, v, i, j0

    call cv_setup(mult)
    allocate(xp(3,nvec), Z(nvirb,nocca,nvec,nk), R(nvirb,nocca,nvec,nk))
    do v = 1, nvec
       xp(1,v) = X(1,nC+1,v)
       xp(2,v) = merge(X(1,nC+2,v), 0.0_dp, mult == 1)
       xp(3,v) = merge(X(2,nC+1,v), 0.0_dp, mult == 1)
    enddo

    ! the sets with their x partners
    !$omp parallel do collapse(2) private(m, v, i, j0) schedule(static)
    do m = 1, nk
       do v = 1, nvec
          call embed(m, X(1,1,v), xp(1,v), Z(1,1,v,m))
          j0 = set_col0(m)
          do i = 1, nC
             Z(3:nvirb,i,v,m) = X(3:nvirb,j0+i,v)
          enddo
          R(:,:,v,m) = 0.0_dp
       enddo
    enddo
    !$omp end parallel do

    call xx_block(nvec, mult, X, xp, S)
    call exchange_add(nvec*nk, -chf, Z, R)
    call subtract_xx(nvec, Z, R)
    call coulomb_sets(nvec, Z, R)
    call fold_sets(nvec, R, S)
    call small_products(nvec, irrep, X, xp, Z, R, S)
    deallocate(Z, R, xp)

  end subroutine cv_sigma

!######################################################################
! embed: E_m(x) on the SOMO rows and columns of Z; the C -> V part of
! these columns is left as it is
!######################################################################
  subroutine embed(m, X, xp, Z)

    integer(is), intent(in) :: m
    real(dp), intent(in)    :: X(nvirb,ncol), xp(3)
    real(dp), intent(inout) :: Z(nvirb,nocca)
    integer(is)             :: i, r, s

    do i = 1, nC
       Z(1,i) = ta(1,1,m)*X(1,i) + ta(1,2,m)*X(2,i)
       Z(2,i) = ta(2,1,m)*X(1,i) + ta(2,2,m)*X(2,i)
    enddo
    do r = 1, 2
       Z(3:nvirb,nC+r) = tb(r,1,m)*X(3:nvirb,nC+1) + tb(r,2,m)*X(3:nvirb,nC+2)
       do s = 1, 2
          Z(s,nC+r) = isqrt2*dot_product(to(s,r,1:npr,m), xp(1:npr))
       enddo
    enddo

  end subroutine embed

!######################################################################
! xx_block: S = the part of the MRSF-TDDFT matrix within x, without the
! spin-pairing terms; the exchange term of the triplets is left to the
! set U, whose matrix Z is the expanded x
!######################################################################
  subroutine xx_block(nvec, mult, X, xp, S)

    integer(is), intent(in) :: nvec, mult
    real(dp), intent(in)    :: X(nvirb,ncol,nvec), xp(3,nvec)
    real(dp), intent(out)   :: S(nvirb,ncol,nvec)

    real(dp), allocatable :: Xo(:,:,:), zr(:,:,:), zc(:,:,:), kr(:,:,:), kc(:,:,:)
    real(dp)              :: f
    integer(is)           :: v, y

    f = merge(-1.0_dp, 1.0_dp, mult == 1)
    allocate(Xo(nvirb,2,nvec))
    !$omp parallel do private(v) schedule(static)
    do v = 1, nvec
       S(:,:,v) = 0.0_dp
       Xo(3:nvirb,:,v) = X(3:nvirb,nC+1:nC+2,v)
       Xo(1,1,v) = isqrt2*xp(1,v)
       Xo(2,2,v) = f*isqrt2*xp(1,v)
       Xo(1,2,v) = xp(2,v)
       Xo(2,1,v) = xp(3,v)
    enddo
    !$omp end parallel do

    ! Fb Xt - Xt Fa
    do v = 1, nvec
       call dgemm('N','N', nvirb, 2, nvirb, 1.0_dp, FbPP, nvirb, Xo(1,1,v), nvirb, &
            0.0_dp, S(1,nC+1,v), nvirb)
       call dgemm('N','N', nvirb, 2, 2, -1.0_dp, Xo(1,1,v), nvirb, FaHH(nC+1,nC+1), nocca, &
            1.0_dp, S(1,nC+1,v), nvirb)
       call dgemm('N','N', 2, 2, nC, -1.0_dp, X(1,1,v), nvirb, FaHH(1,nC+1), nocca, &
            1.0_dp, S(1,nC+1,v), nvirb)
       call dgemm('N','N', 2, nC, 2, 1.0_dp, FbPP, nvirb, X(1,1,v), nvirb, 1.0_dp, S(1,1,v), nvirb)
       call dgemm('N','N', 2, nC, nC, -1.0_dp, X(1,1,v), nvirb, FaHH, nocca, 1.0_dp, S(1,1,v), nvirb)
       call dgemm('N','N', 2, nC, 2, -1.0_dp, Xo(1,1,v), nvirb, FaHH(nC+1,1), nocca, &
            1.0_dp, S(1,1,v), nvirb)
    enddo

    if (mult == 1) then
       allocate(zr(nocca,nvec,2), zc(nV,nvec,2), kr(nocca,nvec,2), kc(nV,nvec,2))
       do y = 1, 2
          do v = 1, nvec
             zr(1:nC,v,y) = X(y,1:nC,v)
             zr(nC+1:nocca,v,y) = Xo(y,:,v)
             zc(:,v,y) = Xo(3:nvirb,y,v)
          enddo
       enddo
       call somo_exchange(nvec, zr, zc, kr, kc)
       do y = 1, 2
          do v = 1, nvec
             S(y,1:nocca,v) = S(y,1:nocca,v) - chf*kr(:,v,y)
             S(3:nvirb,nC+y,v) = S(3:nvirb,nC+y,v) - chf*kc(:,v,y)
          enddo
       enddo
       deallocate(zr, zc, kr, kc)
    endif

    call fold(mult, nvec, S)
    deallocate(Xo)

  end subroutine xx_block

!######################################################################
! somo_exchange: K(a,i) = sum_bj (ij|ab) Z(b,j) on the SOMO rows kr(i,v,x)
! = K(O_x,i) and columns kc(a,v,x) = K(a,O_x) for n matrices with the
! SOMO rows zr(j,v,y) = Z(O_y,j) and columns zc(b,v,y) = Z(b,O_y) only
!######################################################################
  subroutine somo_exchange(n, zr, zc, kr, kc)

    integer(is), intent(in) :: n
    real(dp), intent(in)    :: zr(nocca,n,2), zc(nV,n,2)
    real(dp), intent(out)   :: kr(nocca,n,2), kc(nV,n,2)
    integer(is)             :: x, y

    kr = 0.0_dp; kc = 0.0_dp
    do x = 1, 2
       do y = 1, 2
          call dgemm('N','N', nocca, n, nocca, 1.0_dp, Jhh(1,1,ixy(x,y)), nocca, zr(1,1,y), nocca, &
               1.0_dp, kr(1,1,x), nocca)
          call dgemm('N','N', nocca, n, nV, 1.0_dp, Khv(1,1,y,x), nocca, zc(1,1,y), nV, &
               1.0_dp, kr(1,1,x), nocca)
          call dgemm('T','N', nV, n, nocca, 1.0_dp, Khv(1,1,x,y), nocca, zr(1,1,y), nocca, &
               1.0_dp, kc(1,1,x), nV)
          call dgemm('N','N', nV, n, nV, 1.0_dp, Jvv(1,1,ixy(x,y)), nV, zc(1,1,y), nV, &
               1.0_dp, kc(1,1,x), nV)
       enddo
    enddo

  end subroutine somo_exchange

!######################################################################
! subtract_xx: R(:,:,v,m) + c K[E_m(x)] on the SOMO rows and columns for
! the sets G, D, S, T
!######################################################################
  subroutine subtract_xx(nvec, Z, R)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: Z(nvirb,nocca,4*nvec)
    real(dp), intent(inout) :: R(nvirb,nocca,4*nvec)
    real(dp), allocatable   :: zr(:,:,:), zc(:,:,:), kr(:,:,:), kc(:,:,:)
    integer(is)             :: k, n, y

    n = 4*nvec
    allocate(zr(nocca,n,2), zc(nV,n,2), kr(nocca,n,2), kc(nV,n,2))
    do y = 1, 2
       do k = 1, n
          zr(:,k,y) = Z(y,:,k)
          zc(:,k,y) = Z(3:nvirb,nC+y,k)
       enddo
    enddo
    call somo_exchange(n, zr, zc, kr, kc)
    do y = 1, 2
       do k = 1, n
          R(y,:,k) = R(y,:,k) + chf*kr(:,k,y)
          R(3:nvirb,nC+y,k) = R(3:nvirb,nC+y,k) + chf*kc(:,k,y)
       enddo
    enddo
    deallocate(zr, zc, kr, kc)

  end subroutine subtract_xx

!######################################################################
! coulomb_sets: R += 2 c J for the sets with theta = 1, J[Z_m] on (V,C)
! and J[y_m] on the SOMO rows and columns
!######################################################################
  subroutine coulomb_sets(nvec, Z, R)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: Z(nvirb,nocca,nvec,nk)
    real(dp), intent(inout) :: R(nvirb,nocca,nvec,nk)

    real(dp), allocatable :: jt(:,:), jx(:,:), jo(:,:)
    type(phset_t)         :: s
    integer(is)           :: n, lz

    n  = nvec*(mt1-mt0+1)
    lz = nvirb*nocca
    allocate(jt(naux,n), jx(naux,n), jo(naux,n))

    ! jt: C columns with the SOMO rows; jx: E_m(x), jo: its SOMO columns
    jt = 0.0_dp
    if (sb_ready) then
       call ph_pack(n, nC, nocca, Z(1,1,1,mt0), s)
       call sb_jq_ph(s, 1.0_dp, jt)
    else
       call dgemm('T','N', naux, n, nvirb*nC, 1.0_dp, Bcv, nvirb*nC, Z(1,1,1,mt0), lz, 0.0_dp, jt, naux)
    endif
    call somo_coulomb_vec(n, Z(1,1,1,mt0), jx, jo)
    jt = jt + jo

    if (sb_ready) then
       call sb_j_ph(n, jt, s)
       call ph_add(s, 2.0_dp*chf, nC, nocca, R(1,1,1,mt0))
    else
       call dgemm('N','N', nvirb*nC, n, naux, 2.0_dp*chf, Bcv, nvirb*nC, jt, naux, 1.0_dp, R(1,1,1,mt0), lz)
    endif
    jt = jt - jx
    call somo_coulomb_mat(n, jt, jx, R(1,1,1,mt0))
    deallocate(jt, jx, jo)

  end subroutine coulomb_sets

  subroutine somo_coulomb_vec(n, Z, jx, jo)

    integer(is), intent(in) :: n
    real(dp), intent(in)    :: Z(nvirb,nocca,n)
    real(dp), intent(out)   :: jx(naux,n), jo(naux,n)
    real(dp), allocatable   :: zc(:,:,:), zv(:,:,:), zo(:,:)
    integer(is)             :: k, y

    allocate(zc(nC,2,n), zv(nV,2,n), zo(3,n))
    do k = 1, n
       do y = 1, 2
          zc(:,y,k) = Z(y,1:nC,k)
          zv(:,y,k) = Z(3:nvirb,nC+y,k)
       enddo
       zo(1,k) = Z(1,nC+1,k)
       zo(2,k) = Z(2,nC+2,k)
       zo(3,k) = Z(1,nC+2,k) + Z(2,nC+1,k)
    enddo
    call dgemm('N','N', naux, n, 2*nV, 1.0_dp, Bvo, naux, zv, 2*nV, 0.0_dp, jo, naux)
    call dgemm('N','N', naux, n, 3, 1.0_dp, Bxx, naux, zo, 3, 1.0_dp, jo, naux)
    jx = jo
    call dgemm('N','N', naux, n, 2*nC, 1.0_dp, Bco, naux, zc, 2*nC, 1.0_dp, jx, naux)
    deallocate(zc, zv, zo)

  end subroutine somo_coulomb_vec

!######################################################################
! somo_coulomb_mat: the SOMO columns from jy, the vector of y_m; the SOMO
! rows hold the product with jy + jx, from which that with jx is taken
!######################################################################
  subroutine somo_coulomb_mat(n, jy, jx, R)

    integer(is), intent(in) :: n
    real(dp), intent(in)    :: jy(naux,n), jx(naux,n)
    real(dp), intent(inout) :: R(nvirb,nocca,n)
    real(dp), allocatable   :: zc(:,:,:), zv(:,:,:), zo(:,:)
    integer(is)             :: k, y

    allocate(zc(nC,2,n), zv(nV,2,n), zo(3,n))
    call dgemm('T','N', 2*nV, n, naux, 2.0_dp*chf, Bvo, naux, jy, naux, 0.0_dp, zv, 2*nV)
    call dgemm('T','N', 3, n, naux, 2.0_dp*chf, Bxx, naux, jy, naux, 0.0_dp, zo, 3)
    call dgemm('T','N', 2*nC, n, naux, 2.0_dp*chf, Bco, naux, jx, naux, 0.0_dp, zc, 2*nC)
    do k = 1, n
       do y = 1, 2
          R(y,1:nC,k) = R(y,1:nC,k) - zc(:,y,k)
          R(3:nvirb,nC+y,k) = R(3:nvirb,nC+y,k) + zv(:,y,k)
       enddo
       R(1,nC+1,k) = R(1,nC+1,k) + zo(1,k)
       R(2,nC+2,k) = R(2,nC+2,k) + zo(2,k)
       R(1,nC+2,k) = R(1,nC+2,k) + zo(3,k)
       R(2,nC+1,k) = R(2,nC+1,k) + zo(3,k)
    enddo
    deallocate(zc, zv, zo)

  end subroutine somo_coulomb_mat

!######################################################################
! fold_sets: x part of S += sum_m E_m^T R_m
!######################################################################
  subroutine fold_sets(nvec, R, S)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: R(nvirb,nocca,nvec,nk)
    real(dp), intent(inout) :: S(nvirb,ncol,nvec)
    integer(is)             :: m, v, i, x, y, t
    real(dp)                :: g(3)

    !$omp parallel do private(m, v, i, x, y, t, g) schedule(static)
    do v = 1, nvec
       g = 0.0_dp
       do m = 1, nk
          do i = 1, nC
             S(1,i,v) = S(1,i,v) + ta(1,1,m)*R(1,i,v,m) + ta(2,1,m)*R(2,i,v,m)
             S(2,i,v) = S(2,i,v) + ta(1,2,m)*R(1,i,v,m) + ta(2,2,m)*R(2,i,v,m)
          enddo
          do y = 1, 2
             S(3:nvirb,nC+y,v) = S(3:nvirb,nC+y,v) + tb(1,y,m)*R(3:nvirb,nC+1,v,m) &
                  + tb(2,y,m)*R(3:nvirb,nC+2,v,m)
          enddo
          do t = 1, npr
             do y = 1, 2
                do x = 1, 2
                   g(t) = g(t) + isqrt2*to(x,y,t,m)*R(x,nC+y,v,m)
                enddo
             enddo
          enddo
       enddo
       S(1,nC+1,v) = S(1,nC+1,v) + g(1)
       if (npr == 3) then
          S(1,nC+2,v) = S(1,nC+2,v) + g(2)
          S(2,nC+1,v) = S(2,nC+1,v) + g(3)
       endif
    enddo
    !$omp end parallel do

  end subroutine fold_sets

!######################################################################
! small_products: the small terms and the C -> V part of R, on arrays
! (V sorted, vector, C sorted, set); with irrep >= 0 only the blocks of
! Mv and Mc that the symmetry of the vectors allows
!######################################################################
  subroutine small_products(nvec, irrep, X, xp, Z, R, S)

    integer(is), intent(in) :: nvec, irrep
    real(dp), intent(in)    :: X(nvirb,ncol,nvec), xp(3,nvec)
    real(dp), intent(in)    :: Z(nvirb,nocca,nvec,nk), R(nvirb,nocca,nvec,nk)
    real(dp), intent(inout) :: S(nvirb,ncol,nvec)

    real(dp), allocatable :: Y(:,:,:,:), A(:,:,:,:), xc(:,:,:), xo(:,:,:), gc(:,:,:), go(:,:,:)
    real(dp)              :: gs(3,nvec), t
    integer(is)           :: ng, gvo(0:63), gvn(0:63), gco(0:63), gcn(0:63), gam(mset)
    integer(is)           :: m, n, v, i, b, j, j0, k, h, ga, gb, hi, ip, nr

    allocate(Y(nV,nvec,nC,nk), A(nV,nvec,nC,nk))
    allocate(xc(2,nvec,nC), xo(nV,nvec,2), gc(2,nvec,nC), go(nV,nvec,2))
    !$omp parallel do collapse(2) private(m, j, v, i, b) schedule(static)
    do m = 1, nk
       do j = 1, nC
          i = cs(j)
          do v = 1, nvec
             do b = 1, nV
                Y(b,v,j,m) = Z(2+vs(b),i,v,m)
                A(b,v,j,m) = R(2+vs(b),i,v,m)
             enddo
          enddo
       enddo
    enddo
    !$omp end parallel do
    do j = 1, nC
       xc(:,:,j) = X(1:2,cs(j),:)
    enddo
    do v = 1, nvec
       do b = 1, nV
          xo(b,v,1) = X(2+vs(b),nC+1,v)
          xo(b,v,2) = X(2+vs(b),nC+2,v)
       enddo
    enddo
    gc = 0.0_dp; go = 0.0_dp; gs = 0.0_dp
    nr = nV*nvec

    ! x - y
    do m = 1, nk
       call dgemm('N','N', nV, nvec*nC, 2, 1.0_dp, P(1,1,m), nV, xc, 2, 1.0_dp, A(1,1,1,m), nV)
       call dgemm('N','T', nr, nC, 2, 1.0_dp, xo, nr, Q(1,1,m), nC, 1.0_dp, A(1,1,1,m), nr)
       call dgemm('T','N', 2, nvec*nC, nV, 1.0_dp, P(1,1,m), nV, Y(1,1,1,m), nV, 1.0_dp, gc, 2)
       call dgemm('N','N', nr, 2, nC, 1.0_dp, Y(1,1,1,m), nr, Q(1,1,m), nC, 1.0_dp, go, nr)
       do k = 1, npr
          if (tfp(k,m) == 0.0_dp) cycle
          t = isqrt2*tfp(k,m)
          do j = 1, nC
             do v = 1, nvec
                A(:,v,j,m) = A(:,v,j,m) + t*xp(k,v)*FpVC(:,j)
                gs(k,v) = gs(k,v) + t*dot_product(FpVC(:,j), Y(:,v,j,m))
             enddo
          enddo
       enddo
    enddo

    ! blocks of the orbitals: irreps, or one block for vectors of any
    ! symmetry; the virtuals of set m with the core orbitals of block h
    ! are those of block h x gam(m)
    gvo = 0; gvn = 0; gco = 0; gcn = 0; gam = 0
    if (irrep >= 0) then
       gvo = vo; gvn = vn; gco = co; gcn = cn
       ng  = 64
       k   = ieor(mosym(iO1), mosym(iO2))
       gam = irrep
       gam(sS:sU) = ieor(irrep, k)
    else
       gvn(0) = nV; gcn(0) = nC
       ng = 1
    endif

    ! y - y
    do ip = 1, npair
       m = pm(ip); n = pn(ip)
       if (.not. pmat(ip)) then
          if (epair(m,n) /= 0.0_dp) then
             A(:,:,:,m) = A(:,:,:,m) + epair(m,n)*Y(:,:,:,n)
             A(:,:,:,n) = A(:,:,:,n) + epair(m,n)*Y(:,:,:,m)
          endif
          cycle
       endif
       do h = 0, ng-1
          if (gcn(h) == 0) cycle
          j0 = gco(h) + 1
          ga = ieor(h, gam(m)); gb = ieor(h, gam(n))
          ! Mv: the same core orbitals
          if (gvn(ga) > 0 .and. gvn(gb) > 0) then
             call dgemm('N','N', gvn(ga), nvec*gcn(h), gvn(gb), 1.0_dp, Mv(gvo(ga)+1,gvo(gb)+1,ip), nV, &
                  Y(gvo(gb)+1,1,j0,n), nV, 1.0_dp, A(gvo(ga)+1,1,j0,m), nV)
             if (m /= n) call dgemm('T','N', gvn(gb), nvec*gcn(h), gvn(ga), 1.0_dp, &
                  Mv(gvo(ga)+1,gvo(gb)+1,ip), nV, Y(gvo(ga)+1,1,j0,m), nV, 1.0_dp, A(gvo(gb)+1,1,j0,n), nV)
          endif
          ! Mc(i,j): the same virtuals; j in h (set n), i in hi (set m)
          hi = ieor(gb, gam(m))
          if (gcn(hi) == 0 .or. gvn(gb) == 0) cycle
          call dgemm('N','T', nr, gcn(hi), gcn(h), 1.0_dp, Y(1,1,j0,n), nr, Mc(gco(hi)+1,j0,ip), nC, &
               1.0_dp, A(1,1,gco(hi)+1,m), nr)
          if (m /= n) call dgemm('N','N', nr, gcn(h), gcn(hi), 1.0_dp, Y(1,1,gco(hi)+1,m), nr, &
               Mc(gco(hi)+1,j0,ip), nC, 1.0_dp, A(1,1,j0,n), nr)
       enddo
    enddo

    ! back to the vectors
    !$omp parallel do private(v, m, j, j0, b, i) schedule(static)
    do v = 1, nvec
       do m = 1, nk
          j0 = set_col0(m)
          do j = 1, nC
             do b = 1, nV
                S(2+vs(b),j0+cs(j),v) = A(b,v,j,m)
             enddo
          enddo
       enddo
       do j = 1, nC
          i = cs(j)
          S(1:2,i,v) = S(1:2,i,v) + gc(:,v,j)
       enddo
       do b = 1, nV
          S(2+vs(b),nC+1:nC+2,v) = S(2+vs(b),nC+1:nC+2,v) + go(b,v,:)
       enddo
       S(1,nC+1,v) = S(1,nC+1,v) + gs(1,v)
       if (npr == 3) then
          S(1,nC+2,v) = S(1,nC+2,v) + gs(2,v)
          S(2,nC+1,v) = S(2,nC+1,v) + gs(3,v)
       endif
    enddo
    !$omp end parallel do
    deallocate(Y, A, xc, xo, gc, go)

  end subroutine small_products

!######################################################################
! cv_diagonal: diagonal of the C -> V part (the rest: diagonal of
! mrsf_sigma_mod); the exact one, 1e20 in the SOMO rows of the sets
!######################################################################
  subroutine cv_diagonal(mult, d)

    integer(is), intent(in) :: mult
    real(dp), intent(inout) :: d(nvirb,ncol)
    real(dp), allocatable   :: Jd(:,:), Kd(:,:), v(:)
    real(dp)                :: th
    integer(is)             :: m, ip, a, b, i, j, j0

    call cv_setup(mult)
    ! c (ii|aa) and c (ai|ai)
    allocate(Jd(nV,nC), Kd(nV,nC), v(naux))
    do j = 1, nC
       i = cs(j)
       do b = 1, nV
          a = 2 + vs(b)
          Jd(b,j) = FbPP(a,a) - FaHH(i,i) - diag0(a,i)
          if (sb_ready) then
             call sb_ph(a, i, v)
             Kd(b,j) = chf*sum(v**2)
          endif
       enddo
    enddo
    if (.not. sb_ready) then
       Kd = 0.0_dp
       do m = 1, naux
          do j = 1, nC
             Kd(:,j) = Kd(:,j) + chf*Bcv(2+vs,cs(j),m)**2
          enddo
       enddo
    endif
    if (mult == 1) d(3:nvirb,1:nC) = 1.0e20_dp
    d(1:2,nocca+1:ncol) = 1.0e20_dp
    do ip = 1, npair
       m = pm(ip)
       if (pn(ip) /= m) cycle
       th = merge(2.0_dp, 0.0_dp, m >= mt0 .and. m <= mt1)
       j0 = set_col0(m)
       do j = 1, nC
          do b = 1, nV
             d(2+vs(b),j0+cs(j)) = Mv(b,b,ip) + Mc(j,j,ip) + th*Kd(b,j) - Jd(b,j)
          enddo
       enddo
    enddo
    deallocate(Jd, Kd, v)

  end subroutine cv_diagonal

end module mrsf_cv
