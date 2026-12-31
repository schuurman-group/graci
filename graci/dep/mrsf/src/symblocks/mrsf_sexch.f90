!**********************************************************************
! mrsf_sexch: exchange-type products with the integrals in symmetry
! blocks (mrsf_sblocks). For a batch of particle-hole matrices Z
!   sx_kx   K(a,i) = sum_bj (ij|ab) Z(b,j)       B_PP Z B_HH
!   sx_kph  K(b,i) = sum_aj (ia|jb) Z(a,j)       B_HP Z B_HP, transposed
! sx_kx uses the explicit tensor (ab|ij) or, if that does not fit the
! memory budget, one sweep over the DF blocks.
!
! The tensor: for every pair of holes i >= j (irrep-sorted order, all
! holes, frozen ones included) one column of et(G), G = irr(i) x irr(j),
! with the layout of the particle-particle blocks bpp(G). The block
! (g,h) of a column is a small matrix M that serves up to four products,
!   K_i[g] += M Z_j[h],  K_j[h] += M^T Z_i[g]     (symmetry irr(i) x g)
!   K_i[h] += M^T Z_j[g], K_j[g] += M Z_i[h]      (symmetry irr(i) x h)
! so it is read from memory once for all of them. A vector of one irrep
! needs one block per column.
!**********************************************************************
module mrsf_sexch

  use mrsf_constants
  use mrsf_global
  use mrsf_io
  use mrsf_sblocks
  use mrsf_etensor, only: time_ebuild, time_etens, flop_etens, netens_vecs
  !$ use omp_lib

  implicit none

  logical                  :: sx_tensor = .false.
  type(sarr_t)             :: et(8)
  integer(is)              :: ntask = 0
  integer(is), allocatable :: tk(:,:)      ! (6,ntask): G, irrep of i, of j, positions i, j, column

contains

!######################################################################
! sx_bytes: memory of the exchange tensor
!######################################################################
  function sx_bytes() result(bytes)

    real(dp)    :: bytes
    integer(is) :: h, k, GG, np

    bytes = 0.0_dp
    do GG = 1, nir
       np = 0
       do h = 1, nir
          k = smul(h, GG)
          if (k > h) np = np + nhi(k)*nhi(h)
          if (k == h) np = np + nhi(h)*(nhi(h)+1)/2
       enddo
       bytes = bytes + 8.0_dp*real(np,dp)*real(npp(GG),dp)
    enddo

  end function sx_bytes

  subroutine sx_free()

    integer(is) :: GG

    do GG = 1, 8
       if (allocated(et(GG)%B)) deallocate(et(GG)%B)
    enddo
    if (allocated(tk)) deallocate(tk)
    ntask = 0
    sx_tensor = .false.

  end subroutine sx_free

!######################################################################
! sx_build: (ab|ij) = sum_Q B^Q_ab B^Q_ij, one matrix product per irrep
!######################################################################
  subroutine sx_build()

    integer(is)           :: GG, h, k, i, j, n, t, o, G1
    real(dp), allocatable :: Bt(:,:)
    real(dp)              :: t0, gb

    if (.not. sb_ready) call mrsf_error('sx_build: integrals not loaded')
    t0 = wall_time()
    call sx_free()

    allocate(tk(6,nocca*(nocca+1)/2))
    t = 0
    gb = 0.0_dp
    do GG = 1, nir
       n = 0
       do h = 1, nir
          k = smul(h, GG)
          if (k < h) cycle
          do j = 1, nhi(h)
             do i = 1, nhi(k)
                if (k == h .and. i < j) cycle
                n = n + 1
                t = t + 1
                tk(:,t) = (/ GG, k, h, i, j, n /)
             enddo
          enddo
       enddo
       if (n == 0 .or. npp(GG) == 0) cycle
       allocate(Bt(max(nqi(GG),1),n), et(GG)%B(npp(GG),n))
       Bt = 0.0_dp
       do i = t-n+1, t
          G1 = tk(2,i)
          o = ohh(tk(3,i),GG) + tk(4,i) + (tk(5,i)-1)*nhi(G1)
          Bt(1:nqi(GG),tk(6,i)) = bhh(GG)%B(o,1:nqi(GG))
       enddo
       call dgemm('N','N', npp(GG), n, nqi(GG), 1.0_dp, bpp(GG)%B, size(bpp(GG)%B,1), Bt, size(Bt,1), &
            0.0_dp, et(GG)%B, npp(GG))
       gb = gb + 8.0e-9_dp*real(npp(GG),dp)*real(n,dp)
       deallocate(Bt)
    enddo
    ntask = t
    sx_tensor = .true.
    time_ebuild = time_ebuild + wall_time() - t0
    if (verbose) write(6,'(2x,a,i0,a,f8.3,a,f8.2,a)') 'exchange tensor (ij|ab) built for ', &
         ntask, ' hole pairs in symmetry blocks: ', gb, ' GB, ', wall_time() - t0, ' s'

  end subroutine sx_build

!######################################################################
! sx_kx: r = sum_bj (ij|ab) Z(b,j)
!######################################################################
  subroutine sx_kx(s, r)

    type(phset_t), intent(in)    :: s
    type(phset_t), intent(inout) :: r

    real(dp), allocatable :: buf(:,:)
    real(dp)              :: t0, flop
    integer(is)           :: nthr

    if (.not. sb_ready) call mrsf_error('sx_kx: integrals not loaded')
    t0 = wall_time()
    call ph_like(s, r)
    if (s%ntot == 0) return
    nthr = 1
    !$ nthr = omp_get_max_threads()
    allocate(buf(s%ntot,nthr))
    flop = 0.0_dp
    if (sx_tensor) then
       call kx_tensor(s, nthr, buf, flop)
    else
       call kx_sweep(s, nthr, buf, flop)
    endif
    call sum_threads(s%ntot, nthr, buf, r%z)
    deallocate(buf)
    time_etens  = time_etens + wall_time() - t0
    flop_etens  = flop_etens + flop
    netens_vecs = netens_vecs + s%nvec

  end subroutine sx_kx

!######################################################################
! sum_threads: z = sum over the threads of buf
!######################################################################
  subroutine sum_threads(n, nthr, buf, z)

    integer(is), intent(in) :: n, nthr
    real(dp), intent(in)    :: buf(n,nthr)
    real(dp), intent(out)   :: z(n)
    integer(is)             :: i0, i1, k

    !$omp parallel do private(i0, i1, k) schedule(static) if (n > 20000)
    do i0 = 1, n, 2048
       i1 = min(i0 + 2047, n)
       z(i0:i1) = buf(i0:i1,1)
       do k = 2, nthr
          z(i0:i1) = z(i0:i1) + buf(i0:i1,k)
       enddo
    enddo
    !$omp end parallel do

  end subroutine sum_threads

  subroutine kx_tensor(s, nthr, buf, flop)

    type(phset_t), intent(in) :: s
    integer(is), intent(in)   :: nthr
    real(dp), intent(out)     :: buf(s%ntot,nthr)
    real(dp), intent(inout)   :: flop

    integer(is) :: t, me, GG, ki, kj, i, j, c, g, h, ng, nh, n, Sy, o
    logical     :: same

    !$omp parallel private(t, me, GG, ki, kj, i, j, c, g, h, ng, nh, n, Sy, o, same) reduction(+:flop)
    call blas_sequential()
    me = 1
    !$ me = omp_get_thread_num() + 1
    buf(:,me) = 0.0_dp
    !$omp do schedule(dynamic,4)
    do t = 1, ntask
       GG = tk(1,t); ki = tk(2,t); kj = tk(3,t); i = tk(4,t); j = tk(5,t); c = tk(6,t)
       if (npp(GG) == 0) cycle
       same = (ki == kj .and. i == j)
       do h = 1, nir
          g = smul(h, GG)
          if (g < h) cycle
          ng = npi(g); nh = npi(h)
          if (ng == 0 .or. nh == 0) cycle
          o = opp(h,GG) + 1
          ! symmetry irr(i) x g = irr(j) x h
          Sy = smul(ki, g)
          n = s%nv(Sy)
          if (n > 0) then
             call dgemm('N','N', ng, n, nh, 1.0_dp, et(GG)%B(o,c), ng, &
                  s%z(zpos(s,Sy,kj) + (j-1)*n*nh + 1), nh, 1.0_dp, &
                  buf(zpos(s,Sy,ki) + (i-1)*n*ng + 1,me), ng)
             if (.not. same) call dgemm('T','N', nh, n, ng, 1.0_dp, et(GG)%B(o,c), ng, &
                  s%z(zpos(s,Sy,ki) + (i-1)*n*ng + 1), ng, 1.0_dp, &
                  buf(zpos(s,Sy,kj) + (j-1)*n*nh + 1,me), nh)
             flop = flop + merge(2.0_dp, 4.0_dp, same)*real(ng,dp)*real(nh,dp)*real(n,dp)
          endif
          ! symmetry irr(i) x h = irr(j) x g
          if (g == h) cycle
          Sy = smul(ki, h)
          n = s%nv(Sy)
          if (n > 0) then
             call dgemm('T','N', nh, n, ng, 1.0_dp, et(GG)%B(o,c), ng, &
                  s%z(zpos(s,Sy,kj) + (j-1)*n*ng + 1), ng, 1.0_dp, &
                  buf(zpos(s,Sy,ki) + (i-1)*n*nh + 1,me), nh)
             call dgemm('N','N', ng, n, nh, 1.0_dp, et(GG)%B(o,c), ng, &
                  s%z(zpos(s,Sy,ki) + (i-1)*n*nh + 1), nh, 1.0_dp, &
                  buf(zpos(s,Sy,kj) + (j-1)*n*ng + 1,me), ng)
             flop = flop + 4.0_dp*real(ng,dp)*real(nh,dp)*real(n,dp)
          endif
       enddo
    enddo
    !$omp end do
    call blas_restore()
    !$omp end parallel

  end subroutine kx_tensor

!######################################################################
! kx_sweep: one auxiliary function after the other: T = B_PP Z for all
! vectors and holes of a block, then T B_HH
!######################################################################
  subroutine kx_sweep(s, nthr, buf, flop)

    type(phset_t), intent(in) :: s
    integer(is), intent(in)   :: nthr
    real(dp), intent(out)     :: buf(s%ntot,nthr)
    real(dp), intent(inout)   :: flop

    integer(is) :: l, q, me, GG, g, h, ng, nh, n, Sy, kj, ki, mj
    real(dp), allocatable :: T(:)

    mj = maxval(npi(1:nir))*maxval(nhi(1:nir))*max(1,maxval(s%nv(1:nir)))
    !$omp parallel private(l, q, me, GG, g, h, ng, nh, n, Sy, kj, ki, T) reduction(+:flop)
    call blas_sequential()
    me = 1
    !$ me = omp_get_thread_num() + 1
    buf(:,me) = 0.0_dp
    allocate(T(mj))
    !$omp do schedule(dynamic,4)
    do l = 1, naux
       GG = qirr(l)
       q = l - q0(GG)
       do h = 1, nir
          g = smul(h, GG)
          ng = npi(g); nh = npi(h)
          if (ng == 0 .or. nh == 0) cycle
          do Sy = 1, nir
             n = s%nv(Sy)
             kj = smul(h, Sy)
             ki = smul(kj, GG)
             if (n == 0 .or. nhi(kj) == 0 .or. nhi(ki) == 0) cycle
             if (g >= h) then
                call dgemm('N','N', ng, n*nhi(kj), nh, 1.0_dp, bpp(GG)%B(opp(h,GG)+1,q), ng, &
                     s%z(zpos(s,Sy,kj)+1), nh, 0.0_dp, T, ng)
             else
                call dgemm('T','N', ng, n*nhi(kj), nh, 1.0_dp, bpp(GG)%B(opp(g,GG)+1,q), nh, &
                     s%z(zpos(s,Sy,kj)+1), nh, 0.0_dp, T, ng)
             endif
             call dgemm('N','N', ng*n, nhi(ki), nhi(kj), 1.0_dp, T, ng*n, bhh(GG)%B(ohh(ki,GG)+1,q), nhi(kj), &
                  1.0_dp, buf(zpos(s,Sy,ki)+1,me), ng*n)
             flop = flop + 2.0_dp*real(ng,dp)*real(n,dp)*real(nhi(kj),dp)*real(nh + nhi(ki),dp)
          enddo
       enddo
    enddo
    !$omp end do
    deallocate(T)
    call blas_restore()
    !$omp end parallel

  end subroutine kx_sweep

!######################################################################
! sx_kph: r(b,i) = sum_Q sum_j B^Q_bj [sum_a B^Q_ai Z(a,j)]
!######################################################################
  subroutine sx_kph(s, r)

    type(phset_t), intent(in)    :: s
    type(phset_t), intent(inout) :: r

    integer(is) :: l, q, me, nthr, GG, ki, kj, ga, gb, n, Sy, mw, i, j, k
    real(dp), allocatable :: buf(:,:), W(:), Wt(:)

    if (.not. sb_ready) call mrsf_error('sx_kph: integrals not loaded')
    call ph_like(s, r)
    if (s%ntot == 0) return
    nthr = 1
    !$ nthr = omp_get_max_threads()
    allocate(buf(s%ntot,nthr))
    mw = maxval(nhi(1:nir))**2*max(1,maxval(s%nv(1:nir)))
    !$omp parallel private(l, q, me, GG, ki, kj, ga, gb, n, Sy, i, j, k, W, Wt)
    call blas_sequential()
    me = 1
    !$ me = omp_get_thread_num() + 1
    buf(:,me) = 0.0_dp
    allocate(W(mw), Wt(mw))
    !$omp do schedule(dynamic,4)
    do l = 1, naux
       GG = qirr(l)
       q = l - q0(GG)
       do ki = 1, nir
          ga = smul(ki, GG)
          if (nhi(ki) == 0 .or. npi(ga) == 0) cycle
          do Sy = 1, nir
             n = s%nv(Sy)
             kj = smul(ga, Sy)
             gb = smul(kj, GG)
             if (n == 0 .or. nhi(kj) == 0 .or. npi(gb) == 0) cycle
             ! W(i; v, j) = sum_a B_ai Z(a; v, j) -> Wt(j; v, i)
             call dgemm('T','N', nhi(ki), n*nhi(kj), npi(ga), 1.0_dp, bph(GG)%B(oph(ki,GG)+1,q), npi(ga), &
                  s%z(zpos(s,Sy,kj)+1), npi(ga), 0.0_dp, W, nhi(ki))
             do i = 1, nhi(ki)
                do k = 1, n
                   do j = 1, nhi(kj)
                      Wt(j + nhi(kj)*(k-1 + n*(i-1))) = W(i + nhi(ki)*(k-1 + n*(j-1)))
                   enddo
                enddo
             enddo
             call dgemm('N','N', npi(gb), n*nhi(ki), nhi(kj), 1.0_dp, bph(GG)%B(oph(kj,GG)+1,q), npi(gb), &
                  Wt, nhi(kj), 1.0_dp, buf(zpos(s,Sy,ki)+1,me), npi(gb))
          enddo
       enddo
    enddo
    !$omp end do
    deallocate(W, Wt)
    call blas_restore()
    !$omp end parallel
    call sum_threads(s%ntot, nthr, buf, r%z)
    deallocate(buf)

  end subroutine sx_kph

!######################################################################
! sx_add_kx: S(:,1:nocca,v) += fac * sx_kx(Z) on (nvirb,nocca,nvec)
! arrays (as kx_pp_hh of mrsf_gradient)
!######################################################################
  subroutine sx_add_kx(nvec, fac, Z, S)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: fac, Z(nvirb,nocca,nvec)
    real(dp), intent(inout) :: S(nvirb,nocca,nvec)
    type(phset_t)           :: a, r

    call ph_pack(nvec, nocca, nocca, Z, a)
    call sx_kx(a, r)
    call ph_add(r, fac, nocca, nocca, S)

  end subroutine sx_add_kx

!######################################################################
! sx_sigma: the exchange-type terms of the sigma vectors in one call
!   S(:,i,v) -= c_H K[X~](:,i)                       (MRSF columns)
! and with the core-virtual columns Y of the extended method
!   Scv = K[Y] (Y without SOMO columns), unscaled
!   S(:,nocca+j,v) += K[W](:,j),  W(:,O_x) = sum_y cKov(y,x) X~(:,O_y),
!                                 W(O_x,p) = sum_s cKco(s,x) X(s,p)
! i.e. the terms that etensor_contract / exchange_contract and
! ext_block_terms add separately (cKov, cKco scaled by c_cp)
!######################################################################
  subroutine sx_sigma(nvec, Xt, S, cKov, cKco, X, Scv)

    integer(is), intent(in)           :: nvec
    real(dp), intent(in)              :: Xt(nvirb,ncol,nvec)
    real(dp), intent(inout)           :: S(nvirb,ncol,nvec)
    real(dp), intent(in), optional    :: cKov(2,2), cKco(2,2), X(nvirb,ncol,nvec)
    real(dp), intent(inout), optional :: Scv(nvirb,nocca,nvec)

    type(phset_t)         :: a, r
    real(dp), allocatable :: Z(:,:,:), K(:,:,:)
    integer(is)           :: v, ix, iy, p, nset
    real(dp)              :: t0

    t0 = wall_time()
    if (.not. present(Scv)) then
       call ph_pack(nvec, nocca, ncol, Xt, a)
       call sx_kx(a, r)
       call ph_add(r, -chf, nocca, ncol, S)
    else
       nset = 3*nvec
       allocate(Z(nvirb,nocca,nset), K(nvirb,nocca,nset))
       Z = 0.0_dp; K = 0.0_dp
       do v = 1, nvec
          Z(:,:,v) = Xt(:,1:nocca,v)
          Z(:,1:nC,nvec+v) = Xt(:,nocca+1:nocca+nC,v)
          do ix = 1, 2
             do iy = 1, 2
                Z(:,nC+ix,2*nvec+v) = Z(:,nC+ix,2*nvec+v) + cKov(iy,ix)*Xt(:,nC+iy,v)
                do p = 1, nC
                   Z(ix,p,2*nvec+v) = Z(ix,p,2*nvec+v) + cKco(iy,ix)*X(iy,p,v)
                enddo
             enddo
          enddo
       enddo
       call ph_pack(nset, nocca, nocca, Z, a)
       call sx_kx(a, r)
       call ph_add(r, 1.0_dp, nocca, nocca, K)
       do v = 1, nvec
          S(:,1:nocca,v) = S(:,1:nocca,v) - chf*K(:,:,v)
          Scv(:,:,v) = Scv(:,:,v) + K(:,:,nvec+v)
          S(:,nocca+1:nocca+nC,v) = S(:,nocca+1:nocca+nC,v) + K(:,1:nC,2*nvec+v)
       enddo
       deallocate(Z, K)
    endif
    time_exch = time_exch + wall_time() - t0

  end subroutine sx_sigma

!######################################################################
! sx_twoe: two-electron part of the Z-vector operator on (nvirb,nocca,
! 2,nvec) weighted rotation vectors, as zvec_twoe:
!   Ghp(i,a,s,v) = J[Z^a + Z^b + transposes] - cx K[Z^s + transpose]
!######################################################################
  subroutine sx_twoe(nvec, cx, Zab, Ghp, tj, tph, thp)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: cx, Zab(nvirb,nocca,2,nvec)
    real(dp), intent(out)   :: Ghp(nocca,nvirb,2,nvec)
    real(dp), intent(inout) :: tj, tph, thp            ! times: Coulomb, both exchange terms

    type(phset_t)         :: a, r, rj
    real(dp), allocatable :: jq(:,:), js(:,:)
    integer(is)           :: v
    real(dp)              :: t0

    t0 = wall_time()
    Ghp = 0.0_dp
    call ph_pack(2*nvec, nocca, nocca, Zab, a)
    allocate(jq(naux,2*nvec), js(naux,2*nvec))
    jq = 0.0_dp
    call sb_jq_ph(a, 2.0_dp, jq)
    do v = 1, nvec
       js(:,2*v-1) = jq(:,2*v-1) + jq(:,2*v)
       js(:,2*v) = js(:,2*v-1)
    enddo
    call sb_j_ph(2*nvec, js, rj)
    call ph_add_t(rj, 1.0_dp, Ghp)
    deallocate(jq, js)
    tj = tj + wall_time() - t0
    t0 = wall_time()
    call sx_kph(a, r)
    call ph_add_t(r, -cx, Ghp)
    tph = tph + wall_time() - t0
    t0 = wall_time()
    call sx_kx(a, r)
    call ph_add_t(r, -cx, Ghp)
    thp = thp + wall_time() - t0

  end subroutine sx_twoe

end module mrsf_sexch
