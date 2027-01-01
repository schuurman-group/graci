!**********************************************************************
! mrsf_density: unrelaxed state and transition density matrices from
! MRSF amplitudes (spin-summed, MO basis, rho(p,q) = <bra|E_pq|ket>).
! Stateless: the orbital classes are rebuilt from the occupation vector.
!
! With the expanded amplitudes X~ (nvirb x nocca, OO slots unfolded),
! for bra I and ket J:
!   rho = (x_I.x_J) D_ref
!       + particle block  X~_I X~_J^T   (sqrt2 on OO x non-OO)
!       - hole block      [X~_J^T X~_I] (sqrt2 on C x O and O x C)
! D_ref = diag(2 C, 1 O1, 1 O2, 0 V).
!
! CV-MRSF-TDDFT: the C -> V sets y_m (G, D, S, T, see mrsf_cvsets) are 4 nC
! more columns. They add, with N_mn = y_m,I.y_n,J and the x partners
! A_m(x,i) = sum_s ta(x,s,m) x(O_s,i), B_m(a,x) = sum_s tb(x,s,m) x(a,O_s),
! s_m = sum_k tfp(k,m) x_k (pair slots):
!   2 (sum_m N_mm) P_C + SOMO block: diag (2 N_GG + N_SS + N_TT,
!     2 N_DD + N_SS + N_TT), (1,2) sqrt2 (N_SD - N_GS), (2,1) sqrt2 (N_DS - N_SG)
!   + particle block  sum_m [A_m; y_m]_I [A_m; y_m]_J^T   (without O x O)
!   - hole block      sum_m [y_m, B_m]_J^T [y_m, B_m]_I   (without O x O)
!   + pair slots      (i,a): s_m,I y_m,J(a,i), (a,i): s_m,J y_m,I(a,i)
! The expanded vector has A_m in the SOMO rows of the set columns, so
! that one product gives the whole particle block.
!
! Efficiency: every state is expanded once; per pair one dgemm writes
! the whole particle block (in place for the usual MO order C,O1,O2,V)
! and one Gram dgemm gives the hole block and the norm weight; each
! output element is written once (plus O(nmo) accumulations). OpenMP
! over pairs (disjoint contiguous output slices, pairs sorted by bra
! state) with sequential BLAS inside.
!**********************************************************************
module mrsf_density_mod

  use iso_c_binding, only: c_int
  use mrsf_constants
  use mrsf_io
  use mrsf_space, only: classify_orbitals
  use mrsf_cvsets
!$ use omp_lib

  implicit none

  real(dp), parameter, private :: f = sqrt2 - 1.0_dp

#ifdef USE_MKL
  interface
     function mkl_threads_local(nt) bind(c, name='MKL_Set_Num_Threads_Local') result(prev)
       import :: c_int
       integer(c_int), value :: nt
       integer(c_int)        :: prev
     end function mkl_threads_local
  end interface
#endif

contains

!######################################################################
! tdm_pairs: rho(:,:,ip) = <bra I_ip|E_pq|ket J_ip>, reference terms
! included (state densities for I = J with normalised vectors)
!######################################################################
  subroutine tdm_pairs(nmo1, occ1, mult, ncol1, xdim1, npairs, nb, nk, ipairs, xb, xk, rho)

    integer(is), intent(in) :: nmo1, mult, ncol1, xdim1, npairs, nb, nk
    real(dp), intent(in)    :: occ1(nmo1)
    integer(is), intent(in) :: ipairs(2,npairs)
    real(dp), intent(in)    :: xb(xdim1,nb), xk(xdim1,nk)
    real(dp), intent(out)   :: rho(nmo1,nmo1,npairs)

    integer(is), allocatable :: hmap1(:), pmap1(:), perm(:), off(:)
    real(dp), allocatable    :: Xbe(:,:,:), Xke(:,:,:), Gm(:,:), PP(:), Hb(:,:,:,:), Hk(:,:,:,:), sb(:,:), sk(:,:)
    integer(is)              :: nc1, nv1, io1, io2, nocca1, nvirb1, ip, k, I, J, nthr
    integer(c_int)           :: prev
    logical                  :: fast, par, cv

    call classify_orbitals(nmo1, occ1, nc1, nv1, hmap1, pmap1, io1, io2)
    nocca1 = nc1 + 2
    nvirb1 = nv1 + 2
    if (ncol1 /= nocca1 .and. ncol1 /= nocca1 + nset_cv*nc1) call mrsf_error('tdm_pairs: inconsistent ncol')
    cv = ncol1 > nocca1
    if (xdim1 /= nvirb1*ncol1) call mrsf_error('tdm_pairs: inconsistent xdim')

    ! usual MO order (C, O1, O2, V contiguous): particle block in place
    fast = .true.
    do k = 1, nocca1
       if (hmap1(k) /= k) fast = .false.
    enddo
    do k = 1, nvirb1
       if (pmap1(k) /= nc1 + k) fast = .false.
    enddo

    ! every state expanded once
    allocate(Xbe(nvirb1,ncol1,nb), Xke(nvirb1,ncol1,nk))
    do I = 1, nb
       call expand_ext(nc1, nvirb1, nocca1, ncol1, mult, xb(1,I), Xbe(1,1,I))
    enddo
    do J = 1, nk
       call expand_ext(nc1, nvirb1, nocca1, ncol1, mult, xk(1,J), Xke(1,1,J))
    enddo
    if (cv) then
       allocate(Hb(nv1,nc1+2,nset_cv,nb), Hk(nv1,nc1+2,nset_cv,nk), sb(nset_cv,nb), sk(nset_cv,nk))
       do I = 1, nb
          call hole_sets(nc1, nv1, mult, xb(1,I), Hb(1,1,1,I), sb(1,I))
       enddo
       do J = 1, nk
          call hole_sets(nc1, nv1, mult, xk(1,J), Hk(1,1,1,J), sk(1,J))
       enddo
    endif

    ! pairs sorted by bra state (stable counting sort): consecutive pairs
    ! of a thread reuse the bra expansion from cache
    allocate(off(nb+1), perm(npairs))
    off = 0
    do ip = 1, npairs
       I = ipairs(1,ip)
       J = ipairs(2,ip)
       if (I < 1 .or. I > nb .or. J < 1 .or. J > nk) &
            call mrsf_error('tdm_pairs: state index out of range')
       off(I+1) = off(I+1) + 1
    enddo
    do I = 1, nb
       off(I+1) = off(I+1) + off(I)
    enddo
    do ip = 1, npairs
       I = ipairs(1,ip)
       off(I) = off(I) + 1
       perm(off(I)) = ip
    enddo

    ! OpenMP over pairs with sequential BLAS inside; a single pair (or
    ! fewer pairs than threads) uses threaded BLAS instead
    nthr = 1
!$  nthr = omp_get_max_threads()
    par = (nthr > 1) .and. (npairs >= nthr)

    !$omp parallel if(par) default(shared) private(k, ip, I, J, Gm, PP, prev)
#ifdef USE_MKL
    if (par) prev = mkl_threads_local(1_c_int)
#endif
    allocate(Gm(nocca1,nocca1))
    if (fast) then
       allocate(PP(1))
    else
       allocate(PP(nvirb1*nvirb1))
    endif
    !$omp do schedule(static)
    do k = 1, npairs
       ip = perm(k)
       I  = ipairs(1,ip)
       J  = ipairs(2,ip)
       call pair_tdm(nmo1, nc1, nv1, nocca1, nvirb1, ncol1, fast, hmap1, pmap1, occ1, &
            Xbe(1,1,I), Xke(1,1,J), Gm, PP, rho(1,1,ip))
       if (cv) call pair_sets(nmo1, nc1, nv1, nocca1, nvirb1, hmap1, pmap1, &
            Hb(1,1,1,I), Hk(1,1,1,J), sb(1,I), sk(1,J), Gm, rho(1,1,ip))
    enddo
    !$omp end do
    deallocate(Gm, PP)
#ifdef USE_MKL
    if (par) prev = mkl_threads_local(0_c_int)
#endif
    !$omp end parallel

    deallocate(hmap1, pmap1, perm, off, Xbe, Xke)
    if (cv) deallocate(Hb, Hk, sb, sk)

  end subroutine tdm_pairs

!######################################################################
! pair_tdm: rho_ip = <I|E_pq|J> for one pair of expanded vectors; with
! C -> V sets only their particle block is added here (see pair_sets)
!######################################################################
  subroutine pair_tdm(nmo1, nc1, nv1, nocca1, nvirb1, ncol1, fast, hmap1, pmap1, occ1, XI, XJ, Gm, PP, rho_ip)

    integer(is), intent(in) :: nmo1, nc1, nv1, nocca1, nvirb1, ncol1
    logical, intent(in)     :: fast
    integer(is), intent(in) :: hmap1(nocca1), pmap1(nvirb1)
    real(dp), intent(in)    :: occ1(nmo1)
    real(dp), intent(in)    :: XI(nvirb1,ncol1), XJ(nvirb1,ncol1)
    real(dp), intent(inout) :: Gm(nocca1,nocca1), PP(*)
    real(dp), intent(inout) :: rho_ip(nmo1,nmo1)

    integer(is) :: i, j, p, hO1
    real(dp)    :: xx

    hO1 = nc1 + 1

    ! particle block, written once: in place for the usual MO order (the
    ! rest of the slice is zeroed first), else through a scratch block
    if (fast) then
       rho_ip(1:nc1,:) = 0.0_dp
       rho_ip(nc1+1:nmo1,1:nc1) = 0.0_dp
       call pblock(nv1, nocca1, nvirb1, ncol1, XI, XJ, rho_ip(nc1+1,nc1+1), nmo1)
    else
       rho_ip = 0.0_dp
       call pblock(nv1, nocca1, nvirb1, ncol1, XI, XJ, PP, nvirb1)
       call scatter_pp(nmo1, nvirb1, pmap1, PP, rho_ip)
    endif

    ! Gram matrix Gm(r,s) = sum_a XJ(a,r) XI(a,s)
    call dgemm('T','N', nocca1, nocca1, nvirb1, 1.0_dp, XJ, nvirb1, XI, nvirb1, 0.0_dp, Gm, nocca1)
    xx = 0.0_dp
    do i = 1, nocca1
       xx = xx + Gm(i,i)
    enddo

    ! sqrt2 terms of the hole block (C x O and O x C, rows 1:2 only)
    if (nc1 > 0) then
       call dgemm('T','N', nc1, 2, 2, f, XJ(1,1), nvirb1, XI(1,hO1), nvirb1, 1.0_dp, Gm(1,hO1), nocca1)
       call dgemm('T','N', 2, nc1, 2, f, XJ(1,hO1), nvirb1, XI(1,1), nvirb1, 1.0_dp, Gm(hO1,1), nocca1)
    endif

    ! hole block
    do j = 1, nocca1
       do i = 1, nocca1
          rho_ip(hmap1(i),hmap1(j)) = rho_ip(hmap1(i),hmap1(j)) - Gm(i,j)
       enddo
    enddo

    ! norm-weighted reference density
    do p = 1, nmo1
       rho_ip(p,p) = rho_ip(p,p) + xx*occ1(p)
    enddo

  end subroutine pair_tdm

!######################################################################
! pblock: particle block T(a,b) of one pair (leading dimension ldT)
!######################################################################
  subroutine pblock(nv1, nocca1, nvirb1, ncol1, XI, XJ, T, ldT)

    integer(is), intent(in) :: nv1, nocca1, nvirb1, ncol1, ldT
    real(dp), intent(in)    :: XI(nvirb1,ncol1), XJ(nvirb1,ncol1)
    real(dp), intent(inout) :: T(ldT,*)
    integer(is)             :: hO1

    hO1 = nocca1 - 1
    call dgemm('N','T', nvirb1, nvirb1, ncol1, 1.0_dp, XI, nvirb1, XJ, nvirb1, 0.0_dp, T, ldT)
    ! the SOMO rows of the C -> V sets do not couple with each other
    if (ncol1 > nocca1) call dgemm('N','T', 2, 2, ncol1-nocca1, -1.0_dp, XI(1,nocca1+1), nvirb1, &
         XJ(1,nocca1+1), nvirb1, 1.0_dp, T, ldT)
    if (nv1 > 0) then
       ! sqrt2 on the OO x non-OO cross terms (hole columns O1, O2)
       call dgemm('N','T', 2, nv1, 2, f, XI(1,hO1), nvirb1, XJ(3,hO1), nvirb1, 1.0_dp, T(1,3), ldT)
       call dgemm('N','T', nv1, 2, 2, f, XI(3,hO1), nvirb1, XJ(1,hO1), nvirb1, 1.0_dp, T(3,1), ldT)
    endif

  end subroutine pblock

!######################################################################
! scatter_pp: rho(pmap(a), pmap(b)) += PP(a,b) (general MO order)
!######################################################################
  subroutine scatter_pp(nmo1, nvirb1, pmap1, PP, rho_ip)

    integer(is), intent(in) :: nmo1, nvirb1, pmap1(nvirb1)
    real(dp), intent(in)    :: PP(nvirb1,nvirb1)
    real(dp), intent(inout) :: rho_ip(nmo1,nmo1)
    integer(is)             :: a, b

    do b = 1, nvirb1
       do a = 1, nvirb1
          rho_ip(pmap1(a),pmap1(b)) = rho_ip(pmap1(a),pmap1(b)) + PP(a,b)
       enddo
    enddo

  end subroutine scatter_pp

!######################################################################
! expand_one: compressed MRSF vector -> expanded X(nvirb,nocca) (used by
! the overlap module)
!######################################################################
  subroutine expand_one(nc1, nvirb1, nocca1, mult, xin, Xe)

    integer(is), intent(in) :: nc1, nvirb1, nocca1, mult
    real(dp), intent(in)    :: xin(nvirb1,nocca1)
    real(dp), intent(out)   :: Xe(nvirb1,nocca1)

    call expand_ext(nc1, nvirb1, nocca1, nocca1, mult, xin, Xe)

  end subroutine expand_one

!######################################################################
! expand_ext: compressed vector -> expanded X(nvirb,ncol): OO slots
! unfolded on the MRSF columns, the C -> O partners A_m in the SOMO rows
! of the C -> V sets
!######################################################################
  subroutine expand_ext(nc1, nvirb1, nocca1, ncol1, mult, xin, Xe)

    integer(is), intent(in) :: nc1, nvirb1, nocca1, ncol1, mult
    real(dp), intent(in)    :: xin(nvirb1,ncol1)
    real(dp), intent(out)   :: Xe(nvirb1,ncol1)
    real(dp)                :: xoo, ta(2,2,mset), tb(2,2,mset), tfp(3,mset)
    integer(is)             :: m, j0

    Xe = xin
    xoo = xin(1,nc1+1)
    Xe(1,nc1+1) = xoo * isqrt2
    if (mult == 1) then
       Xe(2,nc1+2) = -xoo * isqrt2
    else
       Xe(2,nc1+2) = xoo * isqrt2
       Xe(1,nc1+2) = 0.0_dp
       Xe(2,nc1+1) = 0.0_dp
    endif
    if (ncol1 > nocca1) then
       call cv_embedding(mult, ta, tb, tfp)
       do m = 1, nset_cv
          j0 = nocca1 + (m-1)*nc1
          Xe(1:2,j0+1:j0+nc1) = matmul(ta(:,:,m), xin(1:2,1:nc1))
       enddo
    endif

  end subroutine expand_ext

!######################################################################
! hole_sets: [y_m, B_m] and the factors s_m of the pair slots of one
! vector with C -> V sets
!######################################################################
  subroutine hole_sets(nc1, nv1, mult, xin, H, s)

    integer(is), intent(in) :: nc1, nv1, mult
    real(dp), intent(in)    :: xin(nv1+2,nc1+2+nset_cv*nc1)
    real(dp), intent(out)   :: H(nv1,nc1+2,nset_cv), s(nset_cv)
    real(dp)                :: ta(2,2,mset), tb(2,2,mset), tfp(3,mset), xp(3)
    integer(is)             :: m, j0

    call cv_embedding(mult, ta, tb, tfp)
    xp = (/ xin(1,nc1+1), xin(1,nc1+2), xin(2,nc1+1) /)
    do m = 1, nset_cv
       j0 = nc1 + 2 + (m-1)*nc1
       H(:,1:nc1,m) = xin(3:nv1+2,j0+1:j0+nc1)
       H(:,nc1+1:nc1+2,m) = matmul(xin(3:nv1+2,nc1+1:nc1+2), transpose(tb(:,:,m)))
       s(m) = dot_product(tfp(:,m), xp)
    enddo

  end subroutine hole_sets

!######################################################################
! pair_sets: contributions of the C -> V sets without the particle block
!######################################################################
  subroutine pair_sets(nmo1, nc1, nv1, nocca1, nvirb1, hmap1, pmap1, HI, HJ, sI, sJ, Gm, rho_ip)

    integer(is), intent(in) :: nmo1, nc1, nv1, nocca1, nvirb1, hmap1(nocca1), pmap1(nvirb1)
    real(dp), intent(in)    :: HI(nv1,nocca1,nset_cv), HJ(nv1,nocca1,nset_cv), sI(nset_cv), sJ(nset_cv)
    real(dp), intent(inout) :: Gm(nocca1,nocca1), rho_ip(nmo1,nmo1)
    real(dp)                :: yn(nset_cv,nset_cv), y1, y2
    integer(is)             :: i, j, m, n, a, p, o1, o2

    if (nv1 == 0) return
    do n = 1, nset_cv
       do m = 1, nset_cv
          yn(m,n) = 0.0_dp
          if (m /= n .and. (m == sT .or. n == sT)) cycle
          do i = 1, nc1
             yn(m,n) = yn(m,n) + dot_product(HI(:,i,m), HJ(:,i,n))
          enddo
       enddo
    enddo

    ! occupations of the core orbitals and the SOMO block
    y1 = yn(sS,sS) + yn(sT,sT)
    y2 = yn(sG,sG) + yn(sD,sD) + y1
    o1 = hmap1(nc1+1); o2 = hmap1(nc1+2)
    do i = 1, nc1
       rho_ip(hmap1(i),hmap1(i)) = rho_ip(hmap1(i),hmap1(i)) + 2.0_dp*y2
    enddo
    rho_ip(o1,o1) = rho_ip(o1,o1) + 2.0_dp*yn(sG,sG) + y1
    rho_ip(o2,o2) = rho_ip(o2,o2) + 2.0_dp*yn(sD,sD) + y1
    rho_ip(o1,o2) = rho_ip(o1,o2) + sqrt2*(yn(sS,sD) - yn(sG,sS))
    rho_ip(o2,o1) = rho_ip(o2,o1) + sqrt2*(yn(sD,sS) - yn(sS,sG))

    ! hole block
    Gm = 0.0_dp
    do m = 1, nset_cv
       call dgemm('T','N', nocca1, nocca1, nv1, 1.0_dp, HJ(1,1,m), nv1, HI(1,1,m), nv1, 1.0_dp, Gm, nocca1)
    enddo
    Gm(nc1+1:nc1+2,nc1+1:nc1+2) = 0.0_dp
    do j = 1, nocca1
       do i = 1, nocca1
          rho_ip(hmap1(i),hmap1(j)) = rho_ip(hmap1(i),hmap1(j)) - Gm(i,j)
       enddo
    enddo

    ! pair slots
    do m = 1, nset_cv
       if (sI(m) == 0.0_dp .and. sJ(m) == 0.0_dp) cycle
       do i = 1, nc1
          p = hmap1(i)
          do a = 1, nv1
             rho_ip(p,pmap1(2+a)) = rho_ip(p,pmap1(2+a)) + sI(m)*HJ(a,i,m)
             rho_ip(pmap1(2+a),p) = rho_ip(pmap1(2+a),p) + sJ(m)*HI(a,i,m)
          enddo
       enddo
    enddo

  end subroutine pair_sets

end module mrsf_density_mod
