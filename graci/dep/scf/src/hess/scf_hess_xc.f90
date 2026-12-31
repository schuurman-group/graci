!**********************************************************************
! scf_hess_xc: exchange-correlation part of the nuclear Hessian (LDA,
! GGA; closed and open shell) in one pass over the grid of scf_grid:
! the terms of T^xy that contain the functional and the XC part of b^x
! (scf_hess). The points move with their atoms and the weights with the
! partition; without that (resp = .false.) the grid is fixed.
!
! For a displacement x = (A,a) the functions change by
!   phi^x_c(g,m) = (delta_own(g),A - delta_atom(m),A) d_a d_c phi_m ,
! c = 0: value, 1-3: gradient. With psi = phi X, X^x = X U^x:
!   psi^x_c = phi^x_c X + psi_c U^x,   r^x: first-order densities
!   u^x_c   = w f r^x + w^x v          first-order potentials
!   T^xy = r^x w f r^y                                              (tf)
!        + w^x v.r^y + transpose                                    (tw)
!        + 2 sum_i [(a^x - v_0 psi^x_0/2) psi^y_0 + transpose]      (tv)
!        + 2 sum_gm d_a d_b (phi_m, grad phi_m) terms, both functions
!          of the second order from the same atom                   (hv)
!   b^x/2 = phi_0^T (a^x + sum_c u^x_c psi_c)
!         + sum_{c>0} phi_c^T (v_c psi^x_0 + u^x_c psi_0)           (bx)
!         + phi^x_0^T t_0 + sum_{c>0} phi^x_c^T v_c psi_0           (gs)
! with a^x = sum_c v_c psi^x_c, t_0 = sum_c v_c psi_c and the potentials
! of the class (closed, open) of the orbital. The last line has no
! first-order orbitals; it is added to the skeleton array gs of
! scf_hess_first, from which T^xy takes its product with U^y.
! The weight response needs in addition q(g) = rho exc (libgrid).
!
! Symmetry: displacements, functions and orbitals are combined to
! symmetry-adapted ones (blocks of scf_resp_blocks); every sum over the
! grid then has a totally symmetric integrand and may run over the
! unique points with the orbit sizes in the weights. gs and hv are
! skeletons, to be projected. Without symmetry there is one block.
!
! Per grid block (np points, sorted by the atoms that own them):
!   sweep 1  functions up to second derivatives in chunks of one atom:
!            psi_c, d_a psi_c and the part of every atom, P(np,c,A,i);
!   then     one orbital after the other: psi^x (np,c,x) of all
!            displacements from P(:,:,:,i), their part of r^x, a^x and
!            psi^x_0, kept as Q(np, 2, x, i); then u^x;
!   sweep 2  functions up to third derivatives, about 24 columns at a
!            time: hv and gs; values and gradients are collected as
!            symmetry-adapted functions in buffers of up to nbuf columns,
!            which are multiplied with all displacements at once
!            (multiply). Q and b^x are stored by the irrep of the
!            function, so that this is one product per irrep.
! Two forms of the last step (GGA):
!   split    [phi_0; sum v_c phi_c]^T [a + u psi; psi^x_0], and per
!            displacement (sum_c u^x_c phi_c)^T psi_0: 6 np n_i flops per
!            function and displacement;
!   stacked  [phi_0; phi_x; phi_y; phi_z]^T [..4 components..]: 8 np n_i
!            flops, one matrix product; used for short orbital blocks. Its
!            right-hand side is made per irrep of the functions in a
!            buffer that stays in the second-level cache.
!**********************************************************************
module scf_hess_xc

  use scf_constants
  use scf_io
  use scf_gto
  use scf_xc
  use scf_grid, only: nbk, ngrid, nblk, grx => gx, gry => gy, grz => gz, gw, bbeg, bend
  use scf_resp_blocks
  !$ use omp_lib

  implicit none

  integer(is), parameter :: ncol1 = 48, ncol2 = 24   ! AO columns per chunk in the sweeps
  integer(is), parameter :: nbuf = 96                ! columns of the buffers per irrep
  integer(is), parameter :: split_min = 10           ! orbitals per irrep from which 'split' is used

  ! component of d_a d_b (AO components 5-10) and of d_a (component c)
  integer(is), parameter, private :: hid(3,3) = reshape([5, 6, 7, 6, 8, 9, 7, 9, 10], [3, 3])
  integer(is), parameter, private :: dcomp(3,4) = reshape([2, 3, 4, 5, 6, 7, 6, 8, 9, 7, 9, 10], [3, 4])
  ! pairs (a,b) of the six second derivatives and the component of
  ! d_k d_a d_b
  integer(is), parameter, private :: pab(2,6) = reshape([1,1, 1,2, 1,3, 2,2, 2,3, 3,3], [2, 6])
  integer(is), parameter, private :: tid3(3,6) = reshape([11, 12, 13, 12, 14, 15, 13, 15, 16, 14, 17, 18, &
       15, 18, 19, 16, 19, 20], [3, 6])

  external :: dgemm
  private  :: dgemm

contains

!######################################################################
! hess_xc: X(nao,ka): occupied orbitals, closed ones first; own: owner of
! every point (0: none); w1(3 natm,ngrid): first derivatives of the
! weights (resp only; with the orbit sizes if the grid is a skeleton);
! hn, hidx, hcoef: symmetry-adapted displacements, hu: U^x (scf_hess);
! gs(nao,ka,3 natm) is added to; bx(G,g)%a(m,k,x) is allocated here;
! tw, tf, tv(3 natm,3 natm) in the symmetry-adapted displacements,
! numbered irrep after irrep; hv(3,natm,3,natm); q(ngrid); exc = E_xc;
! ts: thread sums of 1 AO evaluation, 2 products of sweep 1, 3
! first-order densities and potentials, 4 second-order terms and gs, 5
! b^x
!######################################################################
  subroutine hess_xc(natm, X, own, resp, w1, hn, hidx, hcoef, hu, gs, bx, tw, tf, tv, hv, q, exc, ts)

    integer(is), intent(in)   :: natm, own(ngrid), hn(8), hidx(3*natm,8)
    real(dp), intent(in)      :: X(rb_nao,rb_ka), w1(3*natm,*), hcoef(3*natm,8)
    logical, intent(in)       :: resp
    type(r3_t), intent(in)    :: hu(8,8)
    real(dp), intent(inout)   :: gs(rb_nao,rb_ka,3*natm)
    type(r3_t), intent(inout) :: bx(8,8)
    real(dp), intent(out)     :: tw(3*natm,3*natm), tf(3*natm,3*natm), tv(3*natm,3*natm)
    real(dp), intent(out)     :: hv(3,natm,3,natm), q(ngrid), exc, ts(5)

    logical     :: gga, pol, split, stacked
    integer(is) :: nao, ka, kb, n3, nc, nca, ndv, ncb, d1, d2, nsp, nt, tid
    integer(is) :: g, h, i, k, m, a, b, c, iblk, g0, np, ns, nsig, ish, mcol, t, y
    integer(ib) :: nbt, j0, n8
    integer(is), allocatable :: pm(:), ip(:), xo(:), nsx(:), sx(:,:)
    real(dp), allocatable    :: scx(:,:)
    logical, allocatable     :: cl(:)
    integer(is)              :: so(8,8,2), sn(8,2), sm(9), io(9)
    integer(ib)              :: bo(8)
    type(r3_t)               :: ut(8,8)
    real(dp), allocatable    :: btt(:,:), gtt(:,:,:,:), s6(:,:,:)
    real(dp)                 :: s

    ! private to the threads
    logical, allocatable     :: keep(:), hasP(:)
    integer(is), allocatable :: sl(:), idx(:), cat(:), pos(:,:), lst(:,:)
    real(dp), allocatable    :: Xs(:), Xi(:), ao(:), psi(:), P(:), pk(:), Qx(:), rs(:), fs(:), vr(:), Wx(:), uc(:), uo(:)
    real(dp), allocatable    :: t0(:), pc(:), M0(:), Rc(:), Ro(:), yc(:), yo(:), BB(:), bf(:), Fc(:), Fo(:), Vl(:), Qs(:)
    real(dp), allocatable    :: s6l(:,:,:), twl(:,:), tfl(:,:), tvl(:,:)
    real(dp)                 :: exl, tl(5)

    nao = rb_nao; ka = rb_ka; kb = rb_kb
    n3 = 3*natm
    gga = xc_fam == 2
    pol = xc_nspin == 2
    nsp = 1
    if (pol) nsp = 2
    if (gga) then
       nc = 4; nca = 10; ncb = 20; d1 = 2
    else
       nc = 1; nca = 4; ncb = 10; d1 = 1
    endif
    ndv = nca - 1
    d2 = d1 + 1
    split = gga .and. maxval(rb_no(1:nir)) >= split_min
    stacked = gga .and. .not. split

    ! orbitals irrep after irrep: pm(position) = column of X, ip its inverse
    allocate(pm(ka), ip(ka), cl(ka), xo(nir+1), nsx(n3), sx(8,n3), scx(8,n3))
    call rb_sequence(io, pm, cl)
    do i = 1, ka
       ip(pm(i)) = i
    enddo
    ! displacements irrep after irrep and their Cartesian components
    xo(1) = 0
    nsx = 0
    do g = 1, nir
       do k = 1, n3
          if (hidx(k,g) == 0) cycle
          m = xo(g) + hidx(k,g)
          nsx(m) = nsx(m) + 1
          sx(nsx(m),m) = k
          scx(nsx(m),m) = hcoef(k,g)
       enddo
       xo(g+1) = xo(g) + hn(g)
    enddo
    ! columns (displacement, orbital) of Q and b^x, grouped by the irrep of
    ! the functions
    call rb_columns(hn, so, sn, sm)
    nbt = 0
    do k = 1, nir
       bo(k) = nbt
       nbt = nbt + int(rb_fn(k),ib)*int(sn(k,1)+sn(k,2),ib)
    enddo
    ! U^x as (orbital, displacement, orbital)
    do g = 1, nir
       do h = 1, nir
          m = rb_no(prd(g,h))
          if (m == 0 .or. rb_no(h) == 0 .or. hn(g) == 0) cycle
          allocate(ut(g,h)%a(m,hn(g),rb_no(h)))
          do i = 1, rb_no(h)
             ut(g,h)%a(:,:,i) = hu(g,h)%a(:,i,:)
          enddo
       enddo
    enddo

    mcol = ncol1
    do ish = 1, nbas_b
       mcol = max(mcol, aoloc_b(ish+1) - aoloc_b(ish))
    enddo
    nt = 1
    !$ nt = omp_get_max_threads()
    allocate(btt(max(nbt,1_ib),nt), gtt(nao,ka,n3,nt), s6(6,0:natm,natm))
    tw = 0.0_dp; tf = 0.0_dp; tv = 0.0_dp; s6 = 0.0_dp
    exc = 0.0_dp; ts = 0.0_dp

    !$omp parallel private(tid, iblk, g0, np, ns, nsig, ish, k, t, y, j0, keep, hasP, sl, idx, cat, pos, lst, Xs, Xi, ao, &
    !$omp&   psi, P, pk, Qx, rs, fs, vr, Wx, uc, uo, t0, pc, M0, Rc, Ro, yc, yo, BB, bf, Fc, Fo, Vl, Qs, s6l, twl, tfl, &
    !$omp&   tvl, exl, tl)
    !$omp single
    nt = 1
    !$ nt = omp_get_num_threads()
    !$omp end single
    tid = 1
    !$ tid = omp_get_thread_num() + 1
    call blas_sequential()
    allocate(keep(nbas_b), hasP(natm), sl(nbas_b), idx(nao), cat(mcol), pos(nao,nir), lst(nbuf+mcol,nir))
    allocate(Xs(nao*ka), Xi(nao*ka), ao(max(nbk*mcol*nca, nbk*max(ncol2,mcol)*ncb)), psi(nbk*nca*ka), &
         P(nbk*ndv*natm*ka), pk(nbk*nc*(n3+ka)), Qx(nbk*2*n3*ka), rs(nbk*nc*nsp*n3), fs(nbk*nc*nsp*n3), &
         vr(nbk*n3), Wx(nbk*n3), uc(nbk*nc*n3), uo(nbk*nc*n3))
    allocate(t0(nbk*ka), pc(nbk*ka), M0(nbk*mcol), Rc(nbk*mcol), Ro(nbk*mcol), yc(nbk*mcol*3), yo(nbk*mcol*3), &
         BB(3*mcol*ka), bf(nbk*nc*(nbuf+mcol)*nir), Fc(2*nbk*(nbuf+mcol)), Fo(2*nbk*(nbuf+mcol)))
    allocate(Vl((nbuf+mcol)*maxval(sn(1:nir,1)+sn(1:nir,2))))
    if (stacked) then
       allocate(Qs(nbk*4*maxval(sn(1:nir,1)+sn(1:nir,2))))
    else
       allocate(Qs(1))
    endif
    allocate(s6l(6,0:natm,natm), twl(n3,n3), tfl(n3,n3), tvl(n3,n3))
    btt(:,tid) = 0.0_dp
    gtt(:,:,:,tid) = 0.0_dp
    s6l = 0.0_dp; twl = 0.0_dp; tfl = 0.0_dp; tvl = 0.0_dp
    exl = 0.0_dp; tl = 0.0_dp
    pos = 0
    !$omp do schedule(dynamic)
    do iblk = 1, nblk
       g0 = bbeg(iblk)
       np = bend(iblk) - g0 + 1
       call gto_screen(np, grx(g0), gry(g0), grz(g0), keep, 3_is)
       ns = 0
       nsig = 0
       do ish = 1, nbas_b
          if (keep(ish)) then
             ns = ns + 1
             sl(ns) = ish
             do k = aoloc_b(ish)+1, aoloc_b(ish+1)
                nsig = nsig + 1
                idx(nsig) = k
             enddo
          endif
       enddo
       if (nsig == 0) then
          q(g0:g0+np-1) = 0.0_dp
          cycle
       endif
       call kern(np, g0, ns, nsig, sl, idx, cat, hasP, pos, lst, Xs, Xi, ao, psi, P, pk, Qx, rs, fs, vr, Wx, uc, uo, &
            t0, pc, M0, Rc, Ro, yc, yo, BB, bf, Fc, Fo, Vl, Qs, btt(1,tid), gtt(1,1,1,tid), s6l, twl, tfl, tvl, exl, tl)
    enddo
    !$omp end do
    !$omp critical (hessxc_sum)
    s6 = s6 + s6l
    tw = tw + twl
    tf = tf + tfl
    tv = tv + tvl
    exc = exc + exl
    ts = ts + tl
    !$omp end critical (hessxc_sum)
    deallocate(keep, hasP, sl, idx, cat, pos, lst, Xs, Xi, ao, psi, P, pk, Qx, rs, fs, vr, Wx, uc, uo, t0, pc, M0, &
         Rc, Ro, yc, yo, BB, bf, Fc, Fo, Vl, Qs, s6l, twl, tfl, tvl)
    call blas_restore()
    !$omp barrier
    !$omp do schedule(static)
    do y = 1, n3
       do t = 1, nt
          gs(:,:,y) = gs(:,:,y) + gtt(:,:,y,t)
       enddo
    enddo
    !$omp end do
    !$omp do schedule(static)
    do j0 = 1, nbt, 4096
       do t = 2, nt
          btt(j0:min(nbt,j0+4095),1) = btt(j0:min(nbt,j0+4095),1) + btt(j0:min(nbt,j0+4095),t)
       enddo
    enddo
    !$omp end do
    !$omp end parallel
    deallocate(gtt)

    ! b^x as (function, orbital, displacement)
    do g = 1, nir
       do h = 1, nir
          m = rb_fn(prd(g,h))
          allocate(bx(g,h)%a(max(m,1),max(rb_no(h),1),max(hn(g),1)))
          if (m == 0 .or. rb_no(h) == 0 .or. hn(g) == 0) cycle
          !$omp parallel do private(y, i, k, c, n8) schedule(static) if(nir == 1)
          do y = 1, hn(g)
             do i = 1, rb_no(h)
                k = i - rb_nc(h)
                c = 2
                if (k <= 0) then
                   k = i
                   c = 1
                endif
                n8 = bo(prd(g,h)) + int(m,ib)*int(so(g,h,c)-sm(prd(g,h)) + y-1 + hn(g)*(k-1),ib)
                bx(g,h)%a(:,i,y) = btt(n8+1:n8+m,1)
             enddo
          enddo
          !$omp end parallel do
       enddo
    enddo
    deallocate(btt)

    ! symmetric parts
    do y = 1, n3
       do k = 1, y
          s = tw(k,y) + tw(y,k)
          tw(k,y) = s; tw(y,k) = s
          s = tv(k,y) + tv(y,k)
          tv(k,y) = s; tv(y,k) = s
          s = 0.5_dp*(tf(k,y) + tf(y,k))
          tf(k,y) = s; tf(y,k) = s
       enddo
    enddo
    ! second-order functions: atom B of the function, owner A of the point
    hv = 0.0_dp
    do b = 1, natm
       do a = 0, natm
          if (a == b) cycle
          do c = 1, 6
             s = 2.0_dp*s6(c,a,b)
             call add_ab(b, b, c, s)
             if (a > 0) then
                call add_ab(a, a, c, s)
                call add_ab(a, b, c, -s)
                call add_ab(b, a, c, -s)
             endif
          enddo
       enddo
    enddo
    deallocate(s6, pm, ip, cl, xo, nsx, sx, scx)

  contains

    subroutine add_ab(a1, b1, c1, s1)
      integer(is), intent(in) :: a1, b1, c1
      real(dp), intent(in)    :: s1
      integer(is) :: x1, x2
      x1 = pab(1,c1); x2 = pab(2,c1)
      hv(x1,a1,x2,b1) = hv(x1,a1,x2,b1) + s1
      if (x1 /= x2) hv(x2,a1,x1,b1) = hv(x2,a1,x1,b1) + s1
    end subroutine add_ab

    ! the chunk of shells that starts at position s0 of the list: whole
    ! shells up to ncmax columns (one: of one atom only)
    subroutine next_chunk(ns1, sl1, s0, ncmax, one, s1, ncol)
      integer(is), intent(in)  :: ns1, sl1(ns1), s0, ncmax
      logical, intent(in)      :: one
      integer(is), intent(out) :: s1, ncol
      integer(is) :: n
      s1 = s0
      ncol = aoloc_b(sl1(s0)+1) - aoloc_b(sl1(s0))
      do while (s1 < ns1)
         if (one .and. sh_atm(sl1(s1+1)) /= sh_atm(sl1(s0))) exit
         n = aoloc_b(sl1(s1+1)+1) - aoloc_b(sl1(s1+1))
         if (ncol + n > ncmax) exit
         s1 = s1 + 1
         ncol = ncol + n
      enddo
    end subroutine next_chunk

    ! one block of points
    subroutine kern(np1, g01, ns1, nsig1, sl1, idx1, cat1, hasP1, pos1, lst1, Xs1, Xi1, ao1, psi1, P1, pk1, Q1, rs1, &
         fs1, vr1, Wx1, uc1, uo1, t01, pc1, M01, Rc1, Ro1, yc1, yo1, BB1, bf1, Fc1, Fo1, Vl1, Qs1, bt1, gt1, s61, tw1, &
         tf1, tv1, ex1, tl1)
      integer(is), intent(in)    :: np1, g01, ns1, nsig1, sl1(ns1), idx1(nsig1)
      integer(is), intent(inout) :: cat1(*), pos1(nao,nir), lst1(nbuf+mcol,nir)
      logical, intent(inout)     :: hasP1(natm)
      real(dp), intent(inout)    :: Xs1(nsig1,ka), Xi1(nsig1,ka), ao1(*), psi1(np1,nca,ka), P1(np1,ndv,natm,ka)
      real(dp), intent(inout)    :: pk1(*), Q1(np1,2,*), rs1(np1,nc,nsp,n3), fs1(np1,nc,nsp,n3)
      real(dp), intent(inout)    :: vr1(np1,n3), Wx1(np1,n3), uc1(np1,nc,n3), uo1(np1,nc,n3)
      real(dp), intent(inout)    :: t01(np1,ka), pc1(np1,ka), M01(*), Rc1(*), Ro1(*), yc1(*), yo1(*), BB1(*)
      real(dp), intent(inout)    :: bf1(np1,nc,nbuf+mcol,nir), Fc1(*), Fo1(*), Vl1(*), Qs1(*), bt1(*), gt1(nao,ka,n3)
      real(dp), intent(inout)    :: s61(6,0:natm,natm), tw1(n3,n3), tf1(n3,n3), tv1(n3,n3), ex1, tl1(5)

      real(dp)    :: x1(np1), y1(np1), z1(np1), w(np1), one(np1), eq1(np1), exd
      real(dp)    :: ra(np1,4), rb(np1,4), va(np1,4), vb(np1,4), Vc(np1,4), Vo(np1,4), fx(np1,18)
      integer(is) :: po(np1), nr, rat(np1), r1(np1), r2(np1)
      integer(is) :: i, j, c1, c2, s0, s1, ncol, c0, a1, m1, n, gm, gg, irr, nb1(8), ix
      real(dp)    :: tb, beta

      ! points sorted by their atoms: ranges r1..r2 of the atom rat (0: no
      ! motion)
      nr = 0
      n = 0
      if (resp) then
         po = 0
         do i = 1, np1
            a1 = own(g01-1+i)
            do j = 1, nr
               if (rat(j) == a1) exit
            enddo
            if (j <= nr) cycle
            nr = nr + 1
            rat(nr) = a1
            r1(nr) = n + 1
            do j = i, np1
               if (own(g01-1+j) == a1) then
                  n = n + 1
                  po(n) = g01 - 1 + j
               endif
            enddo
            r2(nr) = n
         enddo
      else
         nr = 1
         rat(1) = 0; r1(1) = 1; r2(1) = np1
         do i = 1, np1
            po(i) = g01 - 1 + i
         enddo
      endif
      do i = 1, np1
         x1(i) = grx(po(i)); y1(i) = gry(po(i)); z1(i) = grz(po(i)); w(i) = gw(po(i))
      enddo
      one = 1.0_dp

      do i = 1, ka
         do j = 1, nsig1
            Xs1(j,i) = X(idx1(j),i)
         enddo
      enddo
      do i = 1, ka
         Xi1(:,i) = Xs1(:,pm(i))
      enddo

      ! sweep 1
      do i = 1, ka
         psi1(:,1,i) = 0.0_dp
      enddo
      hasP1 = .false.
      s0 = 1
      c0 = 0
      do while (s0 <= ns1)
         call next_chunk(ns1, sl1, s0, ncol1, .true., s1, ncol)
         tb = wall_time()
         call gto_eval2(np1, x1, y1, z1, s1-s0+1, sl1(s0), d1, np1, ncol, ao1)
         tl1(1) = tl1(1) + wall_time() - tb
         tb = wall_time()
         a1 = sh_atm(sl1(s0))
         beta = 0.0_dp
         if (hasP1(a1)) beta = 1.0_dp
         hasP1(a1) = .true.
         call dgemm('N', 'N', np1, ka, ncol, 1.0_dp, ao1, np1, Xi1(c0+1,1), nsig1, 1.0_dp, psi1, np1*nca)
         do c1 = 1, ndv
            call dgemm('N', 'N', np1, ka, ncol, 1.0_dp, ao1(c1*np1*ncol+1), np1, Xi1(c0+1,1), nsig1, beta, &
                 P1(1,c1,a1,1), np1*ndv*natm)
         enddo
         tl1(2) = tl1(2) + wall_time() - tb
         c0 = c0 + ncol
         s0 = s1 + 1
      enddo
      tb = wall_time()
      do i = 1, ka
         psi1(:,2:nca,i) = 0.0_dp
         do a1 = 1, natm
            if (hasP1(a1)) psi1(:,2:nca,i) = psi1(:,2:nca,i) + P1(:,:,a1,i)
         enddo
      enddo

      ! densities, potentials without weights, second derivatives
      ra = 0.0_dp
      rb = 0.0_dp
      do i = 1, ka
         if (cl(i)) then
            call add_density(np1, psi1(1,1,i), rb)
         else
            call add_density(np1, psi1(1,1,i), ra)
         endif
      enddo
      ra = ra + rb
      exd = 0.0_dp
      if (pol) then
         call xc_eval_pol(np1, ra, rb, one, va, vb, exd, eq1)
         va(:,1) = 2.0_dp*va(:,1)
         vb(:,1) = 2.0_dp*vb(:,1)
         do c1 = 1, 4
            Vc(:,c1) = w*(va(:,c1) + vb(:,c1))
            Vo(:,c1) = w*va(:,c1)
         enddo
      else
         ra = 2.0_dp*ra
         call xc_eval_unpol(np1, ra, one, va, exd, eq1)
         va(:,1) = 2.0_dp*va(:,1)
         vb = 0.0_dp
         do c1 = 1, 4
            Vc(:,c1) = 2.0_dp*w*va(:,c1)
         enddo
         Vo = 0.0_dp
      endif
      call xc_second(np1, ra, rb, fx)
      do i = 1, np1
         ex1 = ex1 + w(i)*eq1(i)
         q(po(i)) = eq1(i)
      enddo

      call first_order(np1, po, w, nr, rat, r1, r2, hasP1, psi1, P1, pk1, pk1(np1*nc*n3+1), ra, rb, va, vb, Vc, Vo, fx, &
           rs1, fs1, vr1, Wx1, uc1, uo1, Q1, tw1, tf1, tv1)

      ! partners of the functions in sweep 2, orbitals in the order of X
      do j = 1, ka
         i = ip(j)
         pc1(:,j) = psi1(:,1,i)
         t01(:,j) = 0.0_dp
         do c1 = 1, nc
            if (cl(i)) then
               t01(:,j) = t01(:,j) + Vc(:,c1)*psi1(:,c1,i)
            else
               t01(:,j) = t01(:,j) + Vo(:,c1)*psi1(:,c1,i)
            endif
         enddo
      enddo
      tl1(3) = tl1(3) + wall_time() - tb

      ! sweep 2
      nb1 = 0
      s0 = 1
      c0 = 0
      do while (s0 <= ns1)
         call next_chunk(ns1, sl1, s0, ncol2, .false., s1, ncol)
         m1 = 0
         do ix = s0, s1
            n = aoloc_b(sl1(ix)+1) - aoloc_b(sl1(ix))
            cat1(m1+1:m1+n) = sh_atm(sl1(ix))
            m1 = m1 + n
         enddo
         tb = wall_time()
         call gto_eval2(np1, x1, y1, z1, s1-s0+1, sl1(s0), d2, np1, ncol, ao1)
         tl1(1) = tl1(1) + wall_time() - tb
         tb = wall_time()
         call second_order(np1, ncol, nsig1, ao1, Xs1(c0+1,1), cat1, idx1(c0+1), nr, rat, r1, r2, Vc, Vo, t01, pc1, &
              M01, Rc1, Ro1, yc1, yo1, BB1, gt1, s61)
         tl1(4) = tl1(4) + wall_time() - tb
         tb = wall_time()
         do irr = 1, nir
            do m1 = 1, ncol
               gm = rb_fidx(idx1(c0+m1),irr)
               if (gm == 0) cycle
               j = pos1(gm,irr)
               if (j == 0) then
                  nb1(irr) = nb1(irr) + 1
                  j = nb1(irr)
                  pos1(gm,irr) = j
                  lst1(j,irr) = gm
                  bf1(:,:,j,irr) = 0.0_dp
               endif
               beta = rb_fcoef(idx1(c0+m1),irr)
               do c2 = 1, nc
                  call add_col(np1, beta, ao1((c2-1)*np1*ncol+(m1-1)*np1+1), bf1(1,c2,j,irr))
               enddo
            enddo
         enddo
         if (any(nb1(1:nir) >= nbuf)) call multiply(np1, nb1, pos1, lst1, bf1, Fc1, Fo1, Vc, Vo, uc1, uo1, &
              psi1, Q1, Qs1, Vl1, bt1)
         tl1(5) = tl1(5) + wall_time() - tb
         c0 = c0 + ncol
         s0 = s1 + 1
      enddo
      tb = wall_time()
      call multiply(np1, nb1, pos1, lst1, bf1, Fc1, Fo1, Vc, Vo, uc1, uo1, psi1, Q1, Qs1, Vl1, bt1)
      tl1(5) = tl1(5) + wall_time() - tb

    end subroutine kern

    pure subroutine add_col(n, f, a1, b1)
      integer(is), intent(in) :: n
      real(dp), intent(in)    :: f, a1(n)
      real(dp), intent(inout) :: b1(n)
      b1 = b1 + f*a1
    end subroutine add_col

    ! psi_0 psi_0 and 2 psi_0 psi_c
    pure subroutine add_density(np1, p, r)
      integer(is), intent(in) :: np1
      real(dp), intent(in)    :: p(np1,nca)
      real(dp), intent(inout) :: r(np1,4)
      integer(is) :: c1
      r(:,1) = r(:,1) + p(:,1)*p(:,1)
      do c1 = 2, nc
         r(:,c1) = r(:,c1) + 2.0_dp*p(:,1)*p(:,c1)
      enddo
    end subroutine add_density

    ! psi^x, r^x, u^x, their products (tw, tf, tv) and the partners Q of
    ! the functions in b^x
    subroutine first_order(np1, po, w, nr, rat, r1, r2, hasP1, psi1, P1, pk1, p4, ra, rb, va, vb, Vc, Vo, fx, &
         rs1, fs1, vr1, Wx1, uc1, uo1, Q1, tw1, tf1, tv1)
      integer(is), intent(in) :: np1, po(np1), nr, rat(nr), r1(nr), r2(nr)
      logical, intent(in)     :: hasP1(natm)
      real(dp), intent(in)    :: w(np1), psi1(np1,nca,ka), P1(np1,ndv,natm,ka), ra(np1,4), rb(np1,4)
      real(dp), intent(in)    :: va(np1,4), vb(np1,4), Vc(np1,4), Vo(np1,4), fx(np1,*)
      real(dp), intent(inout) :: pk1(np1,nc,n3), p4(np1,nc,ka), rs1(np1,nc,nsp,n3), fs1(np1,nc,nsp,n3)
      real(dp), intent(inout) :: vr1(np1,n3), Wx1(np1,n3), uc1(np1,nc,n3), uo1(np1,nc,n3), Q1(np1,2,*)
      real(dp), intent(inout) :: tw1(n3,n3), tf1(n3,n3), tv1(n3,n3)
      real(dp)    :: dc(np1,nc,n3), ua(np1,nc), ub(np1,nc), t2(np1,n3), f
      integer(is) :: x1, xg, gg, gk, gm, nx, nm, s1, xc, a1, ad, i, j, c1, hh, r, g1, qo

      do i = 1, ka
         p4(:,:,i) = psi1(:,1:nc,i)
      enddo
      rs1(:,:,1,:) = 0.0_dp                ! open orbitals first
      dc = 0.0_dp                          ! closed orbitals

      do gk = 1, nir
         do j = 1, rb_no(gk)
            i = io(gk) + j
            do gg = 1, nir
               nx = hn(gg)
               if (nx == 0) cycle
               gm = prd(gg,gk)
               nm = rb_no(gm)
               ! orbitals: psi U^x, functions on the atom, points of the atom
               if (nm > 0) then
                  call dgemm('N', 'N', np1*nc, nx, nm, 1.0_dp, p4(1,1,io(gm)+1), np1*nc, ut(gg,gk)%a(1,1,j), nm, &
                       0.0_dp, pk1, np1*nc)
               else
                  pk1(:,:,1:nx) = 0.0_dp
               endif
               do x1 = 1, nx
                  xg = xo(gg) + x1
                  do s1 = 1, nsx(xg)
                     xc = sx(s1,xg)
                     a1 = (xc-1)/3 + 1
                     ad = xc - 3*(a1-1)
                     f = scx(s1,xg)
                     if (hasP1(a1)) then
                        do c1 = 1, nc
                           hh = dcomp(ad,c1) - 1
                           do g1 = 1, np1
                              pk1(g1,c1,x1) = pk1(g1,c1,x1) - f*P1(g1,hh,a1,i)
                           enddo
                        enddo
                     endif
                     do r = 1, nr
                        if (rat(r) /= a1) cycle
                        do c1 = 1, nc
                           hh = dcomp(ad,c1)
                           do g1 = r1(r), r2(r)
                              pk1(g1,c1,x1) = pk1(g1,c1,x1) + f*psi1(g1,hh,i)
                           enddo
                        enddo
                     enddo
                  enddo
               enddo
               ! densities, a^x and psi^x_0, products a^x psi^y_0
               if (cl(i)) then
                  qo = so(gg,gk,1) + nx*(j-1)
                  do x1 = 1, nx
                     call add_first(np1, psi1(1,1,i), pk1(1,1,x1), dc(1,1,xo(gg)+x1))
                     call contract(np1, Vc, pk1(1,1,x1), Q1(1,1,qo+x1), Q1(1,2,qo+x1), t2(1,x1))
                  enddo
               else
                  qo = so(gg,gk,2) + nx*(j-rb_nc(gk)-1)
                  do x1 = 1, nx
                     call add_first(np1, psi1(1,1,i), pk1(1,1,x1), rs1(1,1,1,xo(gg)+x1))
                     call contract(np1, Vo, pk1(1,1,x1), Q1(1,1,qo+x1), Q1(1,2,qo+x1), t2(1,x1))
                  enddo
               endif
               xg = xo(gg) + 1
               call dgemm('T', 'N', nx, nx, np1, 2.0_dp, t2, np1, Q1(1,2,qo+1), np1*2, 1.0_dp, tv1(xg,xg), n3)
            enddo
         enddo
      enddo

      ! potentials
      do xg = 1, xo(nir+1)
         rs1(:,:,1,xg) = rs1(:,:,1,xg) + dc(:,:,xg)
         if (.not. pol) rs1(:,:,1,xg) = 2.0_dp*rs1(:,:,1,xg)
         call xc_kernel(np1, nc, fx, ra, rb, rs1(1,1,1,xg), dc(1,1,xg), ua, ub)
         Wx1(:,xg) = 0.0_dp
         if (resp) then
            do s1 = 1, nsx(xg)
               do g1 = 1, np1
                  Wx1(g1,xg) = Wx1(g1,xg) + scx(s1,xg)*w1(sx(s1,xg),po(g1))
               enddo
            enddo
         endif
         vr1(:,xg) = 0.0_dp
         do c1 = 1, nc
            fs1(:,c1,1,xg) = w*ua(:,c1)
            vr1(:,xg) = vr1(:,xg) + va(:,c1)*rs1(:,c1,1,xg)
            if (pol) then
               rs1(:,c1,2,xg) = dc(:,c1,xg)
               fs1(:,c1,2,xg) = w*ub(:,c1)
               vr1(:,xg) = vr1(:,xg) + vb(:,c1)*dc(:,c1,xg)
               uc1(:,c1,xg) = w*(ua(:,c1) + ub(:,c1)) + Wx1(:,xg)*(va(:,c1) + vb(:,c1))
               uo1(:,c1,xg) = w*ua(:,c1) + Wx1(:,xg)*va(:,c1)
            else
               uc1(:,c1,xg) = 2.0_dp*(w*ua(:,c1) + Wx1(:,xg)*va(:,c1))
            endif
         enddo
      enddo
      do gg = 1, nir
         nx = hn(gg)
         if (nx == 0) cycle
         xg = xo(gg) + 1
         call dgemm('T', 'N', nx, nx, np1*nc*nsp, 1.0_dp, rs1(1,1,1,xg), np1*nc*nsp, fs1(1,1,1,xg), np1*nc*nsp, 1.0_dp, &
              tf1(xg,xg), n3)
         if (resp) call dgemm('T', 'N', nx, nx, np1, 1.0_dp, Wx1(1,xg), np1, vr1(1,xg), np1, 1.0_dp, tw1(xg,xg), n3)
      enddo

      ! partners of phi_0
      if (stacked) return
      do gg = 1, nir
         do gk = 1, nir
            do j = 1, rb_no(gk)*min(1, hn(gg))
               i = io(gk) + j
               do x1 = 1, hn(gg)
                  xg = xo(gg) + x1
                  if (cl(i)) then
                     qo = so(gg,gk,1) + hn(gg)*(j-1) + x1
                     call partner(np1, uc1(1,1,xg), psi1(1,1,i), Q1(1,1,qo))
                  else
                     qo = so(gg,gk,2) + hn(gg)*(j-rb_nc(gk)-1) + x1
                     call partner(np1, uo1(1,1,xg), psi1(1,1,i), Q1(1,1,qo))
                  endif
               enddo
            enddo
         enddo
      enddo
    end subroutine first_order

    pure subroutine add_first(np1, p, p1, d)
      integer(is), intent(in) :: np1
      real(dp), intent(in)    :: p(np1,nca), p1(np1,nc)
      real(dp), intent(inout) :: d(np1,nc)
      integer(is) :: c1, g1
      do g1 = 1, np1
         d(g1,1) = d(g1,1) + 2.0_dp*p(g1,1)*p1(g1,1)
      enddo
      do c1 = 2, nc
         do g1 = 1, np1
            d(g1,c1) = d(g1,c1) + 2.0_dp*(p(g1,c1)*p1(g1,1) + p(g1,1)*p1(g1,c1))
         enddo
      enddo
    end subroutine add_first

    ! av = sum_c V_c p_c, p0 = p_0, th = av - V_0 p_0/2
    pure subroutine contract(np1, V, p1, av, p0, th)
      integer(is), intent(in) :: np1
      real(dp), intent(in)    :: V(np1,4), p1(np1,nc)
      real(dp), intent(out)   :: av(np1), p0(np1), th(np1)
      integer(is) :: g1
      if (nc == 4) then
         do g1 = 1, np1
            th(g1) = 0.5_dp*V(g1,1)*p1(g1,1) + V(g1,2)*p1(g1,2) + V(g1,3)*p1(g1,3) + V(g1,4)*p1(g1,4)
         enddo
      else
         do g1 = 1, np1
            th(g1) = 0.5_dp*V(g1,1)*p1(g1,1)
         enddo
      endif
      do g1 = 1, np1
         av(g1) = th(g1) + 0.5_dp*V(g1,1)*p1(g1,1)
         p0(g1) = p1(g1,1)
      enddo
    end subroutine contract

    ! a^x + sum_c u_c psi_c
    pure subroutine partner(np1, u, p, Q2)
      integer(is), intent(in) :: np1
      real(dp), intent(in)    :: u(np1,nc), p(np1,nca)
      real(dp), intent(inout) :: Q2(np1)
      integer(is) :: g1
      if (nc == 1) then
         do g1 = 1, np1
            Q2(g1) = Q2(g1) + u(g1,1)*p(g1,1)
         enddo
      else
         do g1 = 1, np1
            Q2(g1) = Q2(g1) + u(g1,1)*p(g1,1) + u(g1,2)*p(g1,2) + u(g1,3)*p(g1,3) + u(g1,4)*p(g1,4)
         enddo
      endif
    end subroutine partner

    ! the same and the partners v_c psi^x_0 + u_c psi_0 of the gradient
    pure subroutine partner_stack(np1, V, u, p, Q2, Q4)
      integer(is), intent(in) :: np1
      real(dp), intent(in)    :: V(np1,4), u(np1,4), p(np1,nca), Q2(np1,2)
      real(dp), intent(out)   :: Q4(np1,4)
      integer(is) :: g1
      do g1 = 1, np1
         Q4(g1,1) = Q2(g1,1) + u(g1,1)*p(g1,1) + u(g1,2)*p(g1,2) + u(g1,3)*p(g1,3) + u(g1,4)*p(g1,4)
         Q4(g1,2) = V(g1,2)*Q2(g1,2) + u(g1,2)*p(g1,1)
         Q4(g1,3) = V(g1,3)*Q2(g1,2) + u(g1,3)*p(g1,1)
         Q4(g1,4) = V(g1,4)*Q2(g1,2) + u(g1,4)*p(g1,1)
      enddo
    end subroutine partner_stack

    ! one chunk of functions with their derivatives: second-order terms
    ! (s6) and the first-order functions in b^x (gt)
    subroutine second_order(np1, ncol, nsig1, ao1, Xs1, cat1, idx1, nr, rat, r1, r2, Vc, Vo, t01, pc1, M01, Rc1, Ro1, &
         yc1, yo1, BB1, gt1, s61)
      integer(is), intent(in) :: np1, ncol, nsig1, cat1(ncol), idx1(ncol), nr, rat(nr), r1(nr), r2(nr)
      real(dp), intent(in)    :: ao1(np1,ncol,ncb), Xs1(nsig1,ka), Vc(np1,4), Vo(np1,4), t01(np1,ka), pc1(np1,ka)
      real(dp), intent(inout) :: M01(np1,ncol), Rc1(np1,ncol), Ro1(np1,ncol), yc1(np1,ncol,3), yo1(np1,ncol,3)
      real(dp), intent(inout) :: BB1(ncol,3,ka), gt1(nao,ka,n3), s61(6,0:natm,natm)
      real(dp)    :: p1(np1), p2(np1), p3(np1), v(np1), s, Bs(ncol,3,ka)
      integer(is) :: m1, c1, ad, r, a1, b1, g1, i, j, len, h1, h2, h3

      call dgemm('N', 'T', np1, ncol, ka, 1.0_dp, t01, np1, Xs1, nsig1, 0.0_dp, M01, np1)
      if (gga) then
         if (kb > 0) call dgemm('N', 'T', np1, ncol, kb, 1.0_dp, pc1, np1, Xs1, nsig1, 0.0_dp, Rc1, np1)
         if (ka > kb) call dgemm('N', 'T', np1, ncol, ka-kb, 1.0_dp, pc1(1,kb+1), np1, Xs1(1,kb+1), nsig1, 0.0_dp, &
              Ro1, np1)
      endif
      do m1 = 1, ncol
         b1 = cat1(m1)
         if (nr == 1 .and. rat(1) == b1) cycle
         if (gga) then
            p1 = 0.0_dp; p2 = 0.0_dp; p3 = 0.0_dp
            if (kb > 0) then
               p1 = Vc(:,2)*Rc1(:,m1)
               p2 = Vc(:,3)*Rc1(:,m1)
               p3 = Vc(:,4)*Rc1(:,m1)
            endif
            if (ka > kb) then
               p1 = p1 + Vo(:,2)*Ro1(:,m1)
               p2 = p2 + Vo(:,3)*Ro1(:,m1)
               p3 = p3 + Vo(:,4)*Ro1(:,m1)
            endif
         endif
         do c1 = 1, 6
            if (gga) then
               h1 = tid3(1,c1); h2 = tid3(2,c1); h3 = tid3(3,c1)
               do g1 = 1, np1
                  v(g1) = ao1(g1,m1,4+c1)*M01(g1,m1) + ao1(g1,m1,h1)*p1(g1) + ao1(g1,m1,h2)*p2(g1) &
                       + ao1(g1,m1,h3)*p3(g1)
               enddo
            else
               do g1 = 1, np1
                  v(g1) = ao1(g1,m1,4+c1)*M01(g1,m1)
               enddo
            endif
            do r = 1, nr
               s = 0.0_dp
               do g1 = r1(r), r2(r)
                  s = s + v(g1)
               enddo
               s61(c1,rat(r),b1) = s61(c1,rat(r),b1) + s
            enddo
         enddo
      enddo

      ! phi^x: sum_{c>0} v_c d_a d_c phi per class
      if (gga) then
         do ad = 1, 3
            h1 = hid(1,ad); h2 = hid(2,ad); h3 = hid(3,ad)
            do m1 = 1, ncol
               if (kb > 0) then
                  do g1 = 1, np1
                     yc1(g1,m1,ad) = Vc(g1,2)*ao1(g1,m1,h1) + Vc(g1,3)*ao1(g1,m1,h2) + Vc(g1,4)*ao1(g1,m1,h3)
                  enddo
               endif
               if (ka > kb) then
                  do g1 = 1, np1
                     yo1(g1,m1,ad) = Vo(g1,2)*ao1(g1,m1,h1) + Vo(g1,3)*ao1(g1,m1,h2) + Vo(g1,4)*ao1(g1,m1,h3)
                  enddo
               endif
            enddo
         enddo
      endif
      Bs = 0.0_dp
      do r = 1, nr
         a1 = rat(r)
         if (resp .and. a1 == 0) cycle
         if (all(cat1 == a1)) cycle
         len = r2(r) - r1(r) + 1
         call dgemm('T', 'N', 3*ncol, ka, len, 1.0_dp, ao1(r1(r),1,2), np1, t01(r1(r),1), np1, 0.0_dp, BB1, 3*ncol)
         if (gga) then
            if (kb > 0) call dgemm('T', 'N', 3*ncol, kb, len, 1.0_dp, yc1(r1(r),1,1), np1, pc1(r1(r),1), np1, 1.0_dp, &
                 BB1, 3*ncol)
            if (ka > kb) call dgemm('T', 'N', 3*ncol, ka-kb, len, 1.0_dp, yo1(r1(r),1,1), np1, pc1(r1(r),kb+1), np1, &
                 1.0_dp, BB1(1,1,kb+1), 3*ncol)
         endif
         do ad = 1, 3
            do i = 1, ka
               do m1 = 1, ncol
                  if (cat1(m1) == a1) cycle
                  if (a1 > 0) gt1(idx1(m1),i,3*(a1-1)+ad) = gt1(idx1(m1),i,3*(a1-1)+ad) + BB1(m1,ad,i)
                  Bs(m1,ad,i) = Bs(m1,ad,i) + BB1(m1,ad,i)
               enddo
            enddo
         enddo
      enddo
      do i = 1, ka
         do ad = 1, 3
            do m1 = 1, ncol
               j = 3*(cat1(m1)-1) + ad
               gt1(idx1(m1),i,j) = gt1(idx1(m1),i,j) - Bs(m1,ad,i)
            enddo
         enddo
      enddo
    end subroutine second_order

    ! b^x from the buffered functions (np1, component, column) and Q
    subroutine multiply(np1, nb1, pos1, lst1, bf1, Fc1, Fo1, Vc, Vo, uc1, uo1, psi1, Q1, Qs1, Vl1, bt1)
      integer(is), intent(in)    :: np1
      integer(is), intent(inout) :: nb1(8), pos1(nao,nir)
      integer(is), intent(in)    :: lst1(nbuf+mcol,nir)
      real(dp), intent(in)       :: bf1(np1,nc,nbuf+mcol,nir), Vc(np1,4), Vo(np1,4), uc1(np1,nc,n3), uo1(np1,nc,n3)
      real(dp), intent(in)       :: psi1(np1,nca,ka), Q1(np1,2,*)
      real(dp), intent(inout)    :: Fc1(np1,2,*), Fo1(np1,2,*), Vl1(*), bt1(*), Qs1(np1,4,*)
      integer(is) :: gm, gk, gg, n, nv, c, i0, ni, j

      do gm = 1, nir
         n = nb1(gm)
         if (n == 0) cycle
         nv = sn(gm,1) + sn(gm,2)
         if (nv > 0) then
            if (split) then
               if (sn(gm,1) > 0) call stack_functions(np1, n, Vc, bf1(1,1,1,gm), Fc1)
               if (sn(gm,2) > 0) call stack_functions(np1, n, Vo, bf1(1,1,1,gm), Fo1)
               if (sn(gm,1) > 0) call dgemm('T', 'N', n, sn(gm,1), 2*np1, 1.0_dp, Fc1, 2*np1, Q1(1,1,sm(gm)+1), 2*np1, &
                    0.0_dp, Vl1, n)
               if (sn(gm,2) > 0) call dgemm('T', 'N', n, sn(gm,2), 2*np1, 1.0_dp, Fo1, 2*np1, &
                    Q1(1,1,sm(gm)+sn(gm,1)+1), 2*np1, 0.0_dp, Vl1(n*sn(gm,1)+1), n)
               do gg = 1, nir
                  gk = prd(gg,gm)
                  if (hn(gg) == 0) cycle
                  do c = 1, 2
                     i0 = io(gk) + 1
                     ni = rb_nc(gk)
                     if (c == 2) then
                        i0 = i0 + ni
                        ni = rb_no(gk) - ni
                     endif
                     if (ni == 0) cycle
                     j = n*(so(gg,gk,c) - sm(gm)) + 1
                     if (c == 1) call gradient_part(np1, n, hn(gg), ni, bf1(1,1,1,gm), uc1(1,1,xo(gg)+1), psi1(1,1,i0), Vl1(j))
                     if (c == 2) call gradient_part(np1, n, hn(gg), ni, bf1(1,1,1,gm), uo1(1,1,xo(gg)+1), psi1(1,1,i0), Vl1(j))
                  enddo
               enddo
            else if (stacked) then
               do gg = 1, nir
                  gk = prd(gg,gm)
                  do i0 = 1, rb_no(gk)*min(1, hn(gg))
                     j = io(gk) + i0
                     do c = 1, hn(gg)
                        if (cl(j)) then
                           ni = so(gg,gk,1) + hn(gg)*(i0-1) + c
                           call partner_stack(np1, Vc, uc1(1,1,xo(gg)+c), psi1(1,1,j), Q1(1,1,ni), Qs1(1,1,ni-sm(gm)))
                        else
                           ni = so(gg,gk,2) + hn(gg)*(i0-rb_nc(gk)-1) + c
                           call partner_stack(np1, Vo, uo1(1,1,xo(gg)+c), psi1(1,1,j), Q1(1,1,ni), Qs1(1,1,ni-sm(gm)))
                        endif
                     enddo
                  enddo
               enddo
               call dgemm('T', 'N', n, nv, 4*np1, 1.0_dp, bf1(1,1,1,gm), 4*np1, Qs1, 4*np1, 0.0_dp, Vl1, n)
            else
               call dgemm('T', 'N', n, nv, np1, 1.0_dp, bf1(1,1,1,gm), np1, Q1(1,1,sm(gm)+1), 2*np1, 0.0_dp, Vl1, n)
            endif
            call scatter(n, nv, lst1(1,gm), Vl1, rb_fn(gm), bt1(bo(gm)+1))
         endif
         do j = 1, n
            pos1(lst1(j,gm),gm) = 0
         enddo
         nb1(gm) = 0
      enddo
    end subroutine multiply

    ! phi_0 and sum_{c>0} V_c phi_c one below the other
    pure subroutine stack_functions(np1, n, V, b1, F1)
      integer(is), intent(in) :: np1, n
      real(dp), intent(in)    :: V(np1,4), b1(np1,nc,n)
      real(dp), intent(inout) :: F1(np1,2,n)
      integer(is) :: j, g1
      do j = 1, n
         do g1 = 1, np1
            F1(g1,1,j) = b1(g1,1,j)
            F1(g1,2,j) = V(g1,2)*b1(g1,2,j) + V(g1,3)*b1(g1,3,j) + V(g1,4)*b1(g1,4,j)
         enddo
      enddo
    end subroutine stack_functions

    ! V1(m,x,i) += (sum_{c>0} u^x_c phi_c)^T psi_0
    subroutine gradient_part(np1, n, nx, ni, b1, u, p, V1)
      integer(is), intent(in) :: np1, n, nx, ni
      real(dp), intent(in)    :: b1(np1,nc,n), u(np1,nc,nx), p(np1,nca,ni)
      real(dp), intent(inout) :: V1(n,nx,ni)
      real(dp)    :: aow(np1,n)
      integer(is) :: x1, j, g1
      do x1 = 1, nx
         do j = 1, n
            do g1 = 1, np1
               aow(g1,j) = u(g1,2,x1)*b1(g1,2,j) + u(g1,3,x1)*b1(g1,3,j) + u(g1,4,x1)*b1(g1,4,j)
            enddo
         enddo
         call dgemm('T', 'N', n, ni, np1, 1.0_dp, aow, np1, p, np1*nca, 1.0_dp, V1(1,x1,1), n*nx)
      enddo
    end subroutine gradient_part

    pure subroutine scatter(n, nv, lst1, V1, nf, b1)
      integer(is), intent(in) :: n, nv, lst1(n), nf
      real(dp), intent(in)    :: V1(n,nv)
      real(dp), intent(inout) :: b1(nf,nv)
      integer(is) :: j, v
      do v = 1, nv
         do j = 1, n
            b1(lst1(j),v) = b1(lst1(j),v) + V1(j,v)
         enddo
      enddo
    end subroutine scatter

  end subroutine hess_xc

end module scf_hess_xc
