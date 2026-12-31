!**********************************************************************
! scf_grad_xc: exchange-correlation part of the nuclear gradient (LDA,
! GGA) for densities given by a factor X = [closed | open],
! D_a = X X^T, D_b = X_c X_c^T (closed shell: D = 2 X X^T), on the grid
! and with the functional that scf_grid and scf_xc hold.
! With psi_i = sum_n phi_n X_ni and the class weights u of the libxc
! potential weights (closed shell: u = 2 wv; open shell: u = wa + wb for
! the closed orbitals, u = wa for the open ones):
!   Q0(g,i) = 2 u_1 psi_i + sum_c u_{1+c} d_c psi_i,   M0 = Q0 X^T,
!   N^class = psi_class X_class^T,
!   s_x(g,m) = d_x phi_m M0(g,m)
!            + sum_class N^class(g,m) sum_c u^class_{1+c} d_x d_c phi_m,
!   fixed grid:        g(atom of m) -= 2 sum_g s_x(g,m)
!   grid translation:  g(owner of g) += 2 sum_m s_x(g,m)
! and the energy density q_g = rho exc for the weight response (libgrid).
! OpenMP over the blocks of scf_grid; per block the shells are screened
! with the second-derivative bound and the AOs are evaluated in chunks
! of about ncol_target columns (whole shells) in two sweeps: values and
! gradients for psi, then the derivatives one order higher for s. The
! working set of a thread stays in the second-level cache whatever the
! number of significant AOs; no nao^2 or nao x ngrid arrays.
!**********************************************************************
module scf_grad_xc

  use scf_constants
  use scf_io
  use scf_gto
  use scf_xc
  use scf_grid, only: nbk, ngrid, nblk, gx, gy, gz, gw, bbeg, bend
  !$ use omp_lib

  implicit none

  integer(is), parameter :: ncol_target = 24

  external :: dgemm
  private  :: dgemm

contains

!######################################################################
! grad_xc: X(nao,ka) with kb closed columns; own(ngrid): the atom that
! owns each grid point (1-based, 0: none); defix, detr (3,natm): fixed
! grid and grid translation parts; q(ngrid); exc = E_xc; ts: AO
! evaluation, dgemm, density + libxc and product times (thread sums)
!######################################################################
  subroutine grad_xc(nao, ka, kb, X, natm, own, defix, detr, q, exc, ts)

    integer(is), intent(in) :: nao, ka, kb, natm, own(ngrid)
    real(dp), intent(in)    :: X(nao,ka)
    real(dp), intent(out)   :: defix(3,natm), detr(3,natm), q(ngrid), exc, ts(4)

    logical     :: gga, pol
    integer(is) :: nc1, nc2, d1, d2, ncolmax, ish, iblk, g0, np, ns, nsig, k
    logical, allocatable     :: keep(:)
    integer(is), allocatable :: sl(:), idx(:), cat(:)
    real(dp), allocatable    :: Xs(:), aoc(:), psi(:), Q0(:), M0(:), N1(:), N2(:), rr(:), lf(:,:), lt(:,:)
    real(dp) :: ex, tl(4)

    gga = xc_fam == 2
    pol = xc_nspin == 2
    ! sweep 1: values (and gradients); sweep 2: one order higher
    d1 = 0; nc1 = 1; nc2 = 4
    if (gga) then
       d1 = 1; nc1 = 4; nc2 = 10
    endif
    d2 = d1 + 1
    ncolmax = ncol_target
    do ish = 1, nbas_b
       ncolmax = max(ncolmax, aoloc_b(ish+1) - aoloc_b(ish))
    enddo
    defix = 0.0_dp; detr = 0.0_dp; exc = 0.0_dp; ts = 0.0_dp

    !$omp parallel private(iblk, g0, np, ns, nsig, ish, k, keep, sl, idx, cat, Xs, aoc, psi, Q0, M0, N1, N2, &
    !$omp&                 rr, lf, lt, ex, tl)
    call blas_sequential()
    allocate(keep(nbas_b), sl(nbas_b), idx(nao), cat(ncolmax), Xs(nao*ka), aoc(nbk*ncolmax*nc2), &
         psi(nbk*ka*nc1), Q0(nbk*ka), M0(nbk*ncolmax), N1(nbk*ncolmax), N2(nbk*ncolmax), rr(nbk*3), &
         lf(3,natm), lt(3,natm))
    lf = 0.0_dp; lt = 0.0_dp; ex = 0.0_dp; tl = 0.0_dp
    !$omp do schedule(dynamic)
    do iblk = 1, nblk
       g0 = bbeg(iblk)
       np = bend(iblk) - g0 + 1
       call gto_screen(np, gx(g0), gy(g0), gz(g0), keep, 2_is)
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
       call kern(np, ns, nsig, sl, idx, gx(g0), gy(g0), gz(g0), gw(g0), own(g0), Xs, aoc, psi, Q0, M0, N1, N2, &
            rr, cat, q(g0), lf, lt, ex, tl)
    enddo
    !$omp end do
    !$omp critical (gradxc_sum)
    defix = defix + lf
    detr  = detr + lt
    exc   = exc + ex
    ts    = ts + tl
    !$omp end critical (gradxc_sum)
    deallocate(keep, sl, idx, cat, Xs, aoc, psi, Q0, M0, N1, N2, rr, lf, lt)
    call blas_restore()
    !$omp end parallel

  contains

    ! the chunk of shells starting at list position s0: last position, columns
    subroutine next_chunk(ns1, sl1, s0, s1, ncol)
      integer(is), intent(in)  :: ns1, sl1(ns1), s0
      integer(is), intent(out) :: s1, ncol
      integer(is) :: n
      s1 = s0
      ncol = aoloc_b(sl1(s0)+1) - aoloc_b(sl1(s0))
      do while (s1 < ns1)
         n = aoloc_b(sl1(s1+1)+1) - aoloc_b(sl1(s1+1))
         if (ncol + n > ncol_target) exit
         s1 = s1 + 1
         ncol = ncol + n
      enddo
    end subroutine next_chunk

    ! one block of points
    subroutine kern(np1, ns1, nsig1, sl1, idx1, px, py, pz, w, own1, Xs1, aoc1, psi1, Q01, M01, N11, N21, rr1, &
         cat1, q1, lf1, lt1, ex1, tl1)
      integer(is), intent(in)    :: np1, ns1, nsig1, sl1(ns1), idx1(nsig1), own1(np1)
      real(dp), intent(in)       :: px(np1), py(np1), pz(np1), w(np1)
      real(dp), intent(inout)    :: Xs1(nsig1,ka), aoc1(*), psi1(np1,ka,nc1), Q01(np1,ka), M01(np1,*)
      real(dp), intent(inout)    :: N11(np1,*), N21(np1,*), rr1(np1,3)
      integer(is), intent(inout) :: cat1(*)
      real(dp), intent(out)      :: q1(np1)
      real(dp), intent(inout)    :: lf1(3,natm), lt1(3,natm), ex1, tl1(4)
      real(dp)    :: ra(np1,4), rb(np1,4), wa(np1,4), wb(np1,4), uc(np1,4), uo(np1,4)
      integer(is) :: i, jj, c, g, s0, s1, ncol, c0, m, s, n, a
      real(dp)    :: tb

      do i = 1, ka
         do jj = 1, nsig1
            Xs1(jj,i) = X(idx1(jj),i)
         enddo
      enddo

      ! sweep 1: psi and its gradient
      psi1 = 0.0_dp
      s0 = 1
      c0 = 0
      do while (s0 <= ns1)
         call next_chunk(ns1, sl1, s0, s1, ncol)
         tb = wall_time()
         call gto_eval2(np1, px, py, pz, s1-s0+1, sl1(s0), d1, np1, ncol, aoc1)
         tl1(1) = tl1(1) + wall_time() - tb
         tb = wall_time()
         do c = 1, nc1
            call dgemm('N', 'N', np1, ka, ncol, 1.0_dp, aoc1((c-1)*np1*ncol+1), np1, Xs1(c0+1,1), nsig1, &
                 1.0_dp, psi1(1,1,c), np1)
         enddo
         tl1(2) = tl1(2) + wall_time() - tb
         c0 = c0 + ncol
         s0 = s1 + 1
      enddo

      ! densities, libxc, class weights
      tb = wall_time()
      ra = 0.0_dp
      rb = 0.0_dp
      uc = 0.0_dp
      uo = 0.0_dp
      if (pol) then
         do i = 1, ka
            do g = 1, np1
               ra(g,1) = ra(g,1) + psi1(g,i,1)*psi1(g,i,1)
            enddo
            do c = 2, nc1
               do g = 1, np1
                  ra(g,c) = ra(g,c) + 2.0_dp*psi1(g,i,1)*psi1(g,i,c)
               enddo
            enddo
            if (i == kb) rb = ra
         enddo
         if (kb == ka) rb = ra
         if (kb == 0) rb = 0.0_dp
         call xc_eval_pol(np1, ra, rb, w, wa, wb, ex1, q1)
         uc = wa + wb
         uo = wa
      else
         do i = 1, ka
            do g = 1, np1
               ra(g,1) = ra(g,1) + 2.0_dp*psi1(g,i,1)*psi1(g,i,1)
            enddo
            do c = 2, nc1
               do g = 1, np1
                  ra(g,c) = ra(g,c) + 4.0_dp*psi1(g,i,1)*psi1(g,i,c)
               enddo
            enddo
         enddo
         call xc_eval_unpol(np1, ra, w, wa, ex1, q1)
         uc = 2.0_dp*wa
      endif
      ! Q0
      do i = 1, ka
         if (i <= kb) then
            do g = 1, np1
               Q01(g,i) = 2.0_dp*uc(g,1)*psi1(g,i,1)
            enddo
            do c = 2, nc1
               do g = 1, np1
                  Q01(g,i) = Q01(g,i) + uc(g,c)*psi1(g,i,c)
               enddo
            enddo
         else
            do g = 1, np1
               Q01(g,i) = 2.0_dp*uo(g,1)*psi1(g,i,1)
            enddo
            do c = 2, nc1
               do g = 1, np1
                  Q01(g,i) = Q01(g,i) + uo(g,c)*psi1(g,i,c)
               enddo
            enddo
         endif
      enddo
      tl1(3) = tl1(3) + wall_time() - tb

      ! sweep 2: derivative AOs, M0, N and the sums
      rr1 = 0.0_dp
      s0 = 1
      c0 = 0
      do while (s0 <= ns1)
         call next_chunk(ns1, sl1, s0, s1, ncol)
         m = 0
         do s = s0, s1
            n = aoloc_b(sl1(s)+1) - aoloc_b(sl1(s))
            cat1(m+1:m+n) = sh_atm(sl1(s))
            m = m + n
         enddo
         tb = wall_time()
         call gto_eval2(np1, px, py, pz, s1-s0+1, sl1(s0), d2, np1, ncol, aoc1)
         tl1(1) = tl1(1) + wall_time() - tb
         tb = wall_time()
         call dgemm('N', 'T', np1, ncol, ka, 1.0_dp, Q01, np1, Xs1(c0+1,1), nsig1, 0.0_dp, M01, np1)
         if (gga) then
            if (kb > 0) call dgemm('N', 'T', np1, ncol, kb, 1.0_dp, psi1(1,1,1), np1, Xs1(c0+1,1), nsig1, &
                 0.0_dp, N11, np1)
            if (ka > kb) call dgemm('N', 'T', np1, ncol, ka-kb, 1.0_dp, psi1(1,kb+1,1), np1, Xs1(c0+1,kb+1), &
                 nsig1, 0.0_dp, N21, np1)
         endif
         tl1(2) = tl1(2) + wall_time() - tb
         tb = wall_time()
         call sums(np1, ncol, aoc1, M01, N11, N21, uc, uo, cat1, rr1, lf1)
         tl1(4) = tl1(4) + wall_time() - tb
         c0 = c0 + ncol
         s0 = s1 + 1
      enddo

      ! translation of the grid points with their atoms
      do g = 1, np1
         a = own1(g)
         if (a > 0) then
            lt1(1,a) = lt1(1,a) + 2.0_dp*rr1(g,1)
            lt1(2,a) = lt1(2,a) + 2.0_dp*rr1(g,2)
            lt1(3,a) = lt1(3,a) + 2.0_dp*rr1(g,3)
         endif
      enddo

    end subroutine kern

    ! s_x(g,m) of one chunk: column sums to the atoms, row sums to rr
    subroutine sums(np1, ncol, ao, Mc, Nc, No, uc, uo, cat1, rr1, lf1)
      integer(is), intent(in) :: np1, ncol, cat1(ncol)
      real(dp), intent(in)    :: ao(np1,ncol,nc2), Mc(np1,ncol), Nc(np1,ncol), No(np1,ncol), uc(np1,4), uo(np1,4)
      real(dp), intent(inout) :: rr1(np1,3), lf1(3,natm)
      ! components of d_x d_c phi, c = x, y, z
      integer(is), parameter  :: hid(3,3) = reshape([5, 6, 7, 6, 8, 9, 7, 9, 10], [3, 3])
      real(dp)    :: p1(np1), p2(np1), p3(np1)
      integer(is) :: m, ix, g, a, h1, h2, h3
      real(dp)    :: t, v

      do m = 1, ncol
         a = cat1(m)
         if (gga) then
            ! P_c = sum_class u^class_{1+c} N^class
            if (kb > 0) then
               do g = 1, np1
                  p1(g) = uc(g,2)*Nc(g,m)
                  p2(g) = uc(g,3)*Nc(g,m)
                  p3(g) = uc(g,4)*Nc(g,m)
               enddo
            else
               p1 = 0.0_dp; p2 = 0.0_dp; p3 = 0.0_dp
            endif
            if (ka > kb) then
               do g = 1, np1
                  p1(g) = p1(g) + uo(g,2)*No(g,m)
                  p2(g) = p2(g) + uo(g,3)*No(g,m)
                  p3(g) = p3(g) + uo(g,4)*No(g,m)
               enddo
            endif
            do ix = 1, 3
               h1 = hid(1,ix); h2 = hid(2,ix); h3 = hid(3,ix)
               t = 0.0_dp
               do g = 1, np1
                  v = ao(g,m,1+ix)*Mc(g,m) + p1(g)*ao(g,m,h1) + p2(g)*ao(g,m,h2) + p3(g)*ao(g,m,h3)
                  t = t + v
                  rr1(g,ix) = rr1(g,ix) + v
               enddo
               lf1(ix,a) = lf1(ix,a) - 2.0_dp*t
            enddo
         else
            do ix = 1, 3
               t = 0.0_dp
               do g = 1, np1
                  v = ao(g,m,1+ix)*Mc(g,m)
                  t = t + v
                  rr1(g,ix) = rr1(g,ix) + v
               enddo
               lf1(ix,a) = lf1(ix,a) - 2.0_dp*t
            enddo
         endif
      enddo
    end subroutine sums

  end subroutine grad_xc

end module scf_grad_xc
