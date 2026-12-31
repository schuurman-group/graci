!**********************************************************************
! sym_so: symmetry-adapted functions (SOs) of a basis and matrices in
! the SO basis
!
! An operation k maps function m onto fsgn(m,k) times function fimg(m,k)
! (sym_basis). The images of a function form its orbit; the smallest
! function l of the orbit leads it. All irreps are one-dimensional, so
! an orbit of ln functions gives ln SOs, at most one per irrep g:
!
!     s_g = 1/sqrt(ln) sum_{m in orbit} chi_g(k) fsgn(l,k) m,
!           k any operation with fimg(l,k) = m,
!
! which exists if the operations that leave l in place give the same
! sign for chi_g and fsgn(l). The SOs are orthonormal as vectors of
! coefficients. The SOs of an irrep are numbered in the order of the
! lead functions; the tables are
!   nso(g)      number of SOs of irrep g
!   idx(m,g)    the SO of irrep g that contains function m (0: none)
!   coef(m,g)   coefficient of m in it (0: none)
!   ln(m)       length of the orbit of m
!
! Matrices: an operator of irrep G has the blocks U_g^T A U_h with
! g x h = G. A symmetric matrix needs only the blocks g >= h. They are
! stored one after the other (each nso(g) x nso(h), column-major) in the
! order h = 1.., g = h.. (so_layout). For the totally symmetric G these
! are the diagonal blocks, stored as full squares; they hold exactly
! the totally symmetric projection of A.
!
! With at most 8 coefficients per SO the transformations cost a few
! operations per element of A. Loops write or read one column at a time.
!**********************************************************************
module sym_so

  use sym_constants

  implicit none

contains

  !--------------------------------------------------------------------
  ! so_tables: tables of the SOs
  !   chi     chi(operation, irrep)
  !--------------------------------------------------------------------
  subroutine so_tables(nop, chi, n, fimg, fsgn, nso, idx, coef, ln)

    integer(is), intent(in)  :: nop, chi(maxop,maxop), n, fimg(n,nop), fsgn(n,nop)
    integer(is), intent(out) :: nso(maxop), idx(n,maxop), ln(n)
    real(dp), intent(out)    :: coef(n,maxop)

    integer(is) :: m, k, g, nstab, s
    logical     :: exists

    nso = 0
    idx = 0
    coef = 0.0_dp
    ln = 0

    do m = 1, n
       if (minval(fimg(m,1:nop)) /= m) cycle
       ! orbit length = order of the group / order of the stabiliser
       nstab = count(fimg(m,1:nop) == m)
       do k = 1, nop
          ln(fimg(m,k)) = nop/nstab
       end do
       do g = 1, nop
          exists = .true.
          do k = 1, nop
             if (fimg(m,k) == m .and. chi(k,g)*fsgn(m,k) /= 1) exists = .false.
          end do
          if (.not. exists) cycle
          nso(g) = nso(g) + 1
          s = nso(g)
          do k = 1, nop
             idx(fimg(m,k),g) = s
             coef(fimg(m,k),g) = real(chi(k,g)*fsgn(m,k), dp)/sqrt(real(nop/nstab, dp))
          end do
       end do
    end do

  end subroutine so_tables

  !--------------------------------------------------------------------
  ! so_layout: offsets off(g,h) of the blocks g >= h with g x h = G
  ! (-1: no such block) and their total size
  !--------------------------------------------------------------------
  pure subroutine so_layout(nirr, prod, nso, G, off, ntot)

    integer(is), intent(in)  :: nirr, prod(maxop,maxop), nso(maxop), G
    integer(is), intent(out) :: off(maxop,maxop), ntot

    integer(is) :: a, b

    off = -1
    ntot = 0
    do b = 1, nirr
       do a = b, nirr
          if (prod(a,b) /= G) cycle
          off(a,b) = ntot
          ntot = ntot + nso(a)*nso(b)
       end do
    end do

  end subroutine so_layout

  !--------------------------------------------------------------------
  ! matrix_to_blocks: the blocks U_g^T A U_h, g >= h, g x h = G, of the
  ! matrix A
  !--------------------------------------------------------------------
  subroutine matrix_to_blocks(nirr, prod, n, nso, idx, coef, G, A, ntot, blocks)

    integer(is), intent(in) :: nirr, prod(maxop,maxop), n, nso(maxop), idx(n,maxop), G, ntot
    real(dp), intent(in)    :: coef(n,maxop), A(n,n)
    real(dp), intent(out)   :: blocks(ntot)

    integer(is) :: off(maxop,maxop), nt, mem(maxop,n), cnt(n), ih(n), sh(n)
    integer(is) :: h, gg, s, m, j, c, i, o
    real(dp)    :: cm(maxop,n), f, t(n)

    call so_layout(nirr, prod, nso, G, off, nt)

    ! the functions of every SO, SOs of all irreps one after the other
    cnt = 0
    c = 0
    do h = 1, nirr
       do s = 1, nso(h)
          ih(c+s) = h
          sh(c+s) = s
       end do
       do m = 1, n
          if (idx(m,h) == 0) cycle
          s = c + idx(m,h)
          cnt(s) = cnt(s) + 1
          mem(cnt(s),s) = m
          cm(cnt(s),s) = coef(m,h)
       end do
       c = c + nso(h)
    end do

    !$omp parallel do default(shared) private(j, h, s, gg, i, m, o, f, t) schedule(static)
    do j = 1, c
       h = ih(j)
       s = sh(j)
       ! the partner irrep of h
       gg = 0
       do i = h, nirr
          if (prod(i,h) == G) gg = i
       end do
       if (gg == 0) cycle
       if (nso(gg) == 0) cycle
       ! A times SO j
       do m = 1, n
          t(m) = 0.0_dp
       end do
       do i = 1, cnt(j)
          f = cm(i,j)
          do m = 1, n
             t(m) = t(m) + f*A(m,mem(i,j))
          end do
       end do
       ! the SOs of irrep gg times that
       o = off(gg,h) + (s-1)*nso(gg)
       do i = 1, nso(gg)
          blocks(o+i) = 0.0_dp
       end do
       do m = 1, n
          i = idx(m,gg)
          if (i > 0) blocks(o+i) = blocks(o+i) + coef(m,gg)*t(m)
       end do
    end do
    !$omp end parallel do

  end subroutine matrix_to_blocks

  !--------------------------------------------------------------------
  ! blocks_to_matrix: A = sum_g U_g B_g U_g^T from the blocks of a
  ! totally symmetric matrix
  !--------------------------------------------------------------------
  subroutine blocks_to_matrix(nirr, prod, n, nso, idx, coef, ntot, blocks, A)

    integer(is), intent(in) :: nirr, prod(maxop,maxop), n, nso(maxop), idx(n,maxop), ntot
    real(dp), intent(in)    :: coef(n,maxop), blocks(ntot)
    real(dp), intent(out)   :: A(n,n)

    integer(is) :: off(maxop,maxop), nt, ix(n,maxop)
    integer(is) :: g, m, j, o
    real(dp)    :: f

    call so_layout(nirr, prod, nso, 1_is, off, nt)
    ! functions without an SO in g read element 1 with coefficient 0
    ix = max(idx, 1)

    !$omp parallel do default(shared) private(j, g, m, o, f) schedule(static)
    do j = 1, n
       do m = 1, n
          A(m,j) = 0.0_dp
       end do
       do g = 1, nirr
          if (idx(j,g) == 0) cycle
          o = off(g,g) + (idx(j,g)-1)*nso(g)
          f = coef(j,g)
          do m = 1, n
             A(m,j) = A(m,j) + f*coef(m,g)*blocks(o+ix(m,g))
          end do
       end do
    end do
    !$omp end parallel do

  end subroutine blocks_to_matrix

end module sym_so
