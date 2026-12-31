!**********************************************************************
! sym_project: projection onto an irrep
!
! With R_k phi_mu = s(mu,k) phi_img(mu,k) the representation matrices
! are signed permutations (orthogonal, and their own inverses), so the
! projector on an irrep with characters chi,
!
!     P = 1/|G| sum_k chi(k) D(R_k),
!
! costs |G| gathers per element and no matrix products:
!
!   vectors of coefficients or of matrix elements
!       (P y)(mu)    = 1/|G| sum_k chi(k) s(mu,k) y(img(mu,k))
!   matrices
!       (P A)(mu,nu) = 1/|G| sum_k chi(k) s(mu,k) s(nu,k)
!                                  A(img(mu,k), img(nu,k))
!   Cartesian vectors on the atoms
!       (P v)(c,a)   = 1/|G| sum_k chi(k) ops(c,k) v(c, img(a,k))
!   fitted three-index quantities A(i,j,Q) (project_fitted), with
!   columns i, j that each belong to one irrep and functions Q
!       (P A)(i,j,Q) = 1/|G| sum_k chi_i(k) chi_j(k) s(Q,k)
!                                  A(i,j,img(Q,k))
!
! All loops write stride 1 and read one column of the source at a time
! through the image table.
!**********************************************************************
module sym_project

  use sym_constants

  implicit none

contains

  !--------------------------------------------------------------------
  ! project_matrix: B = projection of A (n x n) onto the irrep with
  ! characters chi. B must not be A.
  !--------------------------------------------------------------------
  subroutine project_matrix(nop, chi, n, fimg, fsgn, A, B)

    integer(is), intent(in) :: nop, chi(nop), n, fimg(n,nop), fsgn(n,nop)
    real(dp), intent(in)    :: A(n,n)
    real(dp), intent(out)   :: B(n,n)

    integer(is) :: mu, nu, k, nup
    real(dp)    :: f

    !$omp parallel do default(shared) private(mu, nu, k, nup, f) schedule(static)
    do nu = 1, n
       do mu = 1, n
          B(mu,nu) = 0.0_dp
       end do
       do k = 1, nop
          nup = fimg(nu,k)
          f = real(chi(k)*fsgn(nu,k), dp)/real(nop, dp)
          do mu = 1, n
             B(mu,nu) = B(mu,nu) + f*real(fsgn(mu,k), dp)*A(fimg(mu,k),nup)
          end do
       end do
    end do
    !$omp end parallel do

  end subroutine project_matrix

  !--------------------------------------------------------------------
  ! project_columns: the columns of Y (n x ncol) are replaced by their
  ! projections onto the irrep with characters chi
  !--------------------------------------------------------------------
  subroutine project_columns(nop, chi, n, fimg, fsgn, ncol, Y)

    integer(is), intent(in) :: nop, chi(nop), n, fimg(n,nop), fsgn(n,nop), ncol
    real(dp), intent(inout) :: Y(n,ncol)

    integer(is) :: mu, j, k
    real(dp)    :: f
    real(dp)    :: t(n)

    !$omp parallel do default(shared) private(mu, j, k, f, t) schedule(static)
    do j = 1, ncol
       do mu = 1, n
          t(mu) = 0.0_dp
       end do
       do k = 1, nop
          f = real(chi(k), dp)/real(nop, dp)
          do mu = 1, n
             t(mu) = t(mu) + f*real(fsgn(mu,k), dp)*Y(fimg(mu,k),j)
          end do
       end do
       do mu = 1, n
          Y(mu,j) = t(mu)
       end do
    end do
    !$omp end parallel do

  end subroutine project_columns

  !--------------------------------------------------------------------
  ! column_irreps: irrep of every column of Y
  !
  !   chi       chi(operation, irrep) of the group (sym_group)
  !   irr(j)    irrep that holds the largest part of column j
  !   resid(j)  Euclidean norm of the rest of the column
  !--------------------------------------------------------------------
  subroutine column_irreps(nop, chi, n, fimg, fsgn, ncol, Y, irr, resid)

    integer(is), intent(in)  :: nop, chi(maxop,maxop), n, fimg(n,nop), fsgn(n,nop), ncol
    real(dp), intent(in)     :: Y(n,ncol)
    integer(is), intent(out) :: irr(ncol)
    real(dp), intent(out)    :: resid(ncol)

    integer(is) :: mu, j, k, i
    real(dp)    :: f, r2, rmin
    real(dp)    :: t(n)

    !$omp parallel do default(shared) private(mu, j, k, i, f, r2, rmin, t) schedule(static)
    do j = 1, ncol
       rmin = huge(1.0_dp)
       irr(j) = 1
       do i = 1, nop
          do mu = 1, n
             t(mu) = 0.0_dp
          end do
          do k = 1, nop
             f = real(chi(k,i), dp)/real(nop, dp)
             do mu = 1, n
                t(mu) = t(mu) + f*real(fsgn(mu,k), dp)*Y(fimg(mu,k),j)
             end do
          end do
          ! squared norm of the part of the column outside irrep i
          r2 = 0.0_dp
          do mu = 1, n
             r2 = r2 + (Y(mu,j) - t(mu))**2
          end do
          if (r2 < rmin) then
             rmin = r2
             irr(j) = i
          end if
       end do
       resid(j) = sqrt(rmin)
    end do
    !$omp end parallel do

  end subroutine column_irreps

  !--------------------------------------------------------------------
  ! project_vectors: Cartesian vectors on the atoms (coordinates about
  ! the origin, gradients, couplings), v(3,natm,nvec), are replaced by
  ! their projections onto the irrep with characters chi
  !--------------------------------------------------------------------
  subroutine project_vectors(nop, ops, chi, natm, img, nvec, v)

    integer(is), intent(in) :: nop, ops(3,nop), chi(nop), natm, img(natm,nop), nvec
    real(dp), intent(inout) :: v(3,natm,nvec)

    integer(is) :: a, j, k, c
    real(dp)    :: t(3,natm)

    do j = 1, nvec
       t = 0.0_dp
       do k = 1, nop
          do a = 1, natm
             do c = 1, 3
                t(c,a) = t(c,a) + real(chi(k)*ops(c,k), dp)*v(c,img(a,k),j)
             end do
          end do
       end do
       v(:,:,j) = t/real(nop, dp)
    end do

  end subroutine project_vectors

  !--------------------------------------------------------------------
  ! project_fitted: for every function Q that is the smallest of its
  ! images, the slice A(:,:,Q) is replaced by its totally symmetric
  ! projection; the other slices are left as they are.
  !
  !   nsym, pimg(naux,nsym), psgn(naux,nsym)   images and signs of the
  !                    functions Q under a group of operations
  !   ch1(n1,nsym), ch2(n2,nsym)   characters (+-1) of the first and
  !                    the second index under the operations
  !
  ! Petite lists read a fitted quantity (a solution of linear equations
  ! with the metric of an auxiliary basis) at the representatives only.
  ! The solution is symmetric only to the rounding error times the
  ! condition number of the metric (1e8 and more), and an asymmetry
  ! that cancels in the sum over all functions would stay in the sum
  ! over the representatives. With the projected slices the petite list
  ! gives the projection of the complete sum to rounding error.
  !
  ! An orbit has one smallest function, so that the slices written are
  ! read by no other iteration of the loop.
  !--------------------------------------------------------------------
  subroutine project_fitted(nsym, naux, pimg, psgn, n1, ch1, n2, ch2, A)

    integer(is), intent(in) :: nsym, naux, pimg(naux,nsym), psgn(naux,nsym)
    integer(is), intent(in) :: n1, ch1(n1,nsym), n2, ch2(n2,nsym)
    real(dp), intent(inout) :: A(n1,n2,naux)

    integer(is) :: q, k, i, j, qk
    real(dp)    :: f, c1(n1,nsym)
    real(dp), allocatable :: t(:,:)

    c1 = real(ch1, dp)/real(nsym, dp)

    !$omp parallel default(shared) private(q, k, i, j, qk, f, t)
    allocate(t(n1,n2))
    !$omp do schedule(dynamic,4)
    do q = 1, naux
       if (any(pimg(q,:) < q)) cycle
       t = 0.0_dp
       do k = 1, nsym
          qk = pimg(q,k)
          do j = 1, n2
             f = real(psgn(q,k)*ch2(j,k), dp)
             do i = 1, n1
                t(i,j) = t(i,j) + f*c1(i,k)*A(i,j,qk)
             end do
          end do
       end do
       A(:,:,q) = t
    end do
    !$omp end do
    deallocate(t)
    !$omp end parallel

  end subroutine project_fitted

end module sym_project
