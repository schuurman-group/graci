!**********************************************************************
! sym_points: symmetry-unique points of a point set that is invariant
! under the group (quadrature grids in the standard orientation)
!
! An operation flips the signs of some coordinates. The representative
! of an orbit is its lexicographically largest point: for every
! operation, the first flipped coordinate that is not zero is positive.
! The orbit of a point has |G| / (number of operations that leave it in
! place) points. Coordinates smaller than tol in magnitude count as 0.
!**********************************************************************
module sym_points

  use sym_constants

  implicit none

contains

  !--------------------------------------------------------------------
  ! unique_points
  !
  !   nuniq       number of orbits
  !   index(1:nuniq)  representatives, in the order of the point set
  !   mult(1:nuniq)   sizes of their orbits
  !   ntot        sum of the orbit sizes (= npts for an invariant set)
  !--------------------------------------------------------------------
  subroutine unique_points(nop, ops, npts, xyz, tol, nuniq, index, mult, ntot)

    integer(is), intent(in)  :: nop, ops(3,nop), npts
    real(dp), intent(in)     :: xyz(3,npts), tol
    integer(is), intent(out) :: nuniq, index(npts), mult(npts)
    integer(ib), intent(out) :: ntot

    integer(is) :: p, k, c, nfix
    logical     :: rep, moved
    integer(is), allocatable :: m(:)

    allocate(m(max(npts,1)))

    ! m(p) = orbit size if p is a representative, 0 otherwise
    !$omp parallel do default(shared) private(p, k, c, nfix, rep, moved) schedule(static)
    do p = 1, npts
       rep = .true.
       nfix = 0
       do k = 1, nop
          moved = .false.
          do c = 1, 3
             if (ops(c,k) > 0) cycle
             if (abs(xyz(c,p)) < tol) cycle
             moved = .true.
             if (xyz(c,p) < 0.0_dp) rep = .false.
             exit
          end do
          if (.not. moved) nfix = nfix + 1
       end do
       if (rep) then
          m(p) = nop/nfix
       else
          m(p) = 0
       end if
    end do
    !$omp end parallel do

    nuniq = 0
    ntot = 0_ib
    index = 0
    mult = 0
    do p = 1, npts
       if (m(p) == 0) cycle
       nuniq = nuniq + 1
       index(nuniq) = p
       mult(nuniq) = m(p)
       ntot = ntot + int(m(p), ib)
    end do

  end subroutine unique_points

end module sym_points
