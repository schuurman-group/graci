!**********************************************************************
! sym_basis: images and signs of atom-centred basis functions
!
! In the standard orientation an operation k maps a function mu (real
! solid harmonic or Cartesian monomial times a radial part) onto the
! same function of the image atom, times a sign:
!
!     R_k phi_mu = fsgn(mu,k) phi_fimg(mu,k)
!
! The sign is the product of the parities of the angular part in the
! coordinates that the operation flips. The parities are an input (the
! caller measures them from its own function values), so no ordering
! convention of the harmonics is assumed here.
!
! The functions of an atom are taken in the order in which they appear;
! function number n of an atom maps onto function number n of the image
! atom.
!**********************************************************************
module sym_basis

  use sym_constants
  use sym_group

  implicit none

contains

  !--------------------------------------------------------------------
  ! function_tables
  !
  !   img    images of the atoms (sym_atoms)
  !   fatom  atom of every function
  !   par    parity (+1/-1) of every function in x, y, z about its atom
  !   fimg   image of every function under every operation
  !   fsgn   sign of that image
  !   ierr   1: an atom and its image carry different numbers of
  !             functions
  !          2: a function and its image have different parities
  !          3: an entry of fatom or par is out of range
  !--------------------------------------------------------------------
  subroutine function_tables(g, natm, img, nfn, fatom, par, fimg, fsgn, ierr)

    type(sym_group_t), intent(in) :: g
    integer(is), intent(in)       :: natm, img(natm,g%nop), nfn, fatom(nfn), par(3,nfn)
    integer(is), intent(out)      :: fimg(nfn,g%nop), fsgn(nfn,g%nop), ierr

    integer(is)              :: a, mu, k, c, s
    integer(is)              :: cnt(natm), off(natm+1), rank(nfn)
    integer(is), allocatable :: list(:)

    ierr = 0
    fimg = 0
    fsgn = 0

    if (any(fatom < 1) .or. any(fatom > natm) .or. any(abs(par) /= 1)) then
       ierr = 3
       return
    end if

    ! functions of every atom, in order of appearance
    cnt = 0
    do mu = 1, nfn
       cnt(fatom(mu)) = cnt(fatom(mu)) + 1
       rank(mu) = cnt(fatom(mu))
    end do
    off(1) = 0
    do a = 1, natm
       off(a+1) = off(a) + cnt(a)
    end do
    allocate(list(max(nfn,1)))
    do mu = 1, nfn
       list(off(fatom(mu)) + rank(mu)) = mu
    end do

    do k = 1, g%nop
       do mu = 1, nfn
          a = img(fatom(mu),k)
          if (cnt(a) /= cnt(fatom(mu))) then
             ierr = 1
             return
          end if
          fimg(mu,k) = list(off(a) + rank(mu))
          if (any(par(:,fimg(mu,k)) /= par(:,mu))) then
             ierr = 2
             return
          end if
          s = 1
          do c = 1, 3
             if (g%ops(c,k) < 0) s = s*par(c,mu)
          end do
          fsgn(mu,k) = s
       end do
    end do

  end subroutine function_tables

end module sym_basis
