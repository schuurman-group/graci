!**********************************************************************
! sym_constants: kind parameters and constants of libsym
!**********************************************************************
module sym_constants

  implicit none

  integer, parameter :: is = selected_int_kind(8)
  integer, parameter :: ib = selected_int_kind(18)
  integer, parameter :: dp = selected_real_kind(15)

  ! largest group order (D2h) = largest number of irreps
  integer(is), parameter :: maxop = 8

  ! group codes: PySCF's order of the point groups (symm.param.POINTGROUP),
  ! shared with the Python layer
  integer(is), parameter :: grp_d2h = 1, grp_c2h = 2, grp_c2v = 3, grp_d2 = 4, &
                            grp_cs = 5, grp_ci = 6, grp_c2 = 7, grp_c1 = 8

end module sym_constants
