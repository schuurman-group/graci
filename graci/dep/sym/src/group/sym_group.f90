!**********************************************************************
! sym_group: tables of D2h and its subgroups in the standard orientation
!
! In the standard orientation every operation is a sign change of x, y
! and z, stored as a triple of +1/-1. Operations, irreps and characters
! are those of PySCF (symm.param: OPERATOR_TABLE, CHARACTER_TABLE,
! IRREP_ID_TABLE), in the same order, so that irrep number i here is
! PySCF's irrep id i-1.
!**********************************************************************
module sym_group

  use sym_constants

  implicit none

  type sym_group_t
     integer(is)      :: code = 0                 ! group code (sym_constants)
     integer(is)      :: nop  = 0                 ! order of the group
     integer(is)      :: nirr = 0                 ! number of irreps (= nop)
     integer(is)      :: ops(3,maxop)    = 1      ! sign of x, y, z under each operation
     integer(is)      :: chi(maxop,maxop) = 0     ! chi(operation, irrep)
     integer(is)      :: prod(maxop,maxop) = 0    ! irrep of the product of two irreps
     character(len=3) :: opname(maxop)  = ''
     character(len=3) :: irrname(maxop) = ''
  end type sym_group_t

contains

  !--------------------------------------------------------------------
  ! group_tables: fills the tables of the group with the given code;
  ! ierr = 1 for an unknown code
  !--------------------------------------------------------------------
  subroutine group_tables(code, g, ierr)

    integer(is), intent(in)        :: code
    type(sym_group_t), intent(out) :: g
    integer(is), intent(out)       :: ierr

    integer(is) :: i, j, k

    ierr = 0
    g%code = code

    select case (code)

    case (grp_d2h)
       call set_ops(g, [character(len=3) :: 'E', 'C2x', 'C2y', 'C2z', 'i', 'sx', 'sy', 'sz'])
       call set_irrep(g, 1, 'Ag',  [1,  1,  1,  1,  1,  1,  1,  1])
       call set_irrep(g, 2, 'B1g', [1, -1, -1,  1,  1, -1, -1,  1])
       call set_irrep(g, 3, 'B2g', [1, -1,  1, -1,  1, -1,  1, -1])
       call set_irrep(g, 4, 'B3g', [1,  1, -1, -1,  1,  1, -1, -1])
       call set_irrep(g, 5, 'Au',  [1,  1,  1,  1, -1, -1, -1, -1])
       call set_irrep(g, 6, 'B1u', [1, -1, -1,  1, -1,  1,  1, -1])
       call set_irrep(g, 7, 'B2u', [1, -1,  1, -1, -1,  1, -1,  1])
       call set_irrep(g, 8, 'B3u', [1,  1, -1, -1, -1, -1,  1,  1])

    case (grp_c2h)
       call set_ops(g, [character(len=3) :: 'E', 'C2z', 'i', 'sz'])
       call set_irrep(g, 1, 'Ag', [1,  1,  1,  1])
       call set_irrep(g, 2, 'Bg', [1, -1,  1, -1])
       call set_irrep(g, 3, 'Au', [1,  1, -1, -1])
       call set_irrep(g, 4, 'Bu', [1, -1, -1,  1])

    case (grp_c2v)
       call set_ops(g, [character(len=3) :: 'E', 'C2z', 'sx', 'sy'])
       call set_irrep(g, 1, 'A1', [1,  1,  1,  1])
       call set_irrep(g, 2, 'A2', [1,  1, -1, -1])
       call set_irrep(g, 3, 'B1', [1, -1, -1,  1])
       call set_irrep(g, 4, 'B2', [1, -1,  1, -1])

    case (grp_d2)
       call set_ops(g, [character(len=3) :: 'E', 'C2x', 'C2y', 'C2z'])
       call set_irrep(g, 1, 'A',  [1,  1,  1,  1])
       call set_irrep(g, 2, 'B1', [1, -1, -1,  1])
       call set_irrep(g, 3, 'B2', [1, -1,  1, -1])
       call set_irrep(g, 4, 'B3', [1,  1, -1, -1])

    case (grp_cs)
       call set_ops(g, [character(len=3) :: 'E', 'sz'])
       call set_irrep(g, 1, "A'", [1,  1])
       call set_irrep(g, 2, 'A"', [1, -1])

    case (grp_ci)
       call set_ops(g, [character(len=3) :: 'E', 'i'])
       call set_irrep(g, 1, 'Ag', [1,  1])
       call set_irrep(g, 2, 'Au', [1, -1])

    case (grp_c2)
       call set_ops(g, [character(len=3) :: 'E', 'C2z'])
       call set_irrep(g, 1, 'A', [1,  1])
       call set_irrep(g, 2, 'B', [1, -1])

    case (grp_c1)
       call set_ops(g, [character(len=3) :: 'E'])
       call set_irrep(g, 1, 'A', [1])

    case default
       ierr = 1
       return

    end select

    ! products of the irreps: the irrep whose characters are the
    ! products of the characters
    do j = 1, g%nirr
       do i = 1, g%nirr
          do k = 1, g%nirr
             if (all(g%chi(1:g%nop,k) == g%chi(1:g%nop,i)*g%chi(1:g%nop,j))) g%prod(i,j) = k
          end do
       end do
    end do

  end subroutine group_tables

  !--------------------------------------------------------------------
  ! set_ops: operations of a group from their names
  !--------------------------------------------------------------------
  subroutine set_ops(g, names)

    type(sym_group_t), intent(inout) :: g
    character(len=3), intent(in)     :: names(:)

    integer(is) :: k

    g%nop  = size(names)
    g%nirr = size(names)

    do k = 1, g%nop
       g%opname(k) = names(k)
       select case (trim(names(k)))
       case ('E')
          g%ops(:,k) = [ 1,  1,  1]
       case ('C2z')
          g%ops(:,k) = [-1, -1,  1]
       case ('C2x')
          g%ops(:,k) = [ 1, -1, -1]
       case ('C2y')
          g%ops(:,k) = [-1,  1, -1]
       case ('i')
          g%ops(:,k) = [-1, -1, -1]
       case ('sz')
          g%ops(:,k) = [ 1,  1, -1]
       case ('sx')
          g%ops(:,k) = [-1,  1,  1]
       case ('sy')
          g%ops(:,k) = [ 1, -1,  1]
       end select
    end do

  end subroutine set_ops

  !--------------------------------------------------------------------
  ! set_irrep: name and characters of irrep number i
  !--------------------------------------------------------------------
  subroutine set_irrep(g, i, name, chars)

    type(sym_group_t), intent(inout) :: g
    integer(is), intent(in)          :: i
    character(len=*), intent(in)     :: name
    integer, intent(in)              :: chars(:)

    g%irrname(i) = name
    g%chi(1:size(chars),i) = chars

  end subroutine set_irrep

end module sym_group
