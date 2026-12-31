!**********************************************************************
! df_symmod: density-fitting integrals in compact form for orbitals that
! belong to irreps of D2h or a subgroup.
!
! The auxiliary functions belong to irreps as well, so the column of an
! orbital pair ij in the three-index tensor vanishes except for the
! auxiliary functions of the irrep g_i x g_j. Only these elements are
! stored:
!     bk( pos(ij)+1 : pos(ij)+naux(psym(ij)) )
! The columns of the pairs of one irrep follow each other in the order
! of the packed pair index. An integral (ij|kl) is zero if the irreps of
! the two pairs differ, else the scalar product of the two columns.
!
! File (written by graci/core/ao2mo.py, BlockedTensor.write), 4-byte
! integers:
!     nmo, nirrep
!     naux(8), npair(8)      auxiliary functions, pairs i >= j per irrep
!     irrep(nmo)             irreps of the orbitals (1, 2, ...)
!     for every irrep with naux*npair > 0:
!        nrec, cpr           records, columns per record
!        nrec records        (naux, columns), single or double precision
! Irreps are numbered so that the product of g and h is
! ieor(g-1, h-1) + 1.
!**********************************************************************
module df_symmod

  use constants
  use integrals
  use iomod

  implicit none

  type, abstract, extends(eri) :: df_sym
     integer(is)              :: naux(8) = 0    ! auxiliary functions per irrep
     integer(is)              :: npair(8) = 0   ! pairs i >= j per irrep
     integer(is), allocatable :: psym(:)        ! irrep of a pair
     integer(il), allocatable :: pos(:)         ! start of its column
  end type df_sym

  type, extends(df_sym) :: df_sym_dp
     real(dp), allocatable    :: bk(:)
   contains
     procedure :: init_pyscf => init_df_sym_dp
     procedure :: mo_ints    => mo_ints_df_sym_dp
     procedure :: mo_int     => mo_int_df_sym_dp
     procedure :: finalize   => finalize_df_sym_dp
  end type df_sym_dp

  type, extends(df_sym) :: df_sym_sp
     real(sp), allocatable    :: bk(:)
   contains
     procedure :: init_pyscf => init_df_sym_sp
     procedure :: mo_ints    => mo_ints_df_sym_sp
     procedure :: mo_int     => mo_int_df_sym_sp
     procedure :: finalize   => finalize_df_sym_sp
  end type df_sym_sp

contains

  !
  ! core Hamiltonian, header of the two-electron file and the tables of
  ! the pairs. ntot: elements of the tensor; the file stays open on unit
  !
  subroutine open_df_sym(ints, core_file, eri_file, unit, nir, ntot)

    class(df_sym), intent(inout)   :: ints
    character(len=255), intent(in) :: core_file, eri_file
    integer(is), intent(out)       :: unit, nir
    integer(il), intent(out)       :: ntot

    integer(is), allocatable :: irr(:)
    integer(is)              :: i, j, g, ij, nrec, cpr, dims(2)
    integer(il)              :: start(8), k(8)
    logical                  :: exists

    inquire(file=trim(adjustl(core_file)), exist=exists)
    if (.not. exists) stop 'cannot find hcore_mo file='//trim(adjustl(core_file))
    call freeunit(unit)
    open(unit, file=trim(adjustl(core_file)), form='unformatted')
    do i = 1,2
       read(unit) dims(i)
    enddo
    ints%nmo = dims(1)
    if (allocated(ints%h_core)) deallocate(ints%h_core)
    allocate(ints%h_core(ints%nmo, ints%nmo))
    read(unit) nrec
    read(unit) cpr
    do i = 1,nrec
       read(unit) ints%h_core(1:ints%nmo, 1+(i-1)*cpr : min(i*cpr, ints%nmo))
    enddo
    close(unit)

    inquire(file=trim(adjustl(eri_file)), exist=exists)
    if (.not. exists) stop 'cannot find eri_mo in file='//trim(adjustl(eri_file))
    call freeunit(unit)
    open(unit, file=trim(adjustl(eri_file)), form='unformatted')
    read(unit) dims
    nir = dims(2)
    if (dims(1) /= ints%nmo .or. nir < 1 .or. nir > 8) &
         stop 'not a file of symmetry-blocked DF integrals: '//trim(adjustl(eri_file))
    allocate(irr(ints%nmo))
    read(unit) ints%naux
    read(unit) ints%npair
    read(unit) irr

    ! columns of the pairs, irrep after irrep
    ntot = 0
    do g = 1,8
       start(g) = ntot
       ntot = ntot + int(ints%naux(g),il)*int(ints%npair(g),il)
    enddo
    if (allocated(ints%psym)) deallocate(ints%psym, ints%pos)
    allocate(ints%psym(ints%nmo*(ints%nmo+1)/2), ints%pos(ints%nmo*(ints%nmo+1)/2))
    k = 0
    ij = 0
    do i = 1,ints%nmo
       do j = 1,i
          ij = ij + 1
          g = ieor(irr(i)-1, irr(j)-1) + 1
          ints%psym(ij) = g
          ints%pos(ij) = start(g) + k(g)*int(ints%naux(g),il)
          k(g) = k(g) + 1
       enddo
    enddo
    if (any(k /= ints%npair)) &
         stop 'inconsistent file of symmetry-blocked DF integrals: '//trim(adjustl(eri_file))
    deallocate(irr)

  end subroutine open_df_sym

  !-------------------------------------------------------------------
  ! double precision
  !-------------------------------------------------------------------
  subroutine init_df_sym_dp(ints, core_file, eri_file)

    class(df_sym_dp)   :: ints
    character(len=255) :: core_file
    character(len=255) :: eri_file

    integer(is) :: unit, nir, g, i, nrec, cpr
    integer(il) :: ntot, o, m

    call open_df_sym(ints, core_file, eri_file, unit, nir, ntot)
    if (allocated(ints%bk)) deallocate(ints%bk)
    allocate(ints%bk(max(ntot,1_il)))
    o = 0
    do g = 1,nir
       if (ints%naux(g) == 0 .or. ints%npair(g) == 0) cycle
       read(unit) nrec, cpr
       do i = 1,nrec
          m = int(ints%naux(g),il)*(min(i*cpr, ints%npair(g)) - (i-1)*cpr)
          read(unit) ints%bk(o+1:o+m)
          o = o + m
       enddo
    enddo
    close(unit)

  end subroutine init_df_sym_dp

  subroutine mo_ints_df_sym_dp(ints, indices, int_vec)

    class(df_sym_dp)        :: ints
    integer(is), intent(in) :: indices(:,:)
    real(dp), intent(out)   :: int_vec(:)

    integer(is) :: i

    if (size(indices, dim=1) /= 4) stop 'mo_ints: indices dim=1 must equal 4'
    do i = 1,size(int_vec)
       int_vec(i) = mo_int_df_sym_dp(ints, indices(1,i), indices(2,i), indices(3,i), indices(4,i))
    enddo

  end subroutine mo_ints_df_sym_dp

  function mo_int_df_sym_dp(ints, i, j, k, l) result(int_val)

    class(df_sym_dp)        :: ints
    integer(is), intent(in) :: i, j, k, l
    real(dp)                :: int_val

    integer(is) :: ij, kl, g
    integer(il) :: p, q

    ij = pair_index(i,j)
    kl = pair_index(k,l)
    g = ints%psym(ij)
    int_val = 0.0_dp
    if (ints%psym(kl) /= g) return
    p = ints%pos(ij)
    q = ints%pos(kl)
    int_val = dot_product(ints%bk(p+1:p+ints%naux(g)), ints%bk(q+1:q+ints%naux(g)))

  end function mo_int_df_sym_dp

  subroutine finalize_df_sym_dp(ints)

    class(df_sym_dp) :: ints

    if (allocated(ints%h_core)) deallocate(ints%h_core)
    if (allocated(ints%psym)) deallocate(ints%psym, ints%pos)
    if (allocated(ints%bk)) deallocate(ints%bk)

  end subroutine finalize_df_sym_dp

  !-------------------------------------------------------------------
  ! single precision
  !-------------------------------------------------------------------
  subroutine init_df_sym_sp(ints, core_file, eri_file)

    class(df_sym_sp)   :: ints
    character(len=255) :: core_file
    character(len=255) :: eri_file

    integer(is) :: unit, nir, g, i, nrec, cpr
    integer(il) :: ntot, o, m

    call open_df_sym(ints, core_file, eri_file, unit, nir, ntot)
    if (allocated(ints%bk)) deallocate(ints%bk)
    allocate(ints%bk(max(ntot,1_il)))
    o = 0
    do g = 1,nir
       if (ints%naux(g) == 0 .or. ints%npair(g) == 0) cycle
       read(unit) nrec, cpr
       do i = 1,nrec
          m = int(ints%naux(g),il)*(min(i*cpr, ints%npair(g)) - (i-1)*cpr)
          read(unit) ints%bk(o+1:o+m)
          o = o + m
       enddo
    enddo
    close(unit)

  end subroutine init_df_sym_sp

  subroutine mo_ints_df_sym_sp(ints, indices, int_vec)

    class(df_sym_sp)        :: ints
    integer(is), intent(in) :: indices(:,:)
    real(dp), intent(out)   :: int_vec(:)

    integer(is) :: i

    if (size(indices, dim=1) /= 4) stop 'mo_ints: indices dim=1 must equal 4'
    do i = 1,size(int_vec)
       int_vec(i) = mo_int_df_sym_sp(ints, indices(1,i), indices(2,i), indices(3,i), indices(4,i))
    enddo

  end subroutine mo_ints_df_sym_sp

  function mo_int_df_sym_sp(ints, i, j, k, l) result(int_val)

    class(df_sym_sp)        :: ints
    integer(is), intent(in) :: i, j, k, l
    real(dp)                :: int_val

    integer(is) :: ij, kl, g
    integer(il) :: p, q

    ij = pair_index(i,j)
    kl = pair_index(k,l)
    g = ints%psym(ij)
    int_val = 0.0_dp
    if (ints%psym(kl) /= g) return
    p = ints%pos(ij)
    q = ints%pos(kl)
    int_val = dot_product(ints%bk(p+1:p+ints%naux(g)), ints%bk(q+1:q+ints%naux(g)))

  end function mo_int_df_sym_sp

  subroutine finalize_df_sym_sp(ints)

    class(df_sym_sp) :: ints

    if (allocated(ints%h_core)) deallocate(ints%h_core)
    if (allocated(ints%psym)) deallocate(ints%psym, ints%pos)
    if (allocated(ints%bk)) deallocate(ints%bk)

  end subroutine finalize_df_sym_sp

  !
  ! packed index of the pair (i,j)
  !
  pure function pair_index(i, j) result(ij)
    integer(is), intent(in) :: i, j
    integer(is)             :: ij, m
    m = max(i,j)
    ij = m*(m-1)/2 + min(i,j)
  end function pair_index

end module df_symmod
