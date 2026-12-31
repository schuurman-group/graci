!**********************************************************************
! scf_sym: point-group symmetry of the SCF session (D2h and its
! subgroups, molecule in the standard orientation: every operation is
! a sign change of x, y, z). The module holds the tables of the AOs
! from libsym (an operation R maps AO m onto fsgn(m,R) times AO
! fimg(m,R)) and applies libsym's projectors to the quantities of a
! skeleton quadrature (Dupuis and King): when the grid of the session
! holds one point u of every orbit of the group with the weight
! m_u w_u (scf_grid: gskel), the sums over it are skeleton sums, and
! for a totally symmetric density
!   E_xc = sum_u m_u w_u e_u                       (nothing to do)
!   V    = P_1(V_skel)                             (sym_matrix)
!   V c  = P_g(V_skel c), c an orbital of irrep g  (sym_columns)
! with the projectors P_g on the irreps (P_1: totally symmetric).
!
! The module also keeps the images of the atoms under the operations
! and gives the gradient kernels access to libsym's petite list over
! pairs and triples of atoms (sym_lead_atoms, sym_triple_weights,
! sym_pair_weights): for a totally symmetric density only one
! representative of every orbit of atom pairs or triples is computed,
! with the size of the orbit as its weight, and the caller projects the
! sum onto the group. The fitted three-index density has to be
! symmetric to rounding error for this: its slices at the aux functions
! that the petite list reads are projected (sym_fitted; the tables of
! the aux functions come from scf_set_aux_symmetry). pl_stat describes
! the petite list of the last SCF gradient.
!
! Symmetry-adapted functions (SOs, libsym's sym_so): sym_set keeps the
! tables so_n, so_idx, so_coef of the AO basis, sym_set_aux those of the
! auxiliary basis (sq_n, sq_idx, sq_coef, sq_len). A totally symmetric
! matrix has one square block per irrep in the SO basis, stored one
! after the other in the order of the irreps (so_off, so_ntot).
! They serve the DF tensor in the SO basis (scf_df_sym).
!
! libsym is a separate shared library; its bind(C) routines are called
! through the interface blocks below (no module files are shared).
!**********************************************************************
module scf_sym

  use scf_constants
  use scf_io

  implicit none

  integer(is)              :: sym_code = 0, sym_nfn = 0, sym_nop = 0
  integer(is), allocatable :: sym_fimg(:,:), sym_fsgn(:,:)
  integer(is)              :: sym_chi(8,8) = 0        ! (operation, irrep)
  integer(is)              :: sym_ops(3,8) = 1        ! signs of x, y, z under the operations
  integer(is)              :: sym_prod(8,8) = 0       ! product of two irreps (all numbered from 1)

  ! symmetry-adapted functions of the AO basis: number per irrep, SO of
  ! an irrep that contains a function (0: none), its coefficient
  integer(is)              :: so_n(8) = 0, so_off(8) = 0, so_ntot = 0
  integer(is), allocatable :: so_idx(:,:)
  real(dp), allocatable    :: so_coef(:,:)
  ! the same of the auxiliary basis, with the lengths of the orbits
  integer(is)              :: sq_n(8) = 0
  integer(is), allocatable :: sq_idx(:,:), sq_len(:)
  real(dp), allocatable    :: sq_coef(:,:)

  ! images and signs of the auxiliary functions
  integer(is)              :: sym_naux = 0
  integer(is), allocatable :: sym_pimg(:,:), sym_psgn(:,:)

  ! images of the atoms: operation R maps atom a onto sym_aimg(a,R)
  integer(is)              :: sym_natm = 0
  integer(is), allocatable :: sym_aimg(:,:)

  ! largest deviation of a density from its totally symmetric projection
  ! that the petite list of the gradient accepts
  real(dp), parameter      :: pl_tol = 1.0e-8_dp

  ! petite list of the last SCF gradient: 1 operations used (0: full
  ! list), 2 integral values of the full list of the 3-centre term, 3
  ! values made, 4, 5 deviations of the density and of the
  ! energy-weighted density from their projections, 6 densities not
  ! symmetric, full list used (1/0), 7 aux tiles kept, 8 asked for (1/0),
  ! 9 largest part of an occupied orbital outside its irrep
  real(dp)                 :: pl_stat(10) = 0.0_dp

  ! statistics: seconds in the projections and the start test, number of
  ! projected matrices, largest part of an orbital outside its irrep,
  ! largest deviation of a start density from its projection
  real(dp)                 :: time_sym = 0.0_dp, sym_resid = 0.0_dp, sym_start_dev = 0.0_dp
  integer(is)              :: sym_nproj = 0

  interface

     subroutine sym_group_info(code, nop, ops, chi, prod, opname, irrname, ierr) &
          bind(c, name='sym_group_info')
       import :: is
       integer(is), intent(in)  :: code
       integer(is), intent(out) :: nop, ops(3,8), chi(8,8), prod(8,8), opname(3,8), irrname(3,8), ierr
     end subroutine sym_group_info

     subroutine sym_project_matrix(code, irrep, n, fimg, fsgn, A, B, ierr) &
          bind(c, name='sym_project_matrix')
       import :: is, dp
       integer(is), intent(in)  :: code, irrep, n, fimg(n,*), fsgn(n,*)
       real(dp), intent(in)     :: A(n,n)
       real(dp), intent(out)    :: B(n,n)
       integer(is), intent(out) :: ierr
     end subroutine sym_project_matrix

     subroutine sym_project_columns(code, irrep, n, fimg, fsgn, ncol, Y, ierr) &
          bind(c, name='sym_project_columns')
       import :: is, dp
       integer(is), intent(in)  :: code, irrep, n, fimg(n,*), fsgn(n,*), ncol
       real(dp), intent(inout)  :: Y(n,ncol)
       integer(is), intent(out) :: ierr
     end subroutine sym_project_columns

     subroutine sym_column_irreps(code, n, fimg, fsgn, ncol, Y, irr, resid, ierr) &
          bind(c, name='sym_column_irreps')
       import :: is, dp
       integer(is), intent(in)  :: code, n, fimg(n,*), fsgn(n,*), ncol
       real(dp), intent(in)     :: Y(n,ncol)
       integer(is), intent(out) :: irr(ncol), ierr
       real(dp), intent(out)    :: resid(ncol)
     end subroutine sym_column_irreps

     subroutine sym_check_images(natm, nsym, simg, ierr) bind(c, name='sym_check_images')
       import :: is
       integer(is), intent(in)  :: natm, nsym, simg(natm,*)
       integer(is), intent(out) :: ierr
     end subroutine sym_check_images

     subroutine sym_lead_atoms(natm, nsym, simg, lead, ierr) bind(c, name='sym_lead_atoms')
       import :: is
       integer(is), intent(in)  :: natm, nsym, simg(natm,*)
       integer(is), intent(out) :: lead(natm), ierr
     end subroutine sym_lead_atoms

     subroutine sym_triple_weights(natm, nsym, simg, ordered, c, a, nb, b, w, ierr) &
          bind(c, name='sym_triple_weights')
       import :: is
       integer(is), intent(in)  :: natm, nsym, simg(natm,*), ordered, c, a, nb, b(*)
       integer(is), intent(out) :: w(*), ierr
     end subroutine sym_triple_weights

     subroutine sym_pair_weights(natm, nsym, simg, a, nb, b, w, ierr) bind(c, name='sym_pair_weights')
       import :: is
       integer(is), intent(in)  :: natm, nsym, simg(natm,*), a, nb, b(*)
       integer(is), intent(out) :: w(*), ierr
     end subroutine sym_pair_weights

     subroutine sym_so_tables(code, n, fimg, fsgn, nso, idx, coef, ln, ierr) bind(c, name='sym_so_tables')
       import :: is, dp
       integer(is), intent(in)  :: code, n, fimg(n,*), fsgn(n,*)
       integer(is), intent(out) :: nso(8), idx(n,8), ln(n), ierr
       real(dp), intent(out)    :: coef(n,8)
     end subroutine sym_so_tables
     subroutine sym_so_layout(code, irrep, nso, off, ntot, ierr) bind(c, name='sym_so_layout')
       import :: is
       integer(is), intent(in)  :: code, irrep, nso(8)
       integer(is), intent(out) :: off(8,8), ntot, ierr
     end subroutine sym_so_layout
     subroutine sym_to_blocks(code, irrep, n, nso, idx, coef, A, ntot, blocks, ierr) bind(c, name='sym_to_blocks')
       import :: is, dp
       integer(is), intent(in)  :: code, irrep, n, nso(8), idx(n,8), ntot
       real(dp), intent(in)     :: coef(n,8), A(n,n)
       real(dp), intent(out)    :: blocks(ntot)
       integer(is), intent(out) :: ierr
     end subroutine sym_to_blocks
     subroutine sym_from_blocks(code, n, nso, idx, coef, ntot, blocks, A, ierr) bind(c, name='sym_from_blocks')
       import :: is, dp
       integer(is), intent(in)  :: code, n, nso(8), idx(n,8), ntot
       real(dp), intent(in)     :: coef(n,8), blocks(ntot)
       real(dp), intent(out)    :: A(n,n)
       integer(is), intent(out) :: ierr
     end subroutine sym_from_blocks
     subroutine sym_project_fitted(nsym, naux, pimg, psgn, n1, ch1, n2, ch2, A, ierr) &
          bind(c, name='sym_project_fitted')
       import :: is, dp
       integer(is), intent(in)  :: nsym, naux, n1, n2
       integer(is), intent(in)  :: pimg(naux,*), psgn(naux,*), ch1(n1,*), ch2(n2,*)
       real(dp), intent(inout)  :: A(n1,n2,*)
       integer(is), intent(out) :: ierr
     end subroutine sym_project_fitted

  end interface

contains

!######################################################################
! sym_set: group (libsym code), the AO tables fimg, fsgn (nfn,nop) and
! the images of the atoms aimg(natm,nop);
! ierr 1: unknown group or nop is not its order; 2: a table entry is
! not an image (index out of range, sign not +-1, identity not first);
! 3: the atom images are not those of a group (sym_check_images)
!######################################################################
  subroutine sym_set(code, nfn, nop, fimg, fsgn, natm, aimg, ierr)

    integer(is), intent(in)  :: code, nfn, nop, fimg(nfn,nop), fsgn(nfn,nop), natm, aimg(natm,nop)
    integer(is), intent(out) :: ierr

    integer(is) :: n, ops(3,8), chi(8,8), prod(8,8), opname(3,8), irrname(3,8), ie, m
    integer(is), allocatable :: len1(:)

    ierr = 0
    call sym_release()
    call sym_group_info(code, n, ops, chi, prod, opname, irrname, ie)
    if (ie /= 0 .or. n /= nop .or. nfn < 1) then
       ierr = 1
       return
    endif
    if (minval(fimg) < 1 .or. maxval(fimg) > nfn .or. any(abs(fsgn) /= 1)) then
       ierr = 2
       return
    endif
    do m = 1, nfn
       if (fimg(m,1) /= m .or. fsgn(m,1) /= 1) then
          ierr = 2
          return
       endif
    enddo
    ie = 1
    if (natm >= 1) call sym_check_images(natm, nop, aimg, ie)
    if (ie /= 0) then
       ierr = 3
       return
    endif
    ! symmetry-adapted functions
    allocate(so_idx(nfn,8), so_coef(nfn,8), len1(nfn))
    call sym_so_tables(code, nfn, fimg, fsgn, so_n, so_idx, so_coef, len1, ie)
    if (ie /= 0) then
       deallocate(so_idx, so_coef)
       ierr = 2
       return
    endif
    so_off = 0
    so_ntot = 0
    do m = 1, nop
       so_off(m) = so_ntot
       so_ntot = so_ntot + so_n(m)**2
    enddo
    sym_prod = prod + 1
    allocate(sym_fimg(nfn,nop), sym_fsgn(nfn,nop), sym_aimg(natm,nop))
    sym_fimg = fimg
    sym_fsgn = fsgn
    sym_aimg = aimg
    sym_code = code
    sym_nfn = nfn
    sym_nop = nop
    sym_natm = natm
    sym_chi = chi
    sym_ops = ops

  end subroutine sym_set

!######################################################################
! sym_set_aux: images and signs of the auxiliary functions (naux,nop)
! under the operations of the group given to sym_set; ierr 1: no group
! or nop differs; 2: a table entry is not an image
!######################################################################
  subroutine sym_set_aux(naux, nop, pimg, psgn, ierr)

    integer(is), intent(in)  :: naux, nop, pimg(naux,nop), psgn(naux,nop)
    integer(is), intent(out) :: ierr
    integer(is) :: ie

    ierr = 1
    if (sym_code == 0 .or. nop /= sym_nop .or. naux < 1) return
    ierr = 2
    if (minval(pimg) < 1 .or. maxval(pimg) > naux .or. any(abs(psgn) /= 1)) return
    ierr = 0
    if (allocated(sym_pimg)) deallocate(sym_pimg, sym_psgn, sq_idx, sq_coef, sq_len)
    allocate(sym_pimg(naux,nop), sym_psgn(naux,nop), sq_idx(naux,8), sq_coef(naux,8), sq_len(naux))
    sym_pimg = pimg
    sym_psgn = psgn
    sym_naux = naux
    call sym_so_tables(sym_code, naux, pimg, psgn, sq_n, sq_idx, sq_coef, sq_len, ie)
    if (ie /= 0) then
       deallocate(sym_pimg, sym_psgn, sq_idx, sq_coef, sq_len)
       sym_naux = 0
       ierr = 2
    endif

  end subroutine sym_set_aux

  subroutine sym_release()
    if (allocated(sym_fimg)) deallocate(sym_fimg, sym_fsgn)
    if (allocated(sym_aimg)) deallocate(sym_aimg)
    if (allocated(sym_pimg)) deallocate(sym_pimg, sym_psgn, sq_idx, sq_coef, sq_len)
    if (allocated(so_idx)) deallocate(so_idx, so_coef)
    so_n = 0; so_off = 0; so_ntot = 0
    sq_n = 0
    sym_prod = 0
    sym_naux = 0
    sym_code = 0
    sym_nfn = 0
    sym_nop = 0
    sym_natm = 0
  end subroutine sym_release

!######################################################################
! sym_matrix: V <- its projection onto the totally symmetric irrep
!######################################################################
  subroutine sym_matrix(n, V)

    integer(is), intent(in) :: n
    real(dp), intent(inout) :: V(n,n)

    real(dp), allocatable :: W(:,:)
    integer(is) :: ierr
    real(dp)    :: t0

    t0 = wall_time()
    allocate(W(n,n))
    call sym_project_matrix(sym_code, 0_is, n, sym_fimg, sym_fsgn, V, W, ierr)
    if (ierr /= 0) call sym_abort('sym_project_matrix', ierr)
    V = W
    deallocate(W)
    sym_nproj = sym_nproj + 1
    time_sym = time_sym + wall_time() - t0

  end subroutine sym_matrix

!######################################################################
! so_blocks: diagonal blocks (so_ntot) of the AO matrix A in the SO
! basis; so_matrix: the AO matrix with the given blocks. aux_blocks:
! the blocks of a matrix in the auxiliary basis
!######################################################################
  subroutine so_blocks(n, A, Ab)
    integer(is), intent(in) :: n
    real(dp), intent(in)    :: A(n,n)
    real(dp), intent(out)   :: Ab(so_ntot)
    integer(is) :: ierr
    call sym_to_blocks(sym_code, 0_is, n, so_n, so_idx, so_coef, A, so_ntot, Ab, ierr)
    if (ierr /= 0) call sym_abort('sym_to_blocks', ierr)
  end subroutine so_blocks

  subroutine so_matrix(n, Ab, A)
    integer(is), intent(in) :: n
    real(dp), intent(in)    :: Ab(so_ntot)
    real(dp), intent(out)   :: A(n,n)
    integer(is) :: ierr
    call sym_from_blocks(sym_code, n, so_n, so_idx, so_coef, so_ntot, Ab, A, ierr)
    if (ierr /= 0) call sym_abort('sym_from_blocks', ierr)
  end subroutine so_matrix

  subroutine aux_blocks(naux, V, ntot, Vb)
    integer(is), intent(in) :: naux, ntot
    real(dp), intent(in)    :: V(naux,naux)
    real(dp), intent(out)   :: Vb(ntot)
    integer(is) :: ierr
    call sym_to_blocks(sym_code, 0_is, naux, sq_n, sq_idx, sq_coef, V, ntot, Vb, ierr)
    if (ierr /= 0) call sym_abort('sym_to_blocks', ierr)
  end subroutine aux_blocks

!######################################################################
! sym_columns: column j of Y <- its projection onto the irrep of
! column j of C (orbitals that each belong to one irrep; the largest
! norm of a part outside the irrep is kept in sym_resid)
!######################################################################
  subroutine sym_columns(n, ncol, C, Y)

    integer(is), intent(in) :: n, ncol
    real(dp), intent(in)    :: C(n,ncol)
    real(dp), intent(inout) :: Y(n,ncol)

    integer(is), allocatable :: irr(:)
    real(dp), allocatable    :: resid(:)
    integer(is) :: j, ierr
    real(dp)    :: t0

    if (ncol < 1) return
    t0 = wall_time()
    allocate(irr(ncol), resid(ncol))
    call sym_column_irreps(sym_code, n, sym_fimg, sym_fsgn, ncol, C, irr, resid, ierr)
    if (ierr /= 0) call sym_abort('sym_column_irreps', ierr)
    sym_resid = max(sym_resid, maxval(resid))
    do j = 1, ncol
       call sym_project_columns(sym_code, irr(j), n, sym_fimg, sym_fsgn, 1_is, Y(1,j), ierr)
       if (ierr /= 0) call sym_abort('sym_project_columns', ierr)
    enddo
    deallocate(irr, resid)
    time_sym = time_sym + wall_time() - t0

  end subroutine sym_columns

!######################################################################
! sym_characters: characters ch(ncol,nop) of the columns of C under the
! operations of the group; resid: largest norm of the part of a column
! outside its irrep
!######################################################################
  subroutine sym_characters(n, ncol, C, ch, resid)

    integer(is), intent(in)  :: n, ncol
    real(dp), intent(in)     :: C(n,ncol)
    integer(is), intent(out) :: ch(ncol,sym_nop)
    real(dp), intent(out)    :: resid

    integer(is) :: irr(ncol), j, k, ierr
    real(dp)    :: res(ncol)

    call sym_column_irreps(sym_code, n, sym_fimg, sym_fsgn, ncol, C, irr, res, ierr)
    if (ierr /= 0) call sym_abort('sym_column_irreps', ierr)
    resid = maxval(res)
    do k = 1, sym_nop
       do j = 1, ncol
          ch(j,k) = sym_chi(k, irr(j)+1)
       enddo
    enddo

  end subroutine sym_characters

!######################################################################
! sym_fitted: totally symmetric projection of the slices A(:,:,P) of a
! fitted quantity at the aux functions P that lead their orbit; ch: the
! characters of the first two indices (n = 1 and ch = 1: a vector A(P))
!######################################################################
  subroutine sym_fitted(n, ch, naux, A)

    integer(is), intent(in) :: n, ch(n,sym_nop), naux
    real(dp), intent(inout) :: A(n,n,naux)
    integer(is) :: ierr

    call sym_project_fitted(sym_nop, naux, sym_pimg, sym_psgn, n, ch, n, ch, A, ierr)
    if (ierr /= 0) call sym_abort('sym_project_fitted', ierr)

  end subroutine sym_fitted

!######################################################################
! sym_asymmetry: largest element of D - P_1(D); P_1(D) is returned in W
!######################################################################
  function sym_asymmetry(n, D, W) result(dev)

    integer(is), intent(in) :: n
    real(dp), intent(in)    :: D(n,n)
    real(dp), intent(out)   :: W(n,n)
    real(dp)    :: dev
    integer(is) :: ierr, j

    call sym_project_matrix(sym_code, 0_is, n, sym_fimg, sym_fsgn, D, W, ierr)
    if (ierr /= 0) call sym_abort('sym_project_matrix', ierr)
    dev = 0.0_dp
    do j = 1, n
       dev = max(dev, maxval(abs(D(:,j) - W(:,j))))
    enddo

  end function sym_asymmetry

  subroutine sym_abort(name, ierr)
    character(len=*), intent(in) :: name
    integer(is), intent(in)      :: ierr
    write(6,'(/,1x,3a,i0,/)') 'libscf: ', name, ' failed, error ', ierr
    flush(6)
    error stop 1
  end subroutine sym_abort

end module scf_sym
