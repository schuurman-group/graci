!**********************************************************************
! scf_blocks: block-diagonal matrices of the solver
!
! Every totally symmetric matrix of the SCF (h, S, F, D, the Roothaan
! matrix, the DIIS vectors) is block diagonal in a basis of
! symmetry-adapted functions (SOs) U, one block per irrep. Such a matrix
! is stored as one array of bk_tot elements: the blocks one after the
! other, each a full square, column-major,
!   block i:  bk_n(i) functions, irrep id bk_id(i), elements bk_o(i)+1..,
!             functions bk_f(i)+1.. of the SO basis.
! Sums, scalings and traces of products of symmetric matrices are then
! operations on the arrays; a matrix product is one product per block.
! Operators (h, S, F, J, K, V) are transformed with U^T A U, densities
! and orbitals are coefficients in the SO basis (D_AO = U D U^T); U is
! orthogonal, so both transformations are the inverse of each other. A
! matrix that is not totally symmetric is projected by U^T A U.
!
! Orbitals: column k belongs to one block ic(k); as a vector over all
! SOs (nao) only the part of its block is not zero.
!
! Kinds of basis (bk_kind):
!   1  the AOs themselves and one block (no symmetry): the array is the
!      AO matrix, the transformations are copies
!   2  libsym's SOs (scf_sym: so_idx, so_coef): at most 8 coefficients
!      per SO, a few operations per matrix element
!   3  any other orthonormal SOs given by the caller (a point group that
!      libsym does not have): dense products
! blk_give keeps what the caller gives, blk_select chooses the kind for
! an SCF, blk_single takes the AOs (scf_fock_eval: orbitals without
! symmetry are allowed there).
!**********************************************************************
module scf_blocks

  use scf_constants
  use scf_io
  use scf_sym

  implicit none

  ! the SOs of the caller: the irreps one after the other
  integer(is)              :: gv_nao = 0
  integer(is), allocatable :: gv_n(:), gv_id(:)
  real(dp), allocatable    :: gv_so(:,:)

  ! layout in use; bk_of(p): the block of function p
  integer(is)              :: bk_kind = 0, bk_num = 0, bk_nao = 0, bk_tot = 0
  integer(is), allocatable :: bk_n(:), bk_id(:), bk_f(:), bk_o(:), bk_of(:)

  external :: dgemm
  private  :: dgemm

contains

!######################################################################
! blk_give: so(nao,nao) = the symmetry-adapted functions of the irreps
! one after the other (n(i) columns each, irrep ids ids(i), numbered as
! in PySCF and libsym from 0); the identity and one irrep without
! symmetry. ierr 1: the numbers do not add up to nao
!######################################################################
  subroutine blk_give(nao, nir, n, ids, so, ierr)

    integer(is), intent(in)  :: nao, nir, n(nir), ids(nir)
    real(dp), intent(in)     :: so(nao,nao)
    integer(is), intent(out) :: ierr

    call blk_free()
    ierr = 1
    if (sum(n) /= nao) return
    ierr = 0
    allocate(gv_n(nir), gv_id(nir), gv_so(nao,nao))
    gv_n = n
    gv_id = ids
    gv_so = so
    gv_nao = nao

  end subroutine blk_give

  subroutine blk_free()
    if (allocated(gv_n)) deallocate(gv_n, gv_id, gv_so)
    if (allocated(bk_n)) deallocate(bk_n, bk_id, bk_f, bk_o, bk_of)
    gv_nao = 0
    bk_kind = 0; bk_num = 0; bk_nao = 0; bk_tot = 0
  end subroutine blk_free

!######################################################################
! blk_select: layout for the SOs of blk_give. They are libsym's (kind 2)
! if they agree with the tables of scf_set_symmetry. ierr 1: no SOs;
! 2: they are not orthonormal
!######################################################################
  subroutine blk_select(ierr)

    integer(is), intent(out) :: ierr
    real(dp), allocatable :: G(:,:)
    integer(is) :: nao, i, k, m, r, f
    logical     :: same

    ierr = 1
    if (gv_nao == 0) return
    ierr = 0
    nao = gv_nao
    allocate(G(nao,nao))

    ! libsym's tables
    same = sym_nfn == nao
    G = 0.0_dp
    f = 0
    do i = 1, size(gv_n)
       if (.not. same) exit
       r = gv_id(i) + 1
       same = r >= 1 .and. r <= sym_nop
       ! libsym stores the blocks in the order of the irreps
       if (i > 1) same = same .and. gv_id(i) > gv_id(i-1)
       if (.not. same) exit
       same = gv_n(i) == so_n(r)
       if (.not. same) exit
       do m = 1, nao
          if (so_idx(m,r) > 0) G(m,f+so_idx(m,r)) = so_coef(m,r)
       enddo
       f = f + gv_n(i)
    enddo
    if (same) same = maxval(abs(G - gv_so)) < 1.0e-12_dp
    if (same) then
       call layout(2, nao, size(gv_n), gv_n, gv_id)
       deallocate(G)
       return
    endif

    ! the AOs
    if (size(gv_n) == 1) then
       G = gv_so
       do k = 1, nao
          G(k,k) = G(k,k) - 1.0_dp
       enddo
       if (maxval(abs(G)) == 0.0_dp) then
          call layout(1, nao, 1, gv_n, gv_id)
          deallocate(G)
          return
       endif
    endif

    ! other SOs
    call dgemm('T', 'N', nao, nao, nao, 1.0_dp, gv_so, nao, gv_so, nao, 0.0_dp, G, nao)
    do k = 1, nao
       G(k,k) = G(k,k) - 1.0_dp
    enddo
    if (maxval(abs(G)) > 1.0e-10_dp) ierr = 2
    call layout(3, nao, size(gv_n), gv_n, gv_id)
    deallocate(G)

  end subroutine blk_select

!######################################################################
! blk_single: the AO basis as one block
!######################################################################
  subroutine blk_single(nao)
    integer(is), intent(in) :: nao
    integer(is) :: n(1), id(1)
    n = nao
    id = 0
    call layout(1, nao, 1, n, id)
  end subroutine blk_single

  subroutine layout(kind, nao, nb, n, id)
    integer(is), intent(in) :: kind, nao, nb, n(nb), id(nb)
    integer(is) :: i
    if (allocated(bk_n)) deallocate(bk_n, bk_id, bk_f, bk_o, bk_of)
    allocate(bk_n(nb), bk_id(nb), bk_f(nb), bk_o(nb), bk_of(nao))
    bk_kind = kind
    bk_nao = nao
    bk_num = nb
    bk_n = n
    bk_id = id
    bk_tot = 0
    bk_f(1) = 0
    do i = 1, nb
       if (i > 1) bk_f(i) = bk_f(i-1) + n(i-1)
       bk_o(i) = bk_tot
       bk_tot = bk_tot + n(i)*n(i)
       bk_of(bk_f(i)+1:bk_f(i)+n(i)) = i
    enddo
  end subroutine layout

!######################################################################
! blk_from_ao: the blocks of U^T A U (A symmetric)
!######################################################################
  subroutine blk_from_ao(nao, A, Ab)

    integer(is), intent(in) :: nao
    real(dp), intent(in)    :: A(nao,nao)
    real(dp), intent(out)   :: Ab(bk_tot)
    real(dp), allocatable   :: T(:,:)
    integer(is) :: i, n, j, o

    select case (bk_kind)
    case (1)
       do j = 1, nao
          o = (j-1)*nao
          Ab(o+1:o+nao) = A(:,j)
       enddo
    case (2)
       ! the irreps without functions, which are not in the layout, have
       ! no elements: libsym's storage is the same
       call so_blocks(nao, A, Ab)
    case default
       allocate(T(nao,nao))
       do i = 1, bk_num
          n = bk_n(i)
          if (n == 0) cycle
          call dgemm('N', 'N', nao, n, nao, 1.0_dp, A, nao, gv_so(1,bk_f(i)+1), nao, 0.0_dp, T, nao)
          call dgemm('T', 'N', n, n, nao, 1.0_dp, gv_so(1,bk_f(i)+1), nao, T, nao, 0.0_dp, Ab(bk_o(i)+1), n)
       enddo
       deallocate(T)
    end select

  end subroutine blk_from_ao

!######################################################################
! blk_to_ao: the AO matrix U A U^T
!######################################################################
  subroutine blk_to_ao(nao, Ab, A)

    integer(is), intent(in) :: nao
    real(dp), intent(in)    :: Ab(bk_tot)
    real(dp), intent(out)   :: A(nao,nao)
    real(dp), allocatable   :: T(:,:)
    integer(is) :: i, n, j, o

    select case (bk_kind)
    case (1)
       do j = 1, nao
          o = (j-1)*nao
          A(:,j) = Ab(o+1:o+nao)
       enddo
    case (2)
       call so_matrix(nao, Ab, A)
    case default
       allocate(T(nao,nao))
       A = 0.0_dp
       do i = 1, bk_num
          n = bk_n(i)
          if (n == 0) cycle
          call dgemm('N', 'N', nao, n, n, 1.0_dp, gv_so(1,bk_f(i)+1), nao, Ab(bk_o(i)+1), n, 0.0_dp, T, nao)
          call dgemm('N', 'T', nao, nao, n, 1.0_dp, T, nao, gv_so(1,bk_f(i)+1), nao, 1.0_dp, A, nao)
       enddo
       deallocate(T)
    end select

  end subroutine blk_to_ao

!######################################################################
! blk_cols_ao: AO coefficients X of the columns Y over the SOs, column k
! in block ic(k)
!######################################################################
  subroutine blk_cols_ao(nao, nc, ic, Y, X)

    integer(is), intent(in) :: nao, nc, ic(nc)
    real(dp), intent(in)    :: Y(nao,nc)
    real(dp), intent(out)   :: X(nao,nc)
    integer(is) :: k, m, r, f, j

    do k = 1, nc
       f = bk_f(ic(k))
       select case (bk_kind)
       case (1)
          X(:,k) = Y(:,k)
       case (2)
          r = bk_id(ic(k)) + 1
          do m = 1, nao
             X(m,k) = 0.0_dp
             if (so_idx(m,r) > 0) X(m,k) = so_coef(m,r)*Y(f+so_idx(m,r),k)
          enddo
       case default
          X(:,k) = 0.0_dp
          do j = f + 1, f + bk_n(ic(k))
             X(:,k) = X(:,k) + Y(j,k)*gv_so(:,j)
          enddo
       end select
    enddo

  end subroutine blk_cols_ao

!######################################################################
! blk_cols_so: U^T X for the columns X, only the part in block ic(k) of
! column k (the projection onto its irrep)
!######################################################################
  subroutine blk_cols_so(nao, nc, ic, X, Y)

    integer(is), intent(in) :: nao, nc, ic(nc)
    real(dp), intent(in)    :: X(nao,nc)
    real(dp), intent(out)   :: Y(nao,nc)
    integer(is) :: k, m, r, f, j

    do k = 1, nc
       f = bk_f(ic(k))
       select case (bk_kind)
       case (1)
          Y(:,k) = X(:,k)
       case (2)
          r = bk_id(ic(k)) + 1
          Y(:,k) = 0.0_dp
          do m = 1, nao
             if (so_idx(m,r) > 0) Y(f+so_idx(m,r),k) = Y(f+so_idx(m,r),k) + so_coef(m,r)*X(m,k)
          enddo
       case default
          Y(:,k) = 0.0_dp
          do j = f + 1, f + bk_n(ic(k))
             Y(j,k) = dot_product(gv_so(:,j), X(:,k))
          enddo
       end select
    enddo

  end subroutine blk_cols_so

!######################################################################
! blk_mul: C = f op(A) op(B) + beta C, block by block
!######################################################################
  subroutine blk_mul(ta, tb, f, A, B, beta, C)

    character(len=1), intent(in) :: ta, tb
    real(dp), intent(in)         :: f, beta, A(bk_tot), B(bk_tot)
    real(dp), intent(inout)      :: C(bk_tot)
    integer(is) :: i, n, o

    do i = 1, bk_num
       n = bk_n(i)
       if (n == 0) cycle
       o = bk_o(i) + 1
       call dgemm(ta, tb, n, n, n, f, A(o), n, B(o), n, beta, C(o), n)
    enddo

  end subroutine blk_mul

!######################################################################
! blk_transpose: B = A^T
!######################################################################
  subroutine blk_transpose(A, B)
    real(dp), intent(in)  :: A(bk_tot)
    real(dp), intent(out) :: B(bk_tot)
    integer(is) :: i
    do i = 1, bk_num
       if (bk_n(i) > 0) call one(bk_n(i), A(bk_o(i)+1), B(bk_o(i)+1))
    enddo
  contains
    subroutine one(n, P, Q)
      integer(is), intent(in) :: n
      real(dp), intent(in)    :: P(n,n)
      real(dp), intent(out)   :: Q(n,n)
      Q = transpose(P)
    end subroutine one
  end subroutine blk_transpose

end module scf_blocks
