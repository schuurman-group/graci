!**********************************************************************
! scf_resp_blocks: the occupied orbitals and the density-fitting tensor
! of the SCF state in the form that response quantities (nuclear
! derivatives, products with the orbital Hessian) work with: blocks of
! irreps for functions, auxiliary functions and occupied orbitals.
! Without symmetry there is one irrep and the blocks are the AO arrays
! themselves (no copies of the large ones), so there is one code.
!
! Irreps are numbered from 1 (1: totally symmetric), prd is their
! product. Functions: rb_fn(g) SOs of irrep g; function m belongs to the
! SO rb_fidx(m,g) with the coefficient rb_fcoef(m,g) (0: to none); the
! same for the aux functions (rb_qn, rb_qidx, rb_qcoef).
! Occupied orbitals: the columns 1..rb_ka of X (closed: 1..rb_kb), of
! which the i-th of irrep g is rb_col(i,g), closed ones first
! (rb_nc(g) of rb_no(g)).
!   n_k = 2 (closed) or 1 (open), w_kl = 2 for two closed orbitals, else 1
! Tensors in the representation B^Q = sum_P (L^-1)_QP (..|P), (P|Q) =
! L L^T, for which sum_Q replaces sum_PQ (..|P) V^-1_PQ (Q|..):
!   rb_y(g,h)%p(m,Q,l)   (m l|Q), function m in g, orbital l in h
!   rb_zf(g,h)%a(Q,k,l)  (k l|Q), orbitals k in g, l in h
!   rb_zp(G)%a(Q,kl)     the same for the pairs k >= l whose product is G
!   rb_j(Q)              sum_k n_k (k k|Q), Q totally symmetric
! Pairs of product G: ip = 1..rb_pn(G) are the columns rb_pk, rb_pl of X
! (packed number rb_pkl = k(k-1)/2 + l), rb_pidx(k,l) their number ip.
!**********************************************************************
module scf_resp_blocks

  use scf_constants
  use scf_io
  use scf_df, only: Yslab, Xy, ky_a, ky_b, jq_last, y_valid, df_half
  use scf_df_sym, only: dfs_ready, tb, xs, jqs, Yb, yoff, ys_valid, dfs_jk_blocks
  use scf_sym, only: sym_nop, sym_prod, so_n, so_idx, so_coef, so_ntot, sq_n, sq_idx, sq_coef
  !$ use omp_lib

  implicit none

  type r2_t
     real(dp), allocatable :: a(:,:)
  end type r2_t
  type r3_t
     real(dp), allocatable :: a(:,:,:)
  end type r3_t
  type p2_t
     real(dp), pointer, contiguous :: p(:,:) => null()
  end type p2_t
  type p3_t
     real(dp), pointer, contiguous :: p(:,:,:) => null()
  end type p3_t

  logical     :: rb_ready = .false.
  integer(is) :: nir = 1, prd(8,8) = 1
  integer(is) :: rb_nao = 0, rb_naux = 0, rb_ka = 0, rb_kb = 0
  integer(is) :: rb_fn(8) = 0, rb_qn(8) = 0, rb_no(8) = 0, rb_nc(8) = 0, rb_pn(8) = 0
  integer(is), allocatable :: rb_fidx(:,:), rb_qidx(:,:), rb_col(:,:), rb_og(:), rb_oi(:)
  real(dp), allocatable    :: rb_fcoef(:,:), rb_qcoef(:,:)
  integer(is), allocatable :: rb_pk(:,:), rb_pl(:,:), rb_pkl(:,:), rb_pidx(:,:)
  type(r2_t)               :: rb_x(8), rb_zp(8)
  type(r3_t)               :: rb_zf(8,8)
  type(p3_t)               :: rb_y(8,8)
  type(p2_t)               :: rb_l(8)
  real(dp), allocatable    :: rb_j(:)

  external :: dgemm
  private  :: dgemm

contains

  subroutine rb_free()
    integer(is) :: g, h
    do g = 1, 8
       if (allocated(rb_x(g)%a)) deallocate(rb_x(g)%a)
       if (allocated(rb_zp(g)%a)) deallocate(rb_zp(g)%a)
       nullify(rb_l(g)%p)
       do h = 1, 8
          if (allocated(rb_zf(g,h)%a)) deallocate(rb_zf(g,h)%a)
          nullify(rb_y(g,h)%p)
       enddo
    enddo
    if (allocated(rb_fidx)) deallocate(rb_fidx, rb_fcoef, rb_qidx, rb_qcoef, rb_col, rb_og, rb_oi)
    if (allocated(rb_pk)) deallocate(rb_pk, rb_pl, rb_pkl, rb_pidx)
    if (allocated(rb_j)) deallocate(rb_j)
    rb_ready = .false.
  end subroutine rb_free

  pure function rb_occ(k) result(n)
    integer(is), intent(in) :: k
    real(dp) :: n
    n = 1.0_dp
    if (k <= rb_kb) n = 2.0_dp
  end function rb_occ

  pure function rb_w(k, l) result(w)
    integer(is), intent(in) :: k, l
    real(dp) :: w
    w = 1.0_dp
    if (k <= rb_kb .and. l <= rb_kb) w = 2.0_dp
  end function rb_w

!######################################################################
! rb_set: the blocks of the state that the last Fock build left in
! scf_df / scf_df_sym (tensor in the SO basis: irreps of the group, else
! one block). Lc: Cholesky factor of (P|Q) (used without symmetry). The
! half-transformed tensor is made if the Fock build had no exchange.
! ierr 1: no state
!######################################################################
  subroutine rb_set(nao, naux, Lc, ierr)

    integer(is), intent(in)       :: nao, naux
    real(dp), intent(in), target  :: Lc(naux,naux)
    integer(is), intent(out)      :: ierr

    real(dp), allocatable :: w1(:), w2(:), w3(:), Zt(:,:,:)
    real(dp)    :: tj, tk, fl
    integer(is) :: g, h, GG, i, k, l, m, q, nmax, ip, og, oh, nq
    integer(ib) :: o, n

    call rb_free()
    ierr = 1
    if (.not. allocated(Xy) .or. ky_a < 1) return
    ierr = 0
    rb_nao = nao
    rb_naux = naux
    rb_ka = ky_a
    rb_kb = ky_b
    allocate(rb_fidx(nao,8), rb_fcoef(nao,8), rb_qidx(naux,8), rb_qcoef(naux,8), rb_col(rb_ka,8), &
         rb_og(rb_ka), rb_oi(rb_ka))
    rb_fn = 0; rb_qn = 0; rb_no = 0; rb_nc = 0
    rb_fidx = 0; rb_qidx = 0; rb_col = 0
    rb_fcoef = 0.0_dp; rb_qcoef = 0.0_dp

    if (dfs_ready) then
       if (.not. ys_valid) then
          allocate(w1(so_ntot), w2(so_ntot), w3(so_ntot))
          call dfs_jk_blocks(.true., w1, w2, w3, tj, tk, fl)
          deallocate(w1, w2, w3)
       endif
       nir = sym_nop
       prd = sym_prod
       rb_fn(1:nir) = so_n(1:nir)
       rb_qn(1:nir) = sq_n(1:nir)
       rb_fidx = so_idx
       rb_fcoef = so_coef
       rb_qidx = sq_idx
       rb_qcoef = sq_coef
       do g = 1, nir
          rb_nc(g) = xs(g)%nc
          rb_no(g) = xs(g)%nc + xs(g)%no
          allocate(rb_x(g)%a(max(rb_fn(g),1),max(rb_no(g),1)))
          do i = 1, rb_no(g)
             rb_col(i,g) = xs(g)%col(i)
             rb_x(g)%a(1:rb_fn(g),i) = xs(g)%X(1:rb_fn(g),i)
          enddo
          rb_l(g)%p => tb(g)%L
       enddo
       do h = 1, nir
          do g = 1, nir
             o = yoff(g,h)
             n = int(rb_fn(g),ib)*int(rb_qn(prd(g,h)),ib)*int(rb_no(h),ib)
             if (n == 0) cycle
             rb_y(g,h)%p(1:rb_fn(g),1:rb_qn(prd(g,h)),1:rb_no(h)) => Yb(o+1:o+n)
          enddo
       enddo
    else
       call df_half()
       nir = 1
       prd = 1
       rb_fn(1) = nao
       rb_qn(1) = naux
       rb_no(1) = rb_ka
       rb_nc(1) = rb_kb
       do m = 1, nao
          rb_fidx(m,1) = m
       enddo
       do q = 1, naux
          rb_qidx(q,1) = q
       enddo
       rb_fcoef(:,1) = 1.0_dp
       rb_qcoef(:,1) = 1.0_dp
       do i = 1, rb_ka
          rb_col(i,1) = i
       enddo
       allocate(rb_x(1)%a(nao,rb_ka))
       rb_x(1)%a = Xy(:,1:rb_ka)
       rb_l(1)%p => Lc
       n = int(nao,ib)*int(naux,ib)*int(rb_ka,ib)
       rb_y(1,1)%p(1:nao,1:naux,1:rb_ka) => Yslab(1:n)
    endif
    do g = 1, nir
       do i = 1, rb_no(g)
          rb_og(rb_col(i,g)) = g
          rb_oi(rb_col(i,g)) = i
       enddo
    enddo

    ! pairs of occupied orbitals by the product of their irreps
    nmax = rb_ka*(rb_ka+1)/2
    allocate(rb_pk(nmax,8), rb_pl(nmax,8), rb_pkl(nmax,8), rb_pidx(rb_ka,rb_ka))
    rb_pn = 0
    do k = 1, rb_ka
       do l = 1, k
          GG = prd(rb_og(k),rb_og(l))
          rb_pn(GG) = rb_pn(GG) + 1
          ip = rb_pn(GG)
          rb_pk(ip,GG) = k
          rb_pl(ip,GG) = l
          rb_pkl(ip,GG) = k*(k-1)/2 + l
          rb_pidx(k,l) = ip
          rb_pidx(l,k) = ip
       enddo
    enddo

    ! (k l|Q) = sum_m X_mk Y(m,Q,l)
    do h = 1, nir
       oh = rb_no(h)
       do g = 1, nir
          og = rb_no(g)
          nq = rb_qn(prd(g,h))
          allocate(rb_zf(g,h)%a(max(nq,1),max(og,1),max(oh,1)))
          rb_zf(g,h)%a = 0.0_dp
          if (og == 0 .or. oh == 0 .or. nq == 0) cycle
          allocate(Zt(og,nq,oh))
          call dgemm('T', 'N', og, nq*oh, rb_fn(g), 1.0_dp, rb_x(g)%a, size(rb_x(g)%a,1), rb_y(g,h)%p, rb_fn(g), &
               0.0_dp, Zt, og)
          !$omp parallel do private(l, k, q) schedule(static)
          do l = 1, oh
             do k = 1, og
                do q = 1, nq
                   rb_zf(g,h)%a(q,k,l) = Zt(k,q,l)
                enddo
             enddo
          enddo
          !$omp end parallel do
          deallocate(Zt)
       enddo
    enddo
    do GG = 1, nir
       allocate(rb_zp(GG)%a(max(rb_qn(GG),1),max(rb_pn(GG),1)))
       if (rb_qn(GG) == 0) cycle
       !$omp parallel do private(ip, k, l) schedule(static)
       do ip = 1, rb_pn(GG)
          k = rb_pk(ip,GG)
          l = rb_pl(ip,GG)
          rb_zp(GG)%a(:,ip) = rb_zf(rb_og(k),rb_og(l))%a(:,rb_oi(k),rb_oi(l))
       enddo
       !$omp end parallel do
    enddo
    allocate(rb_j(max(rb_qn(1),1)))
    if (dfs_ready) then
       rb_j(1:rb_qn(1)) = jqs(1:rb_qn(1))
    else
       rb_j(1:naux) = jq_last(1:naux)
    endif
    rb_ready = .true.

  end subroutine rb_set

!######################################################################
! rb_rows: rows of A(nao,nc) in the functions of irrep g: B(rb_fn(g),nc)
! = U_g^T A. rb_rows_back: A += U_g B
!######################################################################
  subroutine rb_rows(g, nc, A, B)
    integer(is), intent(in) :: g, nc
    real(dp), intent(in)    :: A(rb_nao,nc)
    real(dp), intent(out)   :: B(max(rb_fn(g),1),nc)
    integer(is) :: k, m, i
    B = 0.0_dp
    do k = 1, nc
       do m = 1, rb_nao
          i = rb_fidx(m,g)
          if (i > 0) B(i,k) = B(i,k) + rb_fcoef(m,g)*A(m,k)
       enddo
    enddo
  end subroutine rb_rows

  subroutine rb_rows_back(g, nc, f, B, A)
    integer(is), intent(in) :: g, nc
    real(dp), intent(in)    :: f, B(max(rb_fn(g),1),nc)
    real(dp), intent(inout) :: A(rb_nao,nc)
    integer(is) :: k, m, i
    do k = 1, nc
       do m = 1, rb_nao
          i = rb_fidx(m,g)
          if (i > 0) A(m,k) = A(m,k) + f*rb_fcoef(m,g)*B(i,k)
       enddo
    enddo
  end subroutine rb_rows_back

!######################################################################
! rb_sequence: the occupied orbitals irrep after irrep: pm(position) =
! column of X, io(g) positions before the irrep g; cl: closed orbital
!######################################################################
  subroutine rb_sequence(io, pm, cl)
    integer(is), intent(out) :: io(9), pm(rb_ka)
    logical, intent(out)     :: cl(rb_ka)
    integer(is) :: g, i
    io = 0
    do g = 1, nir
       do i = 1, rb_no(g)
          pm(io(g)+i) = rb_col(i,g)
          cl(io(g)+i) = rb_col(i,g) <= rb_kb
       enddo
       io(g+1) = io(g) + rb_no(g)
    enddo
  end subroutine rb_sequence

!######################################################################
! rb_columns: numbering of the columns (vector v of irrep G, orbital i of
! irrep g) of first-order orbitals of nv(G) vectors, grouped by the irrep
! gm = G x g of their functions, then by the class of the orbital (1
! closed, 2 open), then by G: the column is so(G,g,class) + nv(G)*(i-1) +
! v with i counted in the class; sn(gm,class): columns of a class, sm(gm)
! columns before the group gm, sm(9): all
!######################################################################
  pure subroutine rb_columns(nv, so, sn, sm)
    integer(is), intent(in)  :: nv(8)
    integer(is), intent(out) :: so(8,8,2), sn(8,2), sm(9)
    integer(is) :: gm, G, gk, c, n, m
    so = 0
    sn = 0
    sm = 0
    m = 0
    do gm = 1, nir
       sm(gm) = m
       do c = 1, 2
          do G = 1, nir
             gk = prd(G,gm)
             so(G,gk,c) = m
             n = rb_nc(gk)
             if (c == 2) n = rb_no(gk) - rb_nc(gk)
             m = m + nv(G)*n
             sn(gm,c) = sn(gm,c) + nv(G)*n
          enddo
       enddo
    enddo
    sm(nir+1:9) = m
  end subroutine rb_columns

!######################################################################
! rb_multipliers: eps = X^T (F_a X + F_b X n_b), symmetrised
!######################################################################
  subroutine rb_multipliers(nao, ka, Fa, Fb, eps)
    integer(is), intent(in) :: nao, ka
    real(dp), intent(in)    :: Fa(nao,nao), Fb(nao,nao)
    real(dp), intent(out)   :: eps(ka,ka)
    real(dp), allocatable :: T(:,:)
    integer(is) :: k, l
    real(dp)    :: s
    allocate(T(nao,ka))
    call dgemm('N', 'N', nao, ka, nao, 1.0_dp, Fa, nao, Xy, nao, 0.0_dp, T, nao)
    if (rb_kb > 0) call dgemm('N', 'N', nao, rb_kb, nao, 1.0_dp, Fb, nao, Xy, nao, 1.0_dp, T, nao)
    call dgemm('T', 'N', ka, ka, nao, 1.0_dp, Xy, nao, T, nao, 0.0_dp, eps, ka)
    do k = 1, ka
       do l = 1, k-1
          s = 0.5_dp*(eps(k,l) + eps(l,k))
          eps(k,l) = s
          eps(l,k) = s
       enddo
    enddo
    deallocate(T)
  end subroutine rb_multipliers

end module scf_resp_blocks
