!**********************************************************************
! scf_response: first-order change of the SCF equations under changes z
! of the occupied orbitals (z_k: first-order orbital k), for batches of
! vectors. It does not depend on what the vectors are for. For the class
! of the orbital k (n_k, w_kl as in scf_resp_blocks)
!   b_k/2 = (n F)_k z_k - S sum_l z_l eps_lk + n_k J[D^z] X_k
!           - c_x sum_l w_kl [ sum_n (m n|k l) z_nl + sum_n (m l|n k) z_nl ]
!           + XC kernel (scf_resp_xc)
! with (n F)_k = F_a + F_b for closed and F_a for open orbitals.
!
! Vectors of one irrep G are stored as z(g)%a(function in G x g, vector,
! orbital of g), the vectors in the middle: for one orbital the vectors
! are the columns of a matrix.
!   (m n|k l)   tensor E_kl(m,n) = sum_Q B^Q_mn B^Q_kl over the pairs of
!               occupied orbitals, made once by one matrix product and
!               kept (rs_e); in batches of pairs in every call if it
!               does not fit. One pair at a time is multiplied with all
!               vectors: with 50 vectors every element of E takes part
!               in some 400 operations.
!   (m l|n k)   A(Q,k,v,l) = sum_n Y(n,Q,k) z(n,v,l), then
!               sum_Ql Y(m,Q,l) A(Q,k,v,l): two products with the
!               half-transformed tensor
!   J[D^z]      j^Q = 2 sum_k n_k sum_n Y(n,Q,k) z(n,k), then Y j
! Threads: OpenMP over pairs with private results, threaded BLAS for the
! two large products; called from a parallel region (one irrep per
! thread) everything is sequential.
!**********************************************************************
module scf_response

  use scf_constants
  use scf_io
  use scf_df, only: bptr, npair_d
  use scf_df_sym, only: dfs_ready, tb
  use scf_resp_blocks
  use iso_c_binding
  !$ use omp_lib

  implicit none

  logical     :: rs_incore = .true.
  real(dp)    :: rs_cx = 0.0_dp, rs_ebytes = 0.0_dp
  integer(is) :: rs_np(8) = 0                   ! function pairs of the tensor by their product
  type(r2_t)  :: rs_e(8), rs_fc(8), rs_fo(8), rs_s(8), rs_eps(8)
  ! columns of a triangle that are unpacked at a time, bytes of the work
  ! arrays of a batch
  integer(is), parameter :: ncol_e = 48
  real(dp), parameter    :: rs_batch = 1.2e8_dp
  ! seconds: E tensor, products with E, with Y, Coulomb, Fock matrices
  real(dp)    :: rs_time(5) = 0.0_dp

  external :: dgemm
  private  :: dgemm

contains

  subroutine resp_free()
    integer(is) :: g
    do g = 1, 8
       if (allocated(rs_e(g)%a)) deallocate(rs_e(g)%a)
       if (allocated(rs_fc(g)%a)) deallocate(rs_fc(g)%a)
       if (allocated(rs_fo(g)%a)) deallocate(rs_fo(g)%a)
       if (allocated(rs_s(g)%a)) deallocate(rs_s(g)%a)
       if (allocated(rs_eps(g)%a)) deallocate(rs_eps(g)%a)
    enddo
  end subroutine resp_free

!######################################################################
! resp_set: Fock matrices, overlap, multipliers eps (ka,ka) of the state
! in scf_resp_blocks and, with exchange, the tensor E if it takes at
! most ebytes
!######################################################################
  subroutine resp_set(cx, Fa, Fb, S, eps, ebytes)

    real(dp), intent(in) :: cx, Fa(rb_nao,rb_nao), Fb(rb_nao,rb_nao), S(rb_nao,rb_nao), eps(rb_ka,rb_ka), ebytes
    real(dp), allocatable :: F(:,:)
    integer(is) :: g, i, j
    real(dp)    :: t0, need

    call resp_free()
    rs_cx = cx
    rs_ebytes = ebytes
    rs_time = 0.0_dp
    allocate(F(rb_nao,rb_nao))
    F = Fa + Fb
    do g = 1, nir
       call matrix_block(g, F, rs_fc(g))
       call matrix_block(g, Fa, rs_fo(g))
       call matrix_block(g, S, rs_s(g))
       allocate(rs_eps(g)%a(max(rb_no(g),1),max(rb_no(g),1)))
       do j = 1, rb_no(g)
          do i = 1, rb_no(g)
             rs_eps(g)%a(i,j) = eps(rb_col(i,g),rb_col(j,g))
          enddo
       enddo
    enddo
    deallocate(F)
    if (cx == 0.0_dp) return

    need = 0.0_dp
    do g = 1, nir
       rs_np(g) = npair_d
       if (dfs_ready) rs_np(g) = tb(g)%np
       need = need + 8.0_dp*real(rs_np(g),dp)*real(rb_pn(g),dp)
    enddo
    rs_incore = need <= ebytes
    if (.not. rs_incore) return
    t0 = wall_time()
    do g = 1, nir
       allocate(rs_e(g)%a(max(rs_np(g),1),max(rb_pn(g),1)))
       call e_tensor(g, 0_is, rb_pn(g), rs_e(g)%a)
    enddo
    rs_time(1) = wall_time() - t0

  end subroutine resp_set

  subroutine matrix_block(g, A, B)
    integer(is), intent(in)   :: g
    real(dp), intent(in)      :: A(rb_nao,rb_nao)
    type(r2_t), intent(inout) :: B
    real(dp), allocatable :: T(:,:)
    integer(is) :: n, m, i, k
    n = max(rb_fn(g),1)
    allocate(B%a(n,n), T(n,rb_nao))
    call rb_rows(g, rb_nao, A, T)
    B%a = 0.0_dp
    do m = 1, rb_nao
       i = rb_fidx(m,g)
       if (i == 0) cycle
       do k = 1, n
          B%a(k,i) = B%a(k,i) + rb_fcoef(m,g)*T(k,m)
       enddo
    enddo
    deallocate(T)
  end subroutine matrix_block

!######################################################################
! e_tensor: E(mn,kl) for the pairs ip0+1..ip0+n of product G: function
! pairs as in the tensor (packed triangle, or the blocks of tb(G))
!######################################################################
  subroutine e_tensor(G, ip0, n, E)
    integer(is), intent(in) :: G, ip0, n
    real(dp), intent(out)   :: E(max(rs_np(G),1),*)
    real(dp), pointer       :: B(:,:)
    if (n == 0 .or. rs_np(G) == 0) return
    if (rb_qn(G) == 0) then
       E(:,1:n) = 0.0_dp
       return
    endif
    if (dfs_ready) then
       call dgemm('N', 'N', rs_np(G), n, rb_qn(G), 1.0_dp, tb(G)%B, rs_np(G), rb_zp(G)%a(1,ip0+1), rb_qn(G), &
            0.0_dp, E, rs_np(G))
    else
       call c_f_pointer(bptr, B, [npair_d, rb_naux])
       call dgemm('N', 'N', npair_d, n, rb_naux, 1.0_dp, B, npair_d, rb_zp(1)%a(1,ip0+1), rb_naux, 0.0_dp, &
            E, npair_d)
    endif
  end subroutine e_tensor

!######################################################################
! resp_product: b (cleared here) for nv vectors z of irrep G, without
! the XC kernel; the factor 2 of the header is included
!######################################################################
  subroutine resp_product(G, nv, z, b, tm)

    integer(is), intent(in)   :: G, nv
    type(r3_t), intent(in)    :: z(8)
    type(r3_t), intent(inout) :: b(8)
    real(dp), intent(inout)   :: tm(5)

    integer(is) :: gk, gm, i, nf, no1, nc1, GG, ip0, n, nb
    real(dp), allocatable :: E(:,:), T(:,:,:)
    real(dp)    :: t0

    ! Fock matrices and overlap
    t0 = wall_time()
    do gk = 1, nir
       gm = prd(G,gk)
       b(gk)%a = 0.0_dp
       nf = rb_fn(gm); no1 = rb_no(gk); nc1 = rb_nc(gk)
       if (nf == 0 .or. no1 == 0) cycle
       if (nc1 > 0) call dgemm('N', 'N', nf, nv*nc1, nf, 1.0_dp, rs_fc(gm)%a, nf, z(gk)%a, nf, 0.0_dp, b(gk)%a, nf)
       if (no1 > nc1) call dgemm('N', 'N', nf, nv*(no1-nc1), nf, 1.0_dp, rs_fo(gm)%a, nf, z(gk)%a(1,1,nc1+1), nf, &
            0.0_dp, b(gk)%a(1,1,nc1+1), nf)
       allocate(T(nf,nv,no1))
       call dgemm('N', 'N', nf*nv, no1, no1, -1.0_dp, z(gk)%a, nf*nv, rs_eps(gk)%a, no1, 0.0_dp, T, nf*nv)
       call dgemm('N', 'N', nf, nv*no1, nf, 1.0_dp, rs_s(gm)%a, nf, T, nf, 1.0_dp, b(gk)%a, nf)
       deallocate(T)
    enddo
    tm(5) = tm(5) + wall_time() - t0

    t0 = wall_time()
    call coulomb(G, nv, z, b)
    tm(4) = tm(4) + wall_time() - t0

    if (rs_cx /= 0.0_dp) then
       t0 = wall_time()
       do GG = 1, nir
          if (rs_np(GG) == 0 .or. rb_pn(GG) == 0) cycle
          if (rs_incore) then
             call exchange_e(G, GG, 0_is, rb_pn(GG), rs_e(GG)%a, nv, z, b)
          else
             nb = max(1, min(rb_pn(GG), int(min(2.0_dp*rs_batch, rs_ebytes)/(8.0_dp*real(rs_np(GG),dp)))))
             allocate(E(rs_np(GG),nb))
             do ip0 = 0, rb_pn(GG)-1, nb
                n = min(nb, rb_pn(GG)-ip0)
                call e_tensor(GG, ip0, n, E)
                call exchange_e(G, GG, ip0, n, E, nv, z, b)
             enddo
             deallocate(E)
          endif
       enddo
       tm(2) = tm(2) + wall_time() - t0
       t0 = wall_time()
       call exchange_y(G, nv, z, b)
       tm(3) = tm(3) + wall_time() - t0
    endif
    do gk = 1, nir
       b(gk)%a = 2.0_dp*b(gk)%a
    enddo

  end subroutine resp_product

!######################################################################
! coulomb: n_k sum_Q Y(m,Q,k) j^Q, j^Q = 2 sum_k n_k sum_n Y(n,Q,k) z(n,k)
!######################################################################
  subroutine coulomb(G, nv, z, b)

    integer(is), intent(in)   :: G, nv
    type(r3_t), intent(in)    :: z(8)
    type(r3_t), intent(inout) :: b(8)
    real(dp), allocatable :: jv(:,:), j1(:,:)
    integer(is) :: nq, gk, i, nf

    nq = rb_qn(G)
    if (nq == 0) return
    allocate(jv(nq,nv))
    jv = 0.0_dp
    !$omp parallel private(j1, gk, i, nf)
    if (outer()) call blas_sequential()
    allocate(j1(nq,nv))
    j1 = 0.0_dp
    do gk = 1, nir
       nf = rb_fn(prd(G,gk))
       if (nf == 0) cycle
       !$omp do schedule(dynamic,1)
       do i = 1, rb_no(gk)
          call dgemm('T', 'N', nq, nv, nf, 2.0_dp*rb_occ(rb_col(i,gk)), rb_y(prd(G,gk),gk)%p(1,1,i), nf, &
               z(gk)%a(1,1,i), nf, 1.0_dp, j1, nq)
       enddo
       !$omp end do nowait
    enddo
    !$omp critical (resp_coulomb)
    jv = jv + j1
    !$omp end critical (resp_coulomb)
    !$omp barrier
    do gk = 1, nir
       nf = rb_fn(prd(G,gk))
       if (nf == 0) cycle
       !$omp do schedule(dynamic,1)
       do i = 1, rb_no(gk)
          call dgemm('N', 'N', nf, nv, nq, rb_occ(rb_col(i,gk)), rb_y(prd(G,gk),gk)%p(1,1,i), nf, jv, nq, &
               1.0_dp, b(gk)%a(1,1,i), nf)
       enddo
       !$omp end do nowait
    enddo
    deallocate(j1)
    if (outer()) call blas_restore()
    !$omp end parallel
    deallocate(jv)

  end subroutine coulomb

  ! true in a region with several threads, which switch BLAS; a region
  ! inside an outer one (one irrep per thread) has one thread, and BLAS is
  ! sequential already and has to stay so
  logical function outer()
    outer = .false.
    !$ outer = omp_get_num_threads() > 1
  end function outer

!######################################################################
! exchange_e: -c_x sum_l w_kl E_kl z_l for the pairs ip0+1..ip0+n of
! product GG, both orders of the pair
!######################################################################
  subroutine exchange_e(G, GG, ip0, n, E, nv, z, b)

    integer(is), intent(in)   :: G, GG, ip0, n, nv
    real(dp), intent(in)      :: E(rs_np(GG),n)
    type(r3_t), intent(in)    :: z(8)
    type(r3_t), intent(inout) :: b(8)

    type(r3_t) :: bt(8)
    real(dp), allocatable :: P(:,:)
    integer(is) :: ip, gk

    !$omp parallel private(ip, gk, bt, P)
    if (outer()) call blas_sequential()
    do gk = 1, nir
       allocate(bt(gk)%a(max(rb_fn(prd(G,gk)),1),nv,max(rb_no(gk),1)))
       bt(gk)%a = 0.0_dp
    enddo
    if (.not. dfs_ready) allocate(P(rb_nao,ncol_e))
    !$omp do schedule(dynamic,1)
    do ip = 1, n
       if (dfs_ready) then
          call pair_blocks(G, GG, ip0+ip, E(1,ip), nv, z, bt)
       else
          call pair_packed(ip0+ip, E(1,ip), nv, z(1)%a, bt(1)%a, P)
       endif
    enddo
    !$omp end do
    !$omp critical (resp_exchange)
    do gk = 1, nir
       b(gk)%a = b(gk)%a + bt(gk)%a
    enddo
    !$omp end critical (resp_exchange)
    do gk = 1, nir
       deallocate(bt(gk)%a)
    enddo
    if (allocated(P)) deallocate(P)
    if (outer()) call blas_restore()
    !$omp end parallel

  end subroutine exchange_e

  ! one pair, E_kl a packed upper triangle: with U the triangle (half of
  ! its diagonal), E = U + U^T; some columns of U at a time
  subroutine pair_packed(ip, E, nv, z, b, P)
    integer(is), intent(in) :: ip, nv
    real(dp), intent(in)    :: E(*), z(rb_nao,nv,*)
    real(dp), intent(inout) :: b(rb_nao,nv,*), P(rb_nao,ncol_e)
    integer(is) :: k, l, c0, nc1, c, off, m
    real(dp)    :: f
    k = rb_pk(ip,1)
    l = rb_pl(ip,1)
    f = -rs_cx*rb_w(k,l)
    do c0 = 1, rb_nao, ncol_e
       nc1 = min(ncol_e, rb_nao-c0+1)
       m = c0 + nc1 - 1
       do c = 1, nc1
          off = (c0+c-1)*(c0+c-2)/2
          P(1:c0+c-2,c) = E(off+1:off+c0+c-2)
          P(c0+c-1,c) = 0.5_dp*E(off+c0+c-1)
          P(c0+c:m,c) = 0.0_dp
       enddo
       call dgemm('N', 'N', m, nv, nc1, f, P, rb_nao, z(c0,1,l), rb_nao, 1.0_dp, b(1,1,k), rb_nao)
       call dgemm('T', 'N', nc1, nv, m, f, P, rb_nao, z(1,1,l), rb_nao, 1.0_dp, b(c0,1,k), rb_nao)
       if (k == l) cycle
       call dgemm('N', 'N', m, nv, nc1, f, P, rb_nao, z(c0,1,k), rb_nao, 1.0_dp, b(1,1,l), rb_nao)
       call dgemm('T', 'N', nc1, nv, m, f, P, rb_nao, z(1,1,k), rb_nao, 1.0_dp, b(c0,1,l), rb_nao)
    enddo
  end subroutine pair_packed

  ! one pair, E_kl in the blocks (a, c) of irreps, a >= c
  subroutine pair_blocks(G, GG, ip, E, nv, z, b)
    integer(is), intent(in)   :: G, GG, ip, nv
    real(dp), intent(in)      :: E(*)
    type(r3_t), intent(in)    :: z(8)
    type(r3_t), intent(inout) :: b(8)
    integer(is) :: k, l, gk, gl, i, j, a, c, na, nc1
    real(dp)    :: f
    k = rb_pk(ip,GG)
    l = rb_pl(ip,GG)
    gk = rb_og(k); gl = rb_og(l)
    a = prd(G,gk); c = prd(G,gl)
    ! b_k in a, z_l in c; exchange the names if (a, c) is stored as (c, a)
    if (a < c) then
       i = k; k = l; l = i
       gk = rb_og(k); gl = rb_og(l)
       a = prd(G,gk); c = prd(G,gl)
    endif
    na = rb_fn(a); nc1 = rb_fn(c)
    if (na == 0 .or. nc1 == 0) return
    i = rb_oi(k); j = rb_oi(l)
    f = -rs_cx*rb_w(k,l)
    call dgemm('N', 'N', na, nv, nc1, f, E(tb(GG)%off(a,c)+1), na, z(gl)%a(1,1,j), nc1, 1.0_dp, b(gk)%a(1,1,i), na)
    if (k == l) return
    call dgemm('T', 'N', nc1, nv, na, f, E(tb(GG)%off(a,c)+1), na, z(gk)%a(1,1,i), na, 1.0_dp, b(gl)%a(1,1,j), nc1)
  end subroutine pair_blocks

!######################################################################
! exchange_y: -c_x sum_l w_kl sum_Q Y(m,Q,l) sum_n Y(n,Q,k) z(n,l)
!######################################################################
  subroutine exchange_y(G, nv, z, b)

    integer(is), intent(in)   :: G, nv
    type(r3_t), intent(in)    :: z(8)
    type(r3_t), intent(inout) :: b(8)

    real(dp), allocatable :: A1(:,:,:,:), A2(:,:,:,:), zb(:,:,:)
    integer(is) :: gk, gl, gm, gn, P, nq, nk, nl, nf, nn, nb, v0, n, i, j, v
    real(dp)    :: f

    do gk = 1, nir
       gm = prd(G,gk)
       nk = rb_no(gk); nf = rb_fn(gm)
       if (nk == 0 .or. nf == 0) cycle
       do gl = 1, nir
          gn = prd(G,gl)
          P = prd(gm,gl)
          nl = rb_no(gl); nn = rb_fn(gn); nq = rb_qn(P)
          if (nl == 0 .or. nn == 0 .or. nq == 0) cycle
          nb = max(1, min(nv, int(rs_batch/(8.0_dp*real(nq,dp)*real(nk,dp)*real(nl,dp)))))
          allocate(A1(nq,nk,nb,nl), A2(nq,nl,nb,nk), zb(nn,nb,nl))
          do v0 = 0, nv-1, nb
             n = min(nb, nv-v0)
             if (n == nb) then
                do j = 1, nl
                   zb(:,:,j) = z(gl)%a(:,v0+1:v0+n,j)
                enddo
                call dgemm('T', 'N', nq*nk, n*nl, nn, 1.0_dp, rb_y(gn,gk)%p, nn, zb, nn, 0.0_dp, A1, nq*nk)
             else
                do j = 1, nl
                   call dgemm('T', 'N', nq*nk, n, nn, 1.0_dp, rb_y(gn,gk)%p, nn, z(gl)%a(1,v0+1,j), nn, 0.0_dp, &
                        A1(1,1,1,j), nq*nk)
                enddo
             endif
             !$omp parallel do collapse(2) private(i, v, j, f) schedule(static)
             do i = 1, nk
                do v = 1, n
                   do j = 1, nl
                      f = -rs_cx
                      if (i <= rb_nc(gk) .and. j <= rb_nc(gl)) f = -2.0_dp*rs_cx
                      A2(:,j,v,i) = f*A1(:,i,v,j)
                   enddo
                enddo
             enddo
             !$omp end parallel do
             if (n == nv) then
                call dgemm('N', 'N', nf, n*nk, nq*nl, 1.0_dp, rb_y(gm,gl)%p, nf, A2, nq*nl, 1.0_dp, b(gk)%a, nf)
             else
                do i = 1, nk
                   call dgemm('N', 'N', nf, n, nq*nl, 1.0_dp, rb_y(gm,gl)%p, nf, A2(1,1,1,i), nq*nl, 1.0_dp, &
                        b(gk)%a(1,v0+1,i), nf)
                enddo
             endif
          enddo
          deallocate(A1, A2, zb)
       enddo
    enddo

  end subroutine exchange_y

end module scf_response
