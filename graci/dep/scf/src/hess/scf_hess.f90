!**********************************************************************
! scf_hess: first-order quantities of the nuclear Hessian and the terms
! of T^xy that are products of them. The occupied orbitals follow the
! overlap, X^x = X U^x with U^x = -1/2 X^T S^x X, and rotate by z:
!   E^xy = T^xy + b^x.z^y + z^x.b^y + z^x.A z^y .
!
! Everything is stored in blocks of irreps (scf_resp_blocks): the
! displacements are combined to symmetry-adapted ones, hx_n(G) of irrep
! G. For a displacement of irrep G
!   hx_b(G,g)%a(m,k,x)   first-order Fock matrix on the orbitals k of g, m
!                      in the functions of G x g
!   hx_u(G,g)%a(l,k,x)   U^x, l in the orbitals of G x g
!   hx_z(G,g)%a(m,k,x)   solution of the linear equations (scf_cphf), as
!                      first-order orbitals
!   s(P)%a(Q,kl,x)     first-order (kl|Q), Q in P, pairs of product G x P
! Without symmetry there is one block and first_3c writes into it.
!
! With t^x of scf_hess_first and the tensor in the representation
! B^Q = L^-1 (..|P), sums with V^-1 become plain sums over Q:
!   s^x_kl = L^-1 t^x_kl + sum_m (U^x_mk B_ml + U^x_ml B_mk)
!   j^x    = sum_k n_k s^x_kk
!   T^xy   = sum_Q j^x j^y - c_x sum_Q sum_kl w_kl s^x_kl s^y_kl    (dfx)
!          + 2 sum U^x . X^T g^y + transpose                        (orb1)
!          + 2 sum U^x . X^T b_U^y                                  (orb2)
!   b^x/2  = g^x + b_U^x + n_k Y_k j^x - c_x sum_lQ w_kl Y_l s^x_kl
!   b_U^x  = n_k (h + J) X U^x_k - S X U^x eps_k
!            - c_x sum_lQ Y_l sum_n U^x_ln w_kn B_nk
! (Y_l = (m l|Q), n_k and w_kl as in scf_resp_blocks). The exchange
! terms of b^x are one matrix product (m; Q l) x (Q l; k x) for a batch
! of displacements. With a functional scf_hess_xc adds to g^x (terms
! without first-order orbitals; they are in orb1 as well) and to b^x.
!
! Threads: one irrep of the displacements per task with sequential
! BLAS; without symmetry threaded BLAS and OpenMP loops inside.
!**********************************************************************
module scf_hess

  use scf_constants
  use scf_io
  use scf_cint
  use scf_sym
  use scf_fock, only: Hc, Sm
  use scf_df, only: Xy
  use scf_resp_blocks
  use scf_hess_first
  use scf_hess_xc
  !$ use omp_lib

  implicit none

  integer(is) :: hx_n(8) = 0, hx_natm = 0
  integer(is), allocatable :: hx_idx(:,:)        ! (3 natm, irrep): symmetry-adapted displacement, 0: none
  real(dp), allocatable    :: hx_coef(:,:)
  type(r3_t)               :: hx_b(8,8), hx_u(8,8), hx_z(8,8)
  ! bytes of the work array of a batch of displacements
  real(dp), parameter      :: batch_bytes = 1.2e8_dp

  external :: dgemm, dsyrk, dtrsm
  private  :: dgemm, dsyrk, dtrsm

contains

  subroutine hess_free()
    integer(is) :: g, h
    do g = 1, 8
       do h = 1, 8
          if (allocated(hx_b(g,h)%a)) deallocate(hx_b(g,h)%a)
          if (allocated(hx_u(g,h)%a)) deallocate(hx_u(g,h)%a)
          if (allocated(hx_z(g,h)%a)) deallocate(hx_z(g,h)%a)
       enddo
    enddo
    if (allocated(hx_idx)) deallocate(hx_idx, hx_coef)
    hx_n = 0
  end subroutine hess_free

!######################################################################
! hess_tables: symmetry-adapted displacements. The displacement a of an
! atom goes with the sign of the direction a to the image of the atom
!######################################################################
  subroutine hess_tables(natm)

    integer(is), intent(in) :: natm
    integer(is), allocatable :: im(:,:), sg(:,:), ln(:)
    integer(is) :: A, d, k, ie

    allocate(hx_idx(3*natm,8), hx_coef(3*natm,8))
    hx_natm = natm
    hx_idx = 0
    hx_coef = 0.0_dp
    if (nir == 1) then
       hx_n = 0
       hx_n(1) = 3*natm
       do k = 1, 3*natm
          hx_idx(k,1) = k
       enddo
       hx_coef(:,1) = 1.0_dp
       return
    endif
    allocate(im(3*natm,sym_nop), sg(3*natm,sym_nop), ln(3*natm))
    do k = 1, sym_nop
       do A = 1, natm
          do d = 1, 3
             im(3*(A-1)+d,k) = 3*(sym_aimg(A,k)-1) + d
             sg(3*(A-1)+d,k) = sym_ops(d,k)
          enddo
       enddo
    enddo
    call sym_so_tables(sym_code, 3*natm, im, sg, hx_n, hx_idx, hx_coef, ln, ie)
    if (ie /= 0) call sym_abort('sym_so_tables (displacements)', ie)
    deallocate(im, sg, ln)

  end subroutine hess_tables

!######################################################################
! hess_first: b^x (hx_b, U^x in hx_u) and the parts dfx, orb1, orb2 of T^xy
! from the state in scf_resp_blocks (rb_set) and the densities of
! grad_df_prepare. nsym, simg: atom images of the petite list (only with
! the tensor in the SO basis). th: 1 3-centre pass, 2 libcint in it, 3
! contractions, 4 integral values, 5 largest tile, 6 one-electron, 7
! 2-centre, 8 blocks and L^-1, 9 the rest, 10 XC pass
! With xcf the XC pass is made (functional and grid of the session): own,
! resp, w1, q, exc, tx as in hess_xc, txc: its parts w1, f, v and v2 of
! T^xy (the last one a skeleton if the grid is one)
!######################################################################
  subroutine hess_first(natm, cx, zc, Fa, Fb, gam, D, cv, nsym, simg, tbytes, xcf, own, resp, w1, &
       tdf, to1, to2, txc, q, exc, tx, th)

    integer(is), intent(in) :: natm, nsym, simg(natm,nsym)
    real(dp), intent(in)    :: cx, zc(natm), Fa(rb_nao,rb_nao), Fb(rb_nao,rb_nao), gam(rb_ka,rb_ka,*)
    real(dp), intent(in)    :: D(rb_nao,rb_nao), cv(rb_naux), tbytes, w1(3*natm,*)
    logical, intent(in)     :: xcf, resp
    integer(is), intent(in) :: own(*)
    real(dp), intent(out)   :: tdf(3*natm,3*natm), to1(3*natm,3*natm), to2(3*natm,3*natm), th(10)
    real(dp), intent(out)   :: txc(3*natm,3*natm,4), q(*), exc, tx(5)

    real(dp), allocatable    :: occ(:), eps(:,:), gx(:,:,:), t(:,:,:), U(:,:,:), dq(:,:), wq(:), Hx(:,:), Sx(:,:)
    integer(is), allocatable :: ql(:), lead(:)
    type(r2_t)  :: hj(8), sxo(8), hoo(8), ep(8)
    type(r2_t)  :: o7(8), o8(8), o9(8)
    type(r3_t)  :: bxc(8,8)
    integer(is) :: nao, naux, ka, npt, nql, k, l, p, s, G1, gg, ie, x, y, iq
    real(dp)    :: st(8), t0, t1
    logical     :: exch

    nao = rb_nao; naux = rb_naux; ka = rb_ka
    exch = cx /= 0.0_dp
    th = 0.0_dp
    call hess_free()
    call hess_tables(natm)

    ! occupations, Lagrange multipliers eps_lk = X_l^T (n F)_k X_k
    t0 = wall_time()
    allocate(occ(ka), eps(ka,ka), Hx(nao,ka), Sx(nao,ka))
    do k = 1, ka
       occ(k) = rb_occ(k)
    enddo
    call rb_multipliers(nao, ka, Fa, Fb, eps)

    ! aux functions of the pass: all, or those on lead atoms
    allocate(ql(naux), wq(natm), lead(natm))
    wq = 1.0_dp
    lead = 1
    if (nsym > 1) then
       call sym_lead_atoms(natm, nsym, simg, lead, ie)
       if (ie /= 0) call sym_abort('sym_lead_atoms', ie)
    endif
    ql = 0
    nql = 0
    do k = 1, cn_ax
       s = cn_ao + k
       if (lead(sha(s)) == 0) cycle
       do p = sho(s)+1, sho(s)+shn(s)
          nql = nql + 1
          ql(p) = nql
       enddo
       if (nsym > 1) wq(sha(s)) = real(sq_len(sho(s)+1),dp)
    enddo

    ! integrals with first derivatives
    npt = 1
    if (exch) npt = ka*(ka+1)/2
    allocate(gx(nao,ka,3*natm), t(nql,npt,3*natm), U(ka,ka,3*natm), dq(naux,npt))
    !$omp parallel do private(x) schedule(static)
    do x = 1, 3*natm
       gx(:,:,x) = 0.0_dp
       t(:,:,x) = 0.0_dp
    enddo
    !$omp end parallel do
    call first_3c(exch, nao, naux, ka, Xy, occ, gam, D, cv, natm, nsym, simg, nql, ql, npt, tbytes, t, gx, st)
    th(1) = st(6)
    th(2:4) = st(1:3)
    th(5) = st(5)
    t1 = wall_time()
    call first_1e(nao, ka, Xy, occ, eps, natm, zc, nsym, simg, gx, U)
    th(6) = wall_time() - t1
    t1 = wall_time()
    if (exch) then
       ! fitted density d^Q_kl from gamma^Q_kl = c_Q n_k delta - c_x w_kl d
       !$omp parallel do private(iq, k, l, p) schedule(static)
       do k = 1, ka
          do l = 1, k
             p = k*(k-1)/2 + l
             do iq = 1, naux
                dq(iq,p) = -gam(l,k,iq)/(cx*rb_w(k,l))
             enddo
             if (l == k) then
                do iq = 1, naux
                   dq(iq,p) = dq(iq,p) + cv(iq)*occ(k)/(cx*rb_w(k,k))
                enddo
             endif
          enddo
       enddo
       !$omp end parallel do
    else
       dq(:,1) = cv
    endif
    call first_2c(naux, npt, dq, natm, nql, ql, wq, t)
    call first_sum(naux, npt, natm, nql, ql, t)
    deallocate(dq)
    th(7) = wall_time() - t1

    ! (h + J) X, S X and occupied blocks
    call dgemm('N', 'N', nao, ka, nao, 1.0_dp, Hc, nao, Xy, nao, 0.0_dp, Hx, nao)
    call dgemm('N', 'N', nao, ka, nao, 1.0_dp, Sm, nao, Xy, nao, 0.0_dp, Sx, nao)
    do gg = 1, nir
       call orbital_blocks(gg)
    enddo

    ! U^x in blocks
    do G1 = 1, nir
       do gg = 1, nir
          allocate(hx_u(G1,gg)%a(max(rb_no(prd(G1,gg)),1),max(rb_no(gg),1),max(hx_n(G1),1)))
          call u_block(G1, gg, prd(G1,gg), hx_u(G1,gg)%a)
       enddo
    enddo

    ! functional
    exc = 0.0_dp
    tx = 0.0_dp
    txc = 0.0_dp
    if (xcf) then
       t1 = wall_time()
       call hess_xc(natm, Xy, own, resp, w1, hx_n, hx_idx, hx_coef, hx_u, gx, bxc, txc(1,1,1), txc(1,1,2), &
            txc(1,1,3), txc(1,1,4), q, exc, tx)
       do k = 1, 3
          call from_salc(txc(1,1,k))
       enddo
       th(10) = wall_time() - t1
    endif

    ! the irreps of the displacements
    t1 = wall_time()
    do G1 = 1, nir
       y = max(1, hx_n(G1))
       allocate(o7(G1)%a(y,y), o8(G1)%a(y,y), o9(G1)%a(y,y))
       o7(G1)%a = 0.0_dp; o8(G1)%a = 0.0_dp; o9(G1)%a = 0.0_dp
    enddo
    st = 0.0_dp
    !$omp parallel do private(G1) schedule(dynamic,1) reduction(+:st) if(nir > 1)
    do G1 = 1, nir
       if (hx_n(G1) == 0) cycle
       if (nir > 1) call blas_sequential()
       call one_irrep(G1, o7(G1)%a, o8(G1)%a, o9(G1)%a, st)
       if (nir > 1) call blas_restore()
    enddo
    !$omp end parallel do
    th(8) = st(1)
    if (nir > 1) th(8) = st(1)/real(min(nir, nthreads()),dp)
    th(9) = wall_time() - t1 - th(8)

    call hess_cartesian(natm, o7, tdf)
    call hess_cartesian(natm, o8, to1)
    call hess_cartesian(natm, o9, to2)
    if (allocated(gx)) deallocate(gx)
    if (allocated(t)) deallocate(t)
    deallocate(U, occ, eps, Hx, Sx, ql, wq, lead)

  contains

    integer(is) function nthreads()
      nthreads = 1
      !$ nthreads = omp_get_max_threads()
    end function nthreads

    ! blocks (h + J) X, S X, X^T (h + J) X and eps of one irrep
    subroutine orbital_blocks(ir)
      integer(is), intent(in) :: ir
      integer(is) :: i, j, no1, nf, nq
      real(dp), allocatable :: W(:,:)
      no1 = rb_no(ir); nf = rb_fn(ir); nq = rb_qn(1)
      allocate(hj(ir)%a(max(nf,1),max(no1,1)), sxo(ir)%a(max(nf,1),max(no1,1)), hoo(ir)%a(max(no1,1),max(no1,1)), &
           ep(ir)%a(max(no1,1),max(no1,1)))
      if (no1 == 0 .or. nf == 0) return
      allocate(W(nao,no1))
      do i = 1, no1
         W(:,i) = Hx(:,rb_col(i,ir))
      enddo
      call rb_rows(ir, no1, W, hj(ir)%a)
      do i = 1, no1
         W(:,i) = Sx(:,rb_col(i,ir))
      enddo
      call rb_rows(ir, no1, W, sxo(ir)%a)
      do i = 1, no1
         if (nq > 0) call dgemm('N', 'N', nf, 1, nq, 1.0_dp, rb_y(ir,ir)%p(1,1,i), nf, rb_j, nq, 1.0_dp, &
              hj(ir)%a(1,i), nf)
         do j = 1, no1
            ep(ir)%a(j,i) = eps(rb_col(j,ir),rb_col(i,ir))
         enddo
      enddo
      call dgemm('T', 'N', no1, no1, nf, 1.0_dp, rb_x(ir)%a, nf, hj(ir)%a, nf, 0.0_dp, hoo(ir)%a, no1)
      deallocate(W)
    end subroutine orbital_blocks

    ! everything for the displacements of irrep G
    subroutine one_irrep(G, h7, h8, h9, st1)
      integer(is), intent(in) :: G
      real(dp), intent(inout) :: h7(hx_n(G),*), h8(hx_n(G),*), h9(hx_n(G),*), st1(8)
      type(r3_t)  :: s(8)
      real(dp), allocatable :: jx(:,:), P1(:,:,:), W(:,:,:), Un(:,:,:)
      integer(is) :: nx, gk, gm, no1, nm, nf, i, x1, P2, np, nq
      real(dp)    :: t2

      nx = hx_n(G)
      t2 = wall_time()
      ! g^x and U^x in blocks; orb1 = 2 U^x . X^T g^y + transpose
      do gk = 1, nir
         gm = prd(G,gk)
         no1 = rb_no(gk); nm = rb_no(gm); nf = rb_fn(gm)
         if (nir == 1) then
            call move_alloc(gx, hx_b(G,gk)%a)
         else
            allocate(hx_b(G,gk)%a(max(nf,1),max(no1,1),nx))
            hx_b(G,gk)%a = 0.0_dp
            call to_blocks(G, gk, gm, hx_b(G,gk)%a)
         endif
         if (no1 == 0 .or. nm == 0) cycle
         allocate(P1(nm,no1,nx))
         call dgemm('T', 'N', nm, no1*nx, nf, 1.0_dp, rb_x(gm)%a, nf, hx_b(G,gk)%a, nf, 0.0_dp, P1, nm)
         call dgemm('T', 'N', nx, nx, nm*no1, 2.0_dp, hx_u(G,gk)%a, nm*no1, P1, nm*no1, 1.0_dp, h8, nx)
         deallocate(P1)
      enddo
      call add_transpose(nx, h8)

      ! first-order three-index integrals: s = L^-1 t
      nq = rb_qn(G)
      allocate(jx(max(nq,1),nx))
      jx = 0.0_dp
      if (exch) then
         do P2 = 1, nir
            np = rb_pn(prd(G,P2))
            if (nir == 1) then
               call move_alloc(t, s(P2)%a)
            else
               allocate(s(P2)%a(max(rb_qn(P2),1),max(np,1),nx))
               s(P2)%a = 0.0_dp
               if (rb_qn(P2) > 0 .and. np > 0) call t_block(G, P2, prd(G,P2), np, s(P2)%a)
            endif
            if (rb_qn(P2) > 0 .and. np > 0) call dtrsm('L', 'L', 'N', 'N', rb_qn(P2), np*nx, 1.0_dp, &
                 rb_l(P2)%p, size(rb_l(P2)%p,1), s(P2)%a, rb_qn(P2))
         enddo
         call orbital_part(G, nx, s)
         ! j^x, and T of the pairs with the weights w_kl (2 for k > l)
         do i = 1, ka
            if (nq == 0) exit
            do x1 = 1, nx
               jx(:,x1) = jx(:,x1) + occ(i)*s(G)%a(:,rb_pidx(i,i),x1)
            enddo
         enddo
         do P2 = 1, nir
            np = rb_pn(prd(G,P2))
            if (rb_qn(P2) == 0 .or. np == 0) cycle
            call scale_pairs(prd(G,P2), rb_qn(P2), np, nx, s(P2)%a)
            call dsyrk('U', 'T', nx, rb_qn(P2)*np, -cx, s(P2)%a, rb_qn(P2)*np, 1.0_dp, h7, nx)
         enddo
      else if (nq > 0) then
         call t_block(G, G, 1_is, 1_is, jx)
         call dtrsm('L', 'L', 'N', 'N', nq, nx, 1.0_dp, rb_l(G)%p, size(rb_l(G)%p,1), jx, nq)
         do gk = 1, nir
            gm = prd(G,gk)
            no1 = rb_no(gk); nm = rb_no(gm)
            if (no1 == 0 .or. nm == 0) cycle
            allocate(Un(nm,no1,nx))
            do i = 1, no1
               Un(:,i,:) = occ(rb_col(i,gk))*hx_u(G,gk)%a(:,i,:)
            enddo
            call dgemm('N', 'N', nq, nx, nm*no1, 2.0_dp, rb_zf(gm,gk)%a, nq, Un, nm*no1, 1.0_dp, jx, nq)
            deallocate(Un)
         enddo
      endif
      if (nq > 0) call dsyrk('U', 'T', nx, nq, 1.0_dp, jx, nq, 1.0_dp, h7, nx)
      do x1 = 1, nx
         h7(x1,1:x1-1) = h7(1:x1-1,x1)
      enddo
      st1(1) = st1(1) + wall_time() - t2

      ! b_U without exchange, Coulomb part of b^x
      do gk = 1, nir
         gm = prd(G,gk)
         no1 = rb_no(gk); nm = rb_no(gm); nf = rb_fn(gm)
         if (no1 == 0 .or. nf == 0) cycle
         if (nm > 0) then
            allocate(Un(nm,no1,nx), P1(nm,no1,nx), W(nm,no1,nx))
            !$omp parallel do private(x1, i) schedule(static)
            do x1 = 1, nx
               call dgemm('N', 'N', nm, no1, no1, -1.0_dp, hx_u(G,gk)%a(1,1,x1), nm, ep(gk)%a, no1, 0.0_dp, &
                    P1(1,1,x1), nm)
               do i = 1, no1
                  Un(:,i,x1) = occ(rb_col(i,gk))*hx_u(G,gk)%a(:,i,x1)
               enddo
            enddo
            !$omp end parallel do
            call dgemm('N', 'N', nf, no1*nx, nm, 1.0_dp, hj(gm)%a, nf, Un, nm, 1.0_dp, hx_b(G,gk)%a, nf)
            call dgemm('N', 'N', nf, no1*nx, nm, 1.0_dp, sxo(gm)%a, nf, P1, nm, 1.0_dp, hx_b(G,gk)%a, nf)
            ! its occupied part (X^T S X = 1)
            W = P1
            call dgemm('N', 'N', nm, no1*nx, nm, 1.0_dp, hoo(gm)%a, nm, Un, nm, 1.0_dp, W, nm)
            call dgemm('T', 'N', nx, nx, nm*no1, 2.0_dp, hx_u(G,gk)%a, nm*no1, W, nm*no1, 1.0_dp, h9, nx)
            deallocate(Un, P1, W)
         endif
         if (nq > 0) then
            !$omp parallel do private(i) schedule(static)
            do i = 1, no1
               call dgemm('N', 'N', nf, nx, nq, occ(rb_col(i,gk)), rb_y(gm,gk)%p(1,1,i), nf, jx, nq, 1.0_dp, &
                    hx_b(G,gk)%a(1,i,1), nf*max(no1,1))
            enddo
            !$omp end parallel do
         endif
      enddo
      if (exch) call exchange_part(G, nx, s, h9)
      do gk = 1, nir
         if (xcf) then
            hx_b(G,gk)%a = 2.0_dp*(hx_b(G,gk)%a + bxc(G,gk)%a)
            deallocate(bxc(G,gk)%a)
         else
            hx_b(G,gk)%a = 2.0_dp*hx_b(G,gk)%a
         endif
      enddo
      deallocate(jx)
    end subroutine one_irrep

    ! g of the orbitals of irrep gk
    subroutine to_blocks(G, gk, gm, b1)
      integer(is), intent(in) :: G, gk, gm
      real(dp), intent(inout) :: b1(max(rb_fn(gm),1),max(rb_no(gk),1),*)
      integer(is) :: x1, xs1, i, k1, m1, j
      real(dp)    :: c
      do x1 = 1, 3*natm
         xs1 = hx_idx(x1,G)
         if (xs1 == 0) cycle
         c = hx_coef(x1,G)
         do i = 1, rb_no(gk)
            k1 = rb_col(i,gk)
            do m1 = 1, nao
               j = rb_fidx(m1,gm)
               if (j > 0) b1(j,i,xs1) = b1(j,i,xs1) + c*rb_fcoef(m1,gm)*gx(m1,k1,x1)
            enddo
         enddo
      enddo
    end subroutine to_blocks

    ! U of the orbitals of irrep gk
    subroutine u_block(G, gk, gm, u1)
      integer(is), intent(in) :: G, gk, gm
      real(dp), intent(out)   :: u1(max(rb_no(gm),1),max(rb_no(gk),1),max(hx_n(G),1))
      integer(is) :: x1, xs1, i, j
      u1 = 0.0_dp
      do x1 = 1, 3*natm
         xs1 = hx_idx(x1,G)
         if (xs1 == 0) cycle
         do i = 1, rb_no(gk)
            do j = 1, rb_no(gm)
               u1(j,i,xs1) = u1(j,i,xs1) + hx_coef(x1,G)*U(rb_col(j,gm),rb_col(i,gk),x1)
            enddo
         enddo
      enddo
    end subroutine u_block

    ! a matrix of the symmetry-adapted displacements (irrep after irrep)
    ! to Cartesian displacements
    subroutine from_salc(A)
      real(dp), intent(inout) :: A(3*natm,3*natm)
      type(r2_t)  :: h1(8)
      integer(is) :: ir, o, n
      o = 0
      do ir = 1, nir
         n = hx_n(ir)
         allocate(h1(ir)%a(max(n,1),max(n,1)))
         h1(ir)%a(1:n,1:n) = A(o+1:o+n,o+1:o+n)
         o = o + n
      enddo
      call hess_cartesian(natm, h1, A)
    end subroutine from_salc

    ! t for the aux functions of irrep P2 and the pairs of product GP
    ! (without exchange: the only column)
    subroutine t_block(G, P2, GP, np, s1)
      integer(is), intent(in) :: G, P2, GP, np
      real(dp), intent(inout) :: s1(max(rb_qn(P2),1),max(np,1),*)
      integer(is) :: x1, xs1, ip, kl, n, i
      integer(is), allocatable :: lp(:), li(:)
      real(dp), allocatable    :: lc(:)
      real(dp)    :: c
      allocate(lp(naux), li(naux), lc(naux))
      n = 0
      do i = 1, naux
         if (ql(i) == 0 .or. rb_qidx(i,P2) == 0) cycle
         n = n + 1
         lp(n) = ql(i)
         li(n) = rb_qidx(i,P2)
         lc(n) = rb_qcoef(i,P2)
      enddo
      do x1 = 1, 3*natm
         xs1 = hx_idx(x1,G)
         if (xs1 == 0) cycle
         c = hx_coef(x1,G)
         do ip = 1, np
            kl = 1
            if (exch) kl = rb_pkl(ip,GP)
            do i = 1, n
               s1(li(i),ip,xs1) = s1(li(i),ip,xs1) + c*lc(i)*t(lp(i),kl,x1)
            enddo
         enddo
      enddo
      deallocate(lp, li, lc)
    end subroutine t_block

    ! s_kl += sum_m (U_mk B_ml + U_ml B_mk)
    subroutine orbital_part(G, nx, s)
      integer(is), intent(in)   :: G, nx
      type(r3_t), intent(inout) :: s(8)
      real(dp), allocatable :: A1(:,:,:)
      integer(is) :: x1, gk, gl, gm, P2, i, j, ip, nq, nl, nk
      do gk = 1, nir
         gm = prd(G,gk)
         nk = rb_no(gk)
         if (nk == 0 .or. rb_no(gm) == 0) cycle
         do gl = 1, nir
            P2 = prd(gm,gl)
            nq = rb_qn(P2); nl = rb_no(gl)
            if (nl == 0 .or. nq == 0) cycle
            !$omp parallel private(x1, i, j, ip, A1)
            call blas_sequential()
            allocate(A1(nq,nl,nk))
            !$omp do schedule(static)
            do x1 = 1, nx
               ! A(Q,l,k) = sum_m B(Q,l,m) U(m,k): the pair (k, l) once in each order
               call dgemm('N', 'N', nq*nl, nk, rb_no(gm), 1.0_dp, rb_zf(gl,gm)%a, nq*nl, hx_u(G,gk)%a(1,1,x1), &
                    rb_no(gm), 0.0_dp, A1, nq*nl)
               do i = 1, nk
                  do j = 1, nl
                     ip = rb_pidx(rb_col(i,gk),rb_col(j,gl))
                     if (gk == gl .and. i == j) then
                        s(P2)%a(:,ip,x1) = s(P2)%a(:,ip,x1) + 2.0_dp*A1(:,j,i)
                     else
                        s(P2)%a(:,ip,x1) = s(P2)%a(:,ip,x1) + A1(:,j,i)
                     endif
                  enddo
               enddo
            enddo
            !$omp end do
            deallocate(A1)
            if (nir == 1) call blas_restore()
            !$omp end parallel
         enddo
      enddo
    end subroutine orbital_part

    ! s_kl <- sqrt(w_kl (2 - delta_kl)) s_kl
    subroutine scale_pairs(GP, nq, np, nx, s1)
      integer(is), intent(in) :: GP, nq, np, nx
      real(dp), intent(inout) :: s1(nq,np,nx)
      integer(is) :: x1, ip
      !$omp parallel do private(x1, ip) schedule(static)
      do x1 = 1, nx
         do ip = 1, np
            s1(:,ip,x1) = pair_scale(rb_pk(ip,GP), rb_pl(ip,GP))*s1(:,ip,x1)
         enddo
      enddo
      !$omp end parallel do
    end subroutine scale_pairs

    pure function pair_scale(k1, l1) result(f)
      integer(is), intent(in) :: k1, l1
      real(dp) :: f
      f = rb_w(k1, l1)
      if (k1 /= l1) f = 2.0_dp*f
      f = sqrt(f)
    end function pair_scale

    ! exchange terms of b^x: R(Q,l,k,x) = -c_x (sum_n U_ln w_kn B_nk +
    ! w_kl s_kl), b += Y R; orb2 of its first part
    subroutine exchange_part(G, nx, s, h9)
      integer(is), intent(in) :: G, nx
      type(r3_t), intent(in)  :: s(8)
      real(dp), intent(inout) :: h9(nx,nx)
      real(dp), allocatable :: R(:,:,:,:), W(:,:,:)
      integer(is) :: gk, gl, gm, gn, P2, nk, nl, nm, nn, nc1, nq, nf, nb, x0, nb1, x1, i, j, ip, k1, l1
      real(dp)    :: f
      do gk = 1, nir
         gm = prd(G,gk)
         nk = rb_no(gk); nm = rb_no(gm); nf = rb_fn(gm)
         if (nk == 0 .or. nf == 0) cycle
         do gl = 1, nir
            nl = rb_no(gl)
            P2 = prd(gm,gl)
            nq = rb_qn(P2)
            if (nl == 0 .or. nq == 0) cycle
            gn = prd(G,gl)
            nn = rb_no(gn); nc1 = rb_nc(gn)
            nb = max(1, min(nx, int(batch_bytes/(8.0_dp*real(nq,dp)*real(nl,dp)*real(nk,dp)))))
            allocate(R(nq,nl,nk,nb), W(max(nm,1),nk,nb))
            do x0 = 0, nx-1, nb
               nb1 = min(nb, nx-x0)
               !$omp parallel private(x1, i, f)
               call blas_sequential()
               !$omp do collapse(2) schedule(static)
               do x1 = 1, nb1
                  do i = 1, nk
                     R(:,:,i,x1) = 0.0_dp
                     f = -cx
                     if (i <= rb_nc(gk)) f = -2.0_dp*cx
                     if (nc1 > 0) call dgemm('N', 'T', nq, nl, nc1, f, rb_zf(gn,gk)%a(1,1,i), nq, &
                          hx_u(G,gn)%a(1,1,x0+x1), nl, 0.0_dp, R(1,1,i,x1), nq)
                     if (nn > nc1) call dgemm('N', 'T', nq, nl, nn-nc1, -cx, rb_zf(gn,gk)%a(1,nc1+1,i), nq, &
                          hx_u(G,gn)%a(1,nc1+1,x0+x1), nl, 1.0_dp, R(1,1,i,x1), nq)
                  enddo
               enddo
               !$omp end do
               if (nir == 1) call blas_restore()
               !$omp end parallel
               if (nm > 0 .and. nn > 0) then
                  call dgemm('T', 'N', nm, nk*nb1, nq*nl, 1.0_dp, rb_zf(gl,gm)%a, nq*nl, R, nq*nl, 0.0_dp, W, nm)
                  call dgemm('T', 'N', nx, nb1, nm*nk, 2.0_dp, hx_u(G,gk)%a, nm*nk, W, nm*nk, 1.0_dp, h9(1,x0+1), nx)
               endif
               !$omp parallel do collapse(2) private(x1, i, j, k1, l1, ip, f) schedule(static)
               do x1 = 1, nb1
                  do i = 1, nk
                     do j = 1, nl
                        k1 = rb_col(i,gk)
                        l1 = rb_col(j,gl)
                        ip = rb_pidx(k1,l1)
                        f = -cx*rb_w(k1,l1)/pair_scale(k1,l1)
                        R(:,j,i,x1) = R(:,j,i,x1) + f*s(P2)%a(:,ip,x0+x1)
                     enddo
                  enddo
               enddo
               !$omp end parallel do
               call dgemm('N', 'N', nf, nk*nb1, nq*nl, 1.0_dp, rb_y(gm,gl)%p, nf, R, nq*nl, 1.0_dp, &
                    hx_b(G,gk)%a(1,1,x0+1), nf)
            enddo
            deallocate(R, W)
         enddo
      enddo
    end subroutine exchange_part

  end subroutine hess_first

  subroutine add_transpose(n, A)
    integer(is), intent(in) :: n
    real(dp), intent(inout) :: A(n,n)
    integer(is) :: i, j
    real(dp)    :: s
    do j = 1, n
       do i = 1, j
          s = A(i,j) + A(j,i)
          A(i,j) = s
          A(j,i) = s
       enddo
    enddo
  end subroutine add_transpose

!######################################################################
! hess_cartesian: H(x,y) from the blocks of the symmetry-adapted
! displacements
!######################################################################
  subroutine hess_cartesian(natm, h1, H)
    integer(is), intent(in) :: natm
    type(r2_t), intent(in)  :: h1(8)
    real(dp), intent(out)   :: H(3*natm,3*natm)
    integer(is) :: G, x, y
    H = 0.0_dp
    do G = 1, nir
       do y = 1, 3*natm
          if (hx_idx(y,G) == 0) cycle
          do x = 1, 3*natm
             if (hx_idx(x,G) == 0) cycle
             H(x,y) = H(x,y) + hx_coef(x,G)*hx_coef(y,G)*h1(G)%a(hx_idx(x,G),hx_idx(y,G))
          enddo
       enddo
    enddo
  end subroutine hess_cartesian

!######################################################################
! hess_first_orbitals: hx_z <- X U^x + z^x, the complete first-order
! orbitals
!######################################################################
  subroutine hess_first_orbitals()
    integer(is) :: G, gk, gm, nf, nm, n
    do G = 1, nir
       do gk = 1, nir
          gm = prd(G,gk)
          nf = rb_fn(gm); nm = rb_no(gm)
          n = rb_no(gk)*hx_n(G)
          if (nf == 0 .or. nm == 0 .or. n == 0) cycle
          call dgemm('N', 'N', nf, n, nm, 1.0_dp, rb_x(gm)%a, nf, hx_u(G,gk)%a, nm, 1.0_dp, hx_z(G,gk)%a, nf)
       enddo
    enddo
  end subroutine hess_first_orbitals

!######################################################################
! hess_orbitals: B(nao,ka,3 natm), in the AO basis and for Cartesian
! displacements, from blocks b(G,g)%a(functions of G x g, orbitals of g,
! displacements of G)
!######################################################################
  subroutine hess_orbitals(natm, b, Bao)
    integer(is), intent(in) :: natm
    type(r3_t), intent(in)  :: b(8,8)
    real(dp), intent(out)   :: Bao(rb_nao,rb_ka,3*natm)
    integer(is) :: G, gk, gm, x, xs1, i, k, m, j
    real(dp)    :: c
    !$omp parallel do private(x, G, xs1, c, gk, gm, i, k, m, j) schedule(static)
    do x = 1, 3*natm
       Bao(:,:,x) = 0.0_dp
       do G = 1, nir
          xs1 = hx_idx(x,G)
          if (xs1 == 0) cycle
          c = hx_coef(x,G)
          do gk = 1, nir
             gm = prd(G,gk)
             do i = 1, rb_no(gk)
                k = rb_col(i,gk)
                do m = 1, rb_nao
                   j = rb_fidx(m,gm)
                   if (j > 0) Bao(m,k,x) = Bao(m,k,x) + c*rb_fcoef(m,gm)*b(G,gk)%a(j,i,xs1)
                enddo
             enddo
          enddo
       enddo
    enddo
    !$omp end parallel do
  end subroutine hess_orbitals

end module scf_hess
