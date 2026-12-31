!**********************************************************************
! scf_cphf: linear equations A z = -b with the orbital Hessian A of the
! SCF state (closed shell or restricted open shell), for the vectors of
! all irreps of the perturbations at once. The unknowns are the
! rotations between the classes of orbitals:
!   z(a,k)  virtual a, occupied k:  z_k = sum_a C_a z(a,k)
!   z(o,c)  open o, closed c:       z_c += X_o z(o,c),  z_o -= X_c z(o,c)
! and a first-order Fock matrix b_k (scf_response, scf_resp_xc) has the
! rotation components C_a^T b_k and X_o^T b_c - X_c^T b_o.
!
! Solver: one subspace V per irrep for all its vectors, extended by the
! preconditioned residuals of the vectors that are not converged; the
! projected equations are solved directly (Galerkin). If the projected
! Hessian has an eigenvalue near zero, the solution with the smallest
! residual in the same subspace is taken. Negative eigenvalues are
! counted (the state is then not a minimum). The products of all irreps
! are made together: one pass over the grid per iteration.
!
! For the second-order energy E^xy = b^x.z^y + z^x.b^y + z^x.A z^y the
! error is of second order in the residuals.
!**********************************************************************
module scf_cphf

  use scf_constants
  use scf_io
  use scf_fock, only: have_xc
  use scf_resp_blocks
  use scf_response
  use scf_resp_xc
  !$ use omp_lib

  implicit none

  type(r2_t)  :: cp_c(8)                 ! virtual orbitals of the irreps (function, a)
  type(r2_t)  :: cp_d(8)                 ! orbital energy differences, (rotation, 1)
  integer(is) :: cp_nv(8) = 0, cp_n(8) = 0
  ! smallest |eigenvalue| of the projected Hessian for Galerkin, smallest
  ! denominator of the preconditioner
  real(dp), parameter :: ev_min = 0.02_dp, den_min = 0.1_dp
  ! seconds: two-electron and Fock part of the products, XC part, solver;
  ! XC part (thread sums): state, densities, kernel, potential
  real(dp) :: cp_time(3) = 0.0_dp, cp_xc(4) = 0.0_dp

  external :: dgemm, dsyevd, dpotrf, dtrsm, dgels
  private  :: dgemm, dsyevd, dpotrf, dtrsm, dgels

contains

  subroutine cphf_free()
    integer(is) :: g
    do g = 1, 8
       if (allocated(cp_c(g)%a)) deallocate(cp_c(g)%a)
       if (allocated(cp_d(g)%a)) deallocate(cp_d(g)%a)
    enddo
    cp_nv = 0
    cp_n = 0
  end subroutine cphf_free

!######################################################################
! cphf_set: virtual orbitals (eigenvectors of F_a + F_b in the complement
! of the occupied orbitals) and the preconditioner, after resp_set and
! rb_set. ierr 1: overlap matrix not positive definite
!######################################################################
  subroutine cphf_set(ierr)

    integer(is), intent(out) :: ierr
    type(r2_t)  :: ec(8), eo(8), kc(8), ko(8), kb(8)
    integer(is) :: g, GG, gk, gm, ie, k, a, o, n

    call cphf_free()
    cp_time = 0.0_dp
    cp_xc = 0.0_dp
    ierr = 0
    !$omp parallel do private(g, ie) schedule(dynamic,1) reduction(max:ierr) if(nir > 1)
    do g = 1, nir
       if (nir > 1) call blas_sequential()
       call virtuals(g, ec(g), eo(g), kc(g), ko(g), kb(g), ie)
       ierr = max(ierr, ie)
       if (nir > 1) call blas_restore()
    enddo
    !$omp end parallel do
    if (ierr /= 0) return

    do GG = 1, nir
       n = 0
       do gk = 1, nir
          gm = prd(GG,gk)
          n = n + cp_nv(gm)*rb_no(gk) + (rb_no(gm)-rb_nc(gm))*rb_nc(gk)
       enddo
       cp_n(GG) = n
       allocate(cp_d(GG)%a(max(n,1),1))
       n = 0
       do gk = 1, nir
          gm = prd(GG,gk)
          do k = 1, rb_no(gk)
             do a = 1, cp_nv(gm)
                n = n + 1
                if (k <= rb_nc(gk)) then
                   cp_d(GG)%a(n,1) = 2.0_dp*(ec(gm)%a(a,1) - kc(gk)%a(k,1))
                else
                   cp_d(GG)%a(n,1) = 2.0_dp*(eo(gm)%a(a,1) - ko(gk)%a(k,1))
                endif
             enddo
          enddo
          do k = 1, rb_nc(gk)
             do o = rb_nc(gm)+1, rb_no(gm)
                n = n + 1
                cp_d(GG)%a(n,1) = 2.0_dp*(kb(gm)%a(o,1) - kb(gk)%a(k,1))
             enddo
          enddo
       enddo
       do k = 1, n
          cp_d(GG)%a(k,1) = max(den_min, abs(cp_d(GG)%a(k,1)))
       enddo
    enddo

  end subroutine cphf_set

  ! one irrep: virtual orbitals, diagonals of F_a + F_b and F_a for them
  ! (ec, eo) and of F_a + F_b, F_a and F_b for the occupied ones
  subroutine virtuals(g, ec, eo, kc, ko, kb, ierr)
    integer(is), intent(in)   :: g
    type(r2_t), intent(inout) :: ec, eo, kc, ko, kb
    integer(is), intent(out)  :: ierr
    real(dp), allocatable    :: L(:,:), SX(:,:), FX(:,:), T(:,:), A(:,:), w(:), work(:)
    integer(is), allocatable :: iw(:)
    integer(is) :: n, m, i, j, iq(1)
    real(dp)    :: wq(1), low

    ierr = 0
    n = rb_fn(g); m = rb_no(g)
    cp_nv(g) = n - m
    allocate(cp_c(g)%a(max(n,1),max(n-m,1)), ec%a(max(n-m,1),1), eo%a(max(n-m,1),1), kc%a(max(m,1),1), &
         ko%a(max(m,1),1), kb%a(max(m,1),1))
    if (n == 0) return
    allocate(L(n,n), SX(n,max(m,1)), FX(n,max(m,1)), T(n,n), A(n,n), w(n))
    if (m > 0) then
       call dgemm('N', 'N', n, m, n, 1.0_dp, rs_s(g)%a, n, rb_x(g)%a, n, 0.0_dp, SX, n)
       call dgemm('N', 'N', n, m, n, 1.0_dp, rs_fc(g)%a, n, rb_x(g)%a, n, 0.0_dp, FX, n)
       kc%a(:,1) = column_dots(n, m, rb_x(g)%a, FX)
       call dgemm('N', 'N', n, m, n, 1.0_dp, rs_fo(g)%a, n, rb_x(g)%a, n, 0.0_dp, FX, n)
       ko%a(:,1) = column_dots(n, m, rb_x(g)%a, FX)
       kb%a = kc%a - ko%a
    endif
    if (n == m) return

    ! S = L L^T; Fock matrix and occupied orbitals in the basis L^-1
    L = rs_s(g)%a
    call dpotrf('L', n, L, n, ierr)
    if (ierr /= 0) then
       ierr = 1
       return
    endif
    A = rs_fc(g)%a
    call dtrsm('L', 'L', 'N', 'N', n, n, 1.0_dp, L, n, A, n)
    call dtrsm('R', 'L', 'T', 'N', n, n, 1.0_dp, L, n, A, n)
    if (m > 0) then
       ! O = L^-1 S X, orthonormal; A <- (1 - O O^T) A (1 - O O^T) + low O O^T
       call dtrsm('L', 'L', 'N', 'N', n, m, 1.0_dp, L, n, SX, n)
       low = 0.0_dp
       do j = 1, n
          low = max(low, sum(abs(A(:,j))))
       enddo
       low = -10.0_dp - 4.0_dp*low
       call dgemm('N', 'N', n, m, n, 1.0_dp, A, n, SX, n, 0.0_dp, FX, n)
       call dgemm('N', 'T', n, n, m, -1.0_dp, FX, n, SX, n, 1.0_dp, A, n)
       call dgemm('T', 'N', m, n, n, 1.0_dp, SX, n, A, n, 0.0_dp, T, n)
       call dgemm('N', 'N', n, n, m, -1.0_dp, SX, n, T, n, 1.0_dp, A, n)
       call dgemm('N', 'T', n, n, m, low, SX, n, SX, n, 1.0_dp, A, n)
       do j = 1, n
          do i = 1, j-1
             A(i,j) = 0.5_dp*(A(i,j) + A(j,i))
          enddo
       enddo
    endif
    call dsyevd('V', 'U', n, A, n, w, wq, -1, iq, -1, ierr)
    allocate(work(int(wq(1))), iw(iq(1)))
    call dsyevd('V', 'U', n, A, n, w, work, size(work), iw, size(iw), ierr)
    if (ierr /= 0) then
       ierr = 1
       return
    endif
    ! the occupied orbitals are the lowest m
    if (m > 0) then
       call dgemm('T', 'N', m, n-m, n, 1.0_dp, SX, n, A(1,m+1), n, 0.0_dp, T, n)
       call dgemm('N', 'N', n, n-m, m, -1.0_dp, SX, n, T, n, 1.0_dp, A(1,m+1), n)
    endif
    call dtrsm('L', 'L', 'T', 'N', n, n-m, 1.0_dp, L, n, A(1,m+1), n)
    cp_c(g)%a = A(:,m+1:n)
    ec%a(:,1) = w(m+1:n)
    call dgemm('N', 'N', n, n-m, n, 1.0_dp, rs_fo(g)%a, n, cp_c(g)%a, n, 0.0_dp, T, n)
    eo%a(:,1) = column_dots(n, n-m, cp_c(g)%a, T)

  end subroutine virtuals

  pure function column_dots(n, m, A, B) result(d)
    integer(is), intent(in) :: n, m
    real(dp), intent(in)    :: A(n,m), B(n,m)
    real(dp) :: d(m)
    integer(is) :: j
    do j = 1, m
       d(j) = dot_product(A(:,j), B(:,j))
    enddo
  end function column_dots

!######################################################################
! cphf_pack: rotation components r(cp_n(G),nv) of first-order Fock
! matrices b(g)%a(function, vector, orbital); cphf_unpack: first-order
! orbitals z(g)%a of rotations t
!######################################################################
  subroutine cphf_pack(G, nv, b, r)
    integer(is), intent(in) :: G, nv
    type(r3_t), intent(in)  :: b(8)
    real(dp), intent(out)   :: r(max(cp_n(G),1),nv)
    real(dp), allocatable :: T(:,:,:)
    integer(is) :: gk, gm, o, k, v, na, no1, nf, nop, nc1, i
    o = 0
    do gk = 1, nir
       gm = prd(G,gk)
       na = cp_nv(gm); no1 = rb_no(gk); nf = rb_fn(gm)
       if (na*no1 > 0) then
          allocate(T(na,nv,no1))
          call dgemm('T', 'N', na, nv*no1, nf, 1.0_dp, cp_c(gm)%a, nf, b(gk)%a, nf, 0.0_dp, T, na)
          do v = 1, nv
             do k = 1, no1
                r(o+(k-1)*na+1:o+k*na,v) = T(:,v,k)
             enddo
          enddo
          deallocate(T)
          o = o + na*no1
       endif
       nop = rb_no(gm) - rb_nc(gm); nc1 = rb_nc(gk)
       if (nop*nc1 > 0) then
          ! X_o^T b_c, o in gm; X_c^T b_o, c in gk = G x gm
          allocate(T(nop,nv,nc1))
          call dgemm('T', 'N', nop, nv*nc1, nf, 1.0_dp, rb_x(gm)%a(1,rb_nc(gm)+1), nf, b(gk)%a, nf, 0.0_dp, T, nop)
          do v = 1, nv
             do k = 1, nc1
                r(o+(k-1)*nop+1:o+k*nop,v) = T(:,v,k)
             enddo
          enddo
          deallocate(T)
          allocate(T(nc1,nv,nop))
          call dgemm('T', 'N', nc1, nv*nop, rb_fn(gk), -1.0_dp, rb_x(gk)%a, rb_fn(gk), b(gm)%a(1,1,rb_nc(gm)+1), &
               rb_fn(gk), 0.0_dp, T, nc1)
          do v = 1, nv
             do k = 1, nc1
                do i = 1, nop
                   r(o+(k-1)*nop+i,v) = r(o+(k-1)*nop+i,v) + T(k,v,i)
                enddo
             enddo
          enddo
          deallocate(T)
          o = o + nop*nc1
       endif
    enddo
  end subroutine cphf_pack

  subroutine cphf_unpack(G, nv, t, z)
    integer(is), intent(in)   :: G, nv
    real(dp), intent(in)      :: t(max(cp_n(G),1),nv)
    type(r3_t), intent(inout) :: z(8)
    real(dp), allocatable :: W(:,:,:)
    integer(is) :: gk, gm, o, k, v, na, no1, nf, nop, nc1, i
    do gk = 1, nir
       z(gk)%a = 0.0_dp
    enddo
    o = 0
    do gk = 1, nir
       gm = prd(G,gk)
       na = cp_nv(gm); no1 = rb_no(gk); nf = rb_fn(gm)
       if (na*no1 > 0) then
          allocate(W(na,nv,no1))
          do k = 1, no1
             do v = 1, nv
                W(:,v,k) = t(o+(k-1)*na+1:o+k*na,v)
             enddo
          enddo
          call dgemm('N', 'N', nf, nv*no1, na, 1.0_dp, cp_c(gm)%a, nf, W, na, 1.0_dp, z(gk)%a, nf)
          deallocate(W)
          o = o + na*no1
       endif
       nop = rb_no(gm) - rb_nc(gm); nc1 = rb_nc(gk)
       if (nop*nc1 > 0) then
          allocate(W(nop,nv,nc1))
          do k = 1, nc1
             do v = 1, nv
                W(:,v,k) = t(o+(k-1)*nop+1:o+k*nop,v)
             enddo
          enddo
          call dgemm('N', 'N', nf, nv*nc1, nop, 1.0_dp, rb_x(gm)%a(1,rb_nc(gm)+1), nf, W, nop, 1.0_dp, z(gk)%a, nf)
          deallocate(W)
          allocate(W(nc1,nv,nop))
          do i = 1, nop
             do v = 1, nv
                do k = 1, nc1
                   W(k,v,i) = t(o+(k-1)*nop+i,v)
                enddo
             enddo
          enddo
          call dgemm('N', 'N', rb_fn(gk), nv*nop, nc1, -1.0_dp, rb_x(gk)%a, rb_fn(gk), W, nc1, 1.0_dp, &
               z(gm)%a(1,1,rb_nc(gm)+1), rb_fn(gk))
          deallocate(W)
          o = o + nop*nc1
       endif
    enddo
  end subroutine cphf_unpack

!######################################################################
! cphf_product: complete first-order Fock matrices b(g,G) for the
! first-order orbitals z(g,G), g the irrep of the orbitals, nv(G) vectors
! of irrep G
!######################################################################
  subroutine cphf_product(nv, z, b)

    integer(is), intent(in)   :: nv(8)
    type(r3_t), intent(in)    :: z(8,8)
    type(r3_t), intent(inout) :: b(8,8)
    real(dp)    :: tm(5), t0
    integer(is) :: G, nt

    t0 = wall_time()
    tm = 0.0_dp
    nt = 1
    !$omp parallel do private(G) schedule(dynamic,1) reduction(+:tm) if(nir > 1)
    do G = 1, nir
       !$ nt = omp_get_num_threads()
       if (nv(G) == 0) cycle
       if (nir > 1) call blas_sequential()
       call resp_product(G, nv(G), z(1,G), b(1,G), tm)
       if (nir > 1) call blas_restore()
    enddo
    !$omp end parallel do
    rs_time(2:5) = rs_time(2:5) + tm(2:5)/real(nt,dp)
    cp_time(1) = cp_time(1) + wall_time() - t0
    if (have_xc) then
       t0 = wall_time()
       call resp_xc(nv, z, b, cp_xc)
       cp_time(2) = cp_time(2) + wall_time() - t0
    endif

  end subroutine cphf_product

!######################################################################
! cphf_ao: cphf_product for nvec sets of first-order orbitals z(nao,ka,
! nvec) in the AO basis (all irreps); xc: with the kernel
!######################################################################
  subroutine cphf_ao(nvec, z, b, xc)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: z(rb_nao,rb_ka,nvec)
    real(dp), intent(out)   :: b(rb_nao,rb_ka,nvec)
    logical, intent(in)     :: xc

    type(r3_t)  :: zg(8,8), bg(8,8)
    integer(is) :: G, gk, gm, v, i, k, m, j, nv(8)
    real(dp)    :: tm(5)

    nv = 0
    nv(1:nir) = nvec
    b = 0.0_dp
    tm = 0.0_dp
    do G = 1, nir
       do gk = 1, nir
          gm = prd(G,gk)
          allocate(zg(gk,G)%a(max(rb_fn(gm),1),nvec,max(rb_no(gk),1)), bg(gk,G)%a(max(rb_fn(gm),1),nvec,max(rb_no(gk),1)))
          zg(gk,G)%a = 0.0_dp
          do i = 1, rb_no(gk)
             k = rb_col(i,gk)
             do v = 1, nvec
                do m = 1, rb_nao
                   j = rb_fidx(m,gm)
                   if (j > 0) zg(gk,G)%a(j,v,i) = zg(gk,G)%a(j,v,i) + rb_fcoef(m,gm)*z(m,k,v)
                enddo
             enddo
          enddo
       enddo
    enddo
    if (xc) then
       call cphf_product(nv, zg, bg)
    else
       do G = 1, nir
          call resp_product(G, nvec, zg(1,G), bg(1,G), tm)
       enddo
       rs_time(2:5) = rs_time(2:5) + tm(2:5)
    endif
    do G = 1, nir
       do gk = 1, nir
          gm = prd(G,gk)
          do i = 1, rb_no(gk)
             k = rb_col(i,gk)
             do v = 1, nvec
                do m = 1, rb_nao
                   j = rb_fidx(m,gm)
                   if (j > 0) b(m,k,v) = b(m,k,v) + rb_fcoef(m,gm)*bg(gk,G)%a(j,v,i)
                enddo
             enddo
          enddo
          deallocate(zg(gk,G)%a, bg(gk,G)%a)
       enddo
    enddo

  end subroutine cphf_ao

!######################################################################
! cphf_solve: z of A z = -b for the vectors hb(G,g)%a(function, orbital,
! vector), hn(G) of irrep G; zs(G,g)%a in the same form, e2(G)%a(x,y) =
! b^x.z^y + z^x.b^y + z^x.A z^y. tol: largest residual norm of a vector;
! info: 1 converged (1/0), 2 iterations, 3 products, 4 negative
! eigenvalues of the projected Hessians, 5 their smallest eigenvalue, 6
! largest residual norm, 7 minimal-residual solutions taken, 8 largest
! subspace
!######################################################################
  subroutine cphf_solve(hn, hb, tol, maxit, zs, e2, info)

    integer(is), intent(in)   :: hn(8), maxit
    type(r3_t), intent(in)    :: hb(8,8)
    real(dp), intent(in)      :: tol
    type(r3_t), intent(inout) :: zs(8,8)
    type(r2_t), intent(inout) :: e2(8)
    real(dp), intent(out)     :: info(8)

    type(r2_t)  :: B(8), V(8), AV(8), W(8), S(8), Y(8), R(8)
    type(r3_t)  :: z(8,8), a(8,8)
    integer(is) :: G, gk, it, k, n, nb(8), nw(8), x, neg(8), nmr(8)
    real(dp)    :: t0, low(8), rmax(8)

    info = 0.0_dp
    nb = 0
    nw = 0
    neg = 0
    nmr = 0
    low = huge(1.0_dp)
    rmax = 0.0_dp

    ! right-hand sides and start vectors
    t0 = wall_time()
    !$omp parallel do private(G, n) schedule(dynamic,1) if(nir > 1)
    do G = 1, nir
       allocate(e2(G)%a(max(hn(G),1),max(hn(G),1)))
       e2(G)%a = 0.0_dp
       n = cp_n(G)
       if (hn(G) == 0 .or. n == 0) cycle
       if (nir > 1) call blas_sequential()
       allocate(B(G)%a(n,hn(G)), R(G)%a(n,hn(G)), V(G)%a(n,0), AV(G)%a(n,0), S(G)%a(0,0))
       call start(G, n, hn(G), B(G)%a)
       R(G)%a = B(G)%a
       call new_vectors(G, n, hn(G), R(G)%a, 0.0_dp, 0_is, V(G)%a, W(G), nw(G))
       if (nir > 1) call blas_restore()
    enddo
    !$omp end parallel do
    cp_time(3) = cp_time(3) + wall_time() - t0

    do it = 1, maxit
       if (sum(nw) == 0) exit
       info(2) = real(it,dp)
       info(3) = info(3) + real(sum(nw),dp)
       ! products of all irreps
       t0 = wall_time()
       do G = 1, nir
          if (nw(G) == 0) cycle
          do gk = 1, nir
             n = max(rb_fn(prd(G,gk)),1)
             allocate(z(gk,G)%a(n,nw(G),max(rb_no(gk),1)), a(gk,G)%a(n,nw(G),max(rb_no(gk),1)))
          enddo
          call cphf_unpack(G, nw(G), W(G)%a, z(1,G))
       enddo
       cp_time(3) = cp_time(3) + wall_time() - t0
       call cphf_product(nw, z, a)
       t0 = wall_time()
       !$omp parallel do private(G) schedule(dynamic,1) if(nir > 1)
       do G = 1, nir
          if (nw(G) == 0) cycle
          if (nir > 1) call blas_sequential()
          call project(G, cp_n(G), hn(G), nw(G), nb(G), a(1,G), B(G), V(G), AV(G), W(G), S(G), Y(G), R(G), neg(G), nmr(G), &
               low(G))
          call new_vectors(G, cp_n(G), hn(G), R(G)%a, tol, nb(G), V(G)%a, W(G), nw(G), rmax(G))
          if (nir > 1) call blas_restore()
       enddo
       !$omp end parallel do
       do G = 1, nir
          do gk = 1, nir
             if (allocated(z(gk,G)%a)) deallocate(z(gk,G)%a, a(gk,G)%a)
          enddo
       enddo
       cp_time(3) = cp_time(3) + wall_time() - t0
    enddo
    info(1) = merge(1.0_dp, 0.0_dp, maxval(rmax) <= tol)
    info(4) = real(sum(neg),dp)
    info(5) = minval(low)
    info(6) = maxval(rmax)
    info(7) = real(sum(nmr),dp)
    info(8) = real(maxval(nb),dp)

    ! solutions, second-order energies
    t0 = wall_time()
    do G = 1, nir
       do gk = 1, nir
          n = max(rb_fn(prd(G,gk)),1)
          allocate(zs(G,gk)%a(n,max(rb_no(gk),1),max(hn(G),1)))
          zs(G,gk)%a = 0.0_dp
       enddo
       if (hn(G) == 0 .or. nb(G) == 0) cycle
       call finish(G, cp_n(G), hn(G), nb(G), B(G)%a, V(G)%a, S(G)%a, Y(G)%a, e2(G)%a)
    enddo
    do G = 1, nir
       if (allocated(B(G)%a)) deallocate(B(G)%a, R(G)%a, V(G)%a, AV(G)%a, S(G)%a)
       if (allocated(W(G)%a)) deallocate(W(G)%a)
       if (allocated(Y(G)%a)) deallocate(Y(G)%a)
    enddo
    cp_time(3) = cp_time(3) + wall_time() - t0

  contains

    ! rotation components of the right-hand sides
    subroutine start(G, n, nx, B1)
      integer(is), intent(in) :: G, n, nx
      real(dp), intent(out)   :: B1(n,nx)
      type(r3_t)  :: t(8)
      integer(is) :: g1, x1
      do g1 = 1, nir
         allocate(t(g1)%a(max(rb_fn(prd(G,g1)),1),nx,max(rb_no(g1),1)))
         do x1 = 1, nx
            t(g1)%a(:,x1,:) = hb(G,g1)%a(:,:,x1)
         enddo
      enddo
      call cphf_pack(G, nx, t, B1)
    end subroutine start

    ! V, AV and the projected Hessian with the new vectors; the solution
    ! Y in the subspace and its residuals
    subroutine project(G, n, nx, nw1, nb1, a1, B1, V1, AV1, W1, S1, Y1, R1, neg1, nmr1, low1)
      integer(is), intent(in)    :: G, n, nx, nw1
      integer(is), intent(inout) :: nb1, neg1, nmr1
      type(r3_t), intent(in)     :: a1(8)
      type(r2_t), intent(inout)  :: B1, V1, AV1, W1, S1, Y1, R1
      real(dp), intent(inout)    :: low1
      real(dp), allocatable    :: T(:,:), U(:,:), e(:), work(:), P(:,:), M(:,:)
      integer(is), allocatable :: iw(:)
      integer(is) :: m1, i, j, ie, iq(1)
      real(dp)    :: wq(1)

      m1 = nb1 + nw1
      allocate(T(n,m1))
      T(:,1:nb1) = V1%a
      T(:,nb1+1:m1) = W1%a
      call move_alloc(T, V1%a)
      allocate(T(n,m1))
      T(:,1:nb1) = AV1%a
      call cphf_pack(G, nw1, a1, T(1,nb1+1))
      call move_alloc(T, AV1%a)
      allocate(T(m1,m1))
      T(1:nb1,1:nb1) = S1%a
      call dgemm('T', 'N', m1, nw1, n, 1.0_dp, V1%a, n, AV1%a(1,nb1+1), n, 0.0_dp, T(1,nb1+1), m1)
      do j = nb1+1, m1
         do i = 1, j
            if (i > nb1) T(i,j) = 0.5_dp*(T(i,j) + T(j,i))
            T(j,i) = T(i,j)
         enddo
      enddo
      call move_alloc(T, S1%a)
      nb1 = m1

      allocate(U(m1,m1), e(m1), P(m1,nx))
      U = S1%a
      call dsyevd('V', 'U', m1, U, m1, e, wq, -1, iq, -1, ie)
      allocate(work(int(wq(1))), iw(iq(1)))
      call dsyevd('V', 'U', m1, U, m1, e, work, size(work), iw, size(iw), ie)
      neg1 = count(e < 0.0_dp)
      low1 = e(1)
      if (allocated(Y1%a)) deallocate(Y1%a)
      allocate(Y1%a(m1,nx))
      call dgemm('T', 'N', m1, nx, n, -1.0_dp, V1%a, n, B1%a, n, 0.0_dp, P, m1)
      if (minval(abs(e)) > ev_min) then
         allocate(M(m1,nx))
         call dgemm('T', 'N', m1, nx, m1, 1.0_dp, U, m1, P, m1, 0.0_dp, M, m1)
         do j = 1, nx
            M(:,j) = M(:,j)/e
         enddo
         call dgemm('N', 'N', m1, nx, m1, 1.0_dp, U, m1, M, m1, 0.0_dp, Y1%a, m1)
      else
         ! smallest residual |b + A V y|
         nmr1 = nmr1 + 1
         allocate(M(n,m1), T(max(n,m1),nx))
         M = AV1%a
         T = -B1%a
         deallocate(work)
         call dgels('N', n, m1, nx, M, n, T, size(T,1), wq, -1, ie)
         allocate(work(int(wq(1))))
         call dgels('N', n, m1, nx, M, n, T, size(T,1), work, size(work), ie)
         Y1%a = T(1:m1,:)
      endif
      R1%a = B1%a
      call dgemm('N', 'N', n, nx, m1, 1.0_dp, AV1%a, n, Y1%a, m1, 1.0_dp, R1%a, n)
    end subroutine project

    ! preconditioned residuals of the vectors that are not converged,
    ! orthonormal to V and to each other
    subroutine new_vectors(G, n, nx, R1, tol1, nb1, V1, W1, nw1, rmx)
      integer(is), intent(in)   :: G, n, nx, nb1
      real(dp), intent(in)      :: R1(n,nx), tol1, V1(n,nb1)
      type(r2_t), intent(inout) :: W1
      integer(is), intent(out)  :: nw1
      real(dp), intent(out), optional :: rmx
      real(dp), allocatable    :: T(:,:), U(:,:), e(:), P(:,:), work(:), F(:,:)
      integer(is), allocatable :: iw(:)
      integer(is) :: x1, m, ie, iq(1), pass, k1, i
      real(dp)    :: rn, wq(1), rmx1

      if (allocated(W1%a)) deallocate(W1%a)
      nw1 = 0
      rmx1 = 0.0_dp
      allocate(T(n,nx))
      m = 0
      do x1 = 1, nx
         rn = sqrt(sum(R1(:,x1)**2))
         rmx1 = max(rmx1, rn)
         if (rn <= max(tol1, 1.0e-12_dp)) cycle
         m = m + 1
         T(:,m) = -R1(:,x1)/cp_d(G)%a(:,1)
         rn = sqrt(sum(T(:,m)**2))
         T(:,m) = T(:,m)/rn
      enddo
      if (present(rmx)) rmx = rmx1
      if (m == 0) return
      if (nb1 + 1 > n) return
      do pass = 1, 2
         if (nb1 > 0) then
            allocate(P(nb1,m))
            call dgemm('T', 'N', nb1, m, n, 1.0_dp, V1, n, T, n, 0.0_dp, P, nb1)
            call dgemm('N', 'N', n, m, nb1, -1.0_dp, V1, n, P, nb1, 1.0_dp, T, n)
            deallocate(P)
         endif
         ! symmetric orthonormalisation without the directions of small norm
         allocate(U(m,m), e(m))
         call dgemm('T', 'N', m, m, n, 1.0_dp, T, n, T, n, 0.0_dp, U, m)
         call dsyevd('V', 'U', m, U, m, e, wq, -1, iq, -1, ie)
         allocate(work(int(wq(1))), iw(iq(1)))
         call dsyevd('V', 'U', m, U, m, e, work, size(work), iw, size(iw), ie)
         deallocate(work, iw)
         k1 = count(e <= 1.0e-8_dp)
         if (k1 == m) return
         do i = k1+1, m
            U(:,i) = U(:,i)/sqrt(e(i))
         enddo
         allocate(F(n,m-k1))
         call dgemm('N', 'N', n, m-k1, m, 1.0_dp, T, n, U(1,k1+1), m, 0.0_dp, F, n)
         m = m - k1
         deallocate(T, U, e)
         call move_alloc(F, T)
      enddo
      nw1 = min(m, n-nb1)
      allocate(W1%a(n,nw1))
      W1%a = T(:,m-nw1+1:m)
    end subroutine new_vectors

    subroutine finish(G, n, nx, m, B1, V1, S1, Y1, H)
      integer(is), intent(in) :: G, n, nx, m
      real(dp), intent(in)    :: B1(n,nx), V1(n,m), S1(m,m), Y1(m,nx)
      real(dp), intent(inout) :: H(nx,nx)
      real(dp), allocatable :: Z1(:,:), T(:,:)
      type(r3_t)  :: t3(8)
      integer(is) :: g1, ix, iy
      allocate(Z1(n,nx), T(m,nx))
      call dgemm('N', 'N', n, nx, m, 1.0_dp, V1, n, Y1, m, 0.0_dp, Z1, n)
      call dgemm('T', 'N', nx, nx, n, 1.0_dp, B1, n, Z1, n, 0.0_dp, H, nx)
      do iy = 1, nx
         do ix = 1, iy
            H(ix,iy) = H(ix,iy) + H(iy,ix)
            H(iy,ix) = H(ix,iy)
         enddo
      enddo
      call dgemm('N', 'N', m, nx, m, 1.0_dp, S1, m, Y1, m, 0.0_dp, T, m)
      call dgemm('T', 'N', nx, nx, m, 1.0_dp, Y1, m, T, m, 1.0_dp, H, nx)
      do g1 = 1, nir
         allocate(t3(g1)%a(max(rb_fn(prd(G,g1)),1),nx,max(rb_no(g1),1)))
      enddo
      call cphf_unpack(G, nx, Z1, t3)
      do g1 = 1, nir
         do ix = 1, nx
            zs(G,g1)%a(:,:,ix) = t3(g1)%a(:,ix,:)
         enddo
      enddo
    end subroutine finish

  end subroutine cphf_solve

end module scf_cphf
