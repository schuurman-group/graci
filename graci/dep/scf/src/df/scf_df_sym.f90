!**********************************************************************
! scf_df_sym: density-fitting tensor, Coulomb and exchange matrices in
! the basis of the symmetry-adapted functions (SOs, tables in scf_sym)
!
! Tensor. An integral (P_G|ab) of three SOs vanishes unless the irrep G
! of the aux function is the product of the irreps g, h of a and b. The
! images of an aux function contribute equally to its SO, so that
!     (P_G|ab) = sqrt(l) sum_mn U_ma U_nb (P|mn),
! P the lead function of the orbit, l its length: only integrals with P
! on symmetry-unique atoms are made. The metric (P|Q) has one block
! L_G L_G^T per irrep, and
!     B_G = L_G^-1 (P_G|ab)
! differs from the tensor of the AO algorithm (scf_df) by a rotation of
! the aux index: J and K are the same operators. tb(G)%B(pairs, Q) holds
! every pair of irreps once: the blocks (g,h), g >= h, g x h = G, one
! after the other, each (n_g, n_h) column-major; full squares for g = h
! (G totally symmetric).
!
! Build (dfs_build). One task per aux shell on a lead atom. For one AO
! shell j at a time libcint writes the slab (i, j, P) for all shells i
! not before j (every pair of shells once, the diagonal halved); the
! index i is transformed at once, j is accumulated into its SOs, and the
! other half of the matrix comes from the transposed block at the end.
! The shells run orbit by orbit, so that the SO columns of an orbit are
! written while they are in the cache. Then one triangular solve per
! irrep.
!
! J and K for a totally symmetric density with a factor X whose columns
! belong to one irrep each (dfs_factor), closed and open columns apart:
!     j^Q  = sum_g B^Q_gg . D_gg       (G totally symmetric only)
!     Y^Q_gi = B^Q_gh X_hi, i in h,    K_gg = sum_h Y_gh Y_gh^T
! The half transformation is limited by the memory bandwidth (a few
! occupied orbitals per irrep), so a thread takes one column Q and makes
! both products of every block (g,h) from it, B X_h and B^T X_g. The
! slab Y(a, Q, i) of an irrep pair is one matrix (a, Qi) for dsyrk.
!
! The factor, j and Y of the last call are kept for the gradient
! (dfs_fitted).
!
! MO basis (dfs_mo), for orbitals that belong to one irrep each, X_g
! their coefficients in the SOs of g:
!     M^Q_gh = X_g^T B^Q_gh X_h,
! the same blocks as in the SO basis, (nmo_g, nmo_h) in place of
! (n_g, n_h).
!**********************************************************************
module scf_df_sym

  use scf_constants
  use scf_io
  use scf_cint
  use scf_sym
  use iso_c_binding
  !$ use omp_lib

  implicit none

  type sblock_t
     integer(is)           :: np = 0, nq = 0       ! pairs, aux functions
     integer(is)           :: off(8,8) = -1        ! offsets of the blocks (g,h), g >= h
     real(dp), allocatable :: B(:,:)               ! (np,nq)
     real(dp), allocatable :: L(:,:)               ! (nq,nq) Cholesky factor of the metric
  end type sblock_t

  ! factor of the density in one irrep: columns closed | open
  type sfactor_t
     integer(is)              :: nc = 0, no = 0
     real(dp), allocatable    :: X(:,:)            ! (so_n(g), nc+no)
     integer(is), allocatable :: col(:)            ! columns of xfa
  end type sfactor_t

  logical              :: dfs_ready = .false.
  integer(is)          :: dfs_naux = 0
  type(sblock_t), target :: tb(8)
  type(sfactor_t)      :: xs(8)
  ! the factor in the AO basis: xfa(nao,kfa), the first kfb columns closed
  real(dp), allocatable :: xfa(:,:)
  integer(is)          :: kfa = 0, kfb = 0
  ! j^Q of the totally symmetric aux functions and the slabs Y(g,h) of
  ! the last call: Yb(yoff(g,h)+1:), (so_n(g), nq, columns of h)
  real(dp), allocatable, target :: jqs(:), Yb(:)
  integer(ib)          :: yoff(8,8) = 0
  logical              :: ys_valid = .false.
  ! the columns Q of all blocks as tasks
  integer(is), allocatable :: tk_g(:), tk_q(:)

  ! largest part of a column outside its irrep, relative to its norm,
  ! that is ignored
  real(dp), parameter  :: pure_tol = 1.0e-10_dp
  ! largest element of a density between two irreps that is ignored
  real(dp), parameter  :: sym_tol = 1.0e-8_dp

  ! smallest squared pivot of the Cholesky factors relative to the
  ! diagonal element of the metric: the part of an aux function that the
  ! ones before it do not span
  real(dp), parameter  :: piv_tol = 1.0e-12_dp

  external :: dgemm, dgemv, dsyrk, dtrsm, dtrsv, dpotrf, dsyev
  private  :: dgemm, dgemv, dsyrk, dtrsm, dtrsv, dpotrf, dsyev

contains

  subroutine dfs_free()
    integer(is) :: g
    call dfs_free_density()
    do g = 1, 8
       if (allocated(tb(g)%B)) deallocate(tb(g)%B)
       if (allocated(tb(g)%L)) deallocate(tb(g)%L)
       tb(g)%np = 0; tb(g)%nq = 0; tb(g)%off = -1
    enddo
    if (allocated(tk_g)) deallocate(tk_g, tk_q)
    dfs_ready = .false.
    dfs_naux = 0
  end subroutine dfs_free

  ! what belongs to the last density; the tensor stays
  subroutine dfs_free_density()
    integer(is) :: g
    do g = 1, 8
       if (allocated(xs(g)%X)) deallocate(xs(g)%X)
       if (allocated(xs(g)%col)) deallocate(xs(g)%col)
       xs(g)%nc = 0; xs(g)%no = 0
    enddo
    if (allocated(xfa)) deallocate(xfa)
    if (allocated(jqs)) deallocate(jqs)
    if (allocated(Yb)) deallocate(Yb)
    kfa = 0; kfb = 0
    ys_valid = .false.
  end subroutine dfs_free_density

!######################################################################
! dfs_build: the tensor from the shells given to cint_set (scf_cint)
! and the metric V(naux,naux) = (P|Q); the tables of the AOs and of the
! aux functions are those of scf_sym.
! stats: seconds for the metric, the integrals, the triangular solves
! and in total, bytes of the tensor, integral values made, values of
! the full tensor, tasks
! ierr 1: no tables or sizes differ; 2: a block of the metric is not
! positive definite, or an aux function depends linearly on the others
! (piv_tol)
!######################################################################
  subroutine dfs_build(naux, V, stats, ierr)

    integer(is), intent(in)  :: naux
    real(dp), intent(in)     :: V(naux,naux)
    real(dp), intent(out)    :: stats(8)
    integer(is), intent(out) :: ierr

    real(dp), allocatable :: Vb(:)
    integer(is) :: g, ie, ntot, q, p, k
    real(dp)    :: t0, t1, vals

    t0 = wall_time()
    stats = 0.0_dp
    call dfs_free()
    ierr = 1
    if (sym_code == 0 .or. .not. cint_ready .or. .not. allocated(sq_idx)) return
    if (sym_nfn /= cn_nao .or. sym_naux /= naux .or. cn_naux /= naux .or. sym_natm /= cn_nat) return
    ierr = 0

    ! Cholesky factors of the blocks of the metric
    ntot = sum(sq_n(1:sym_nop)**2)
    allocate(Vb(ntot))
    call aux_blocks(naux, V, ntot, Vb)
    p = 0
    do g = 1, sym_nop
       tb(g)%nq = sq_n(g)
       call sym_so_layout(sym_code, g-1, so_n, tb(g)%off, tb(g)%np, ie)
       if (ie /= 0) call sym_abort('sym_so_layout', ie)
       q = sq_n(g)
       allocate(tb(g)%L(max(q,1),max(q,1)), tb(g)%B(max(tb(g)%np,1),max(q,1)))
       if (q == 0) cycle
       do k = 1, q
          tb(g)%L(:,k) = Vb(p+(k-1)*q+1:p+k*q)
       enddo
       call dpotrf('L', q, tb(g)%L, q, ie)
       if (ie == 0) then
          do k = 1, q
             if (tb(g)%L(k,k)**2 < piv_tol*Vb(p+(k-1)*q+k)) ie = k
          enddo
       endif
       p = p + q*q
       if (ie /= 0) then
          ierr = 2
          exit
       endif
    enddo
    deallocate(Vb)
    if (ierr /= 0) then
       call dfs_free()
       return
    endif
    stats(1) = wall_time() - t0

    ! integrals in the SO basis
    t1 = wall_time()
    call integrals(vals, k)
    stats(2) = wall_time() - t1
    stats(6) = vals
    stats(8) = real(k, dp)

    ! B = (P|ab) L^-T over the aux index
    t1 = wall_time()
    allocate(tk_g(naux), tk_q(naux))
    k = 0
    do g = 1, sym_nop
       if (tb(g)%nq == 0) cycle
       if (tb(g)%np > 0) then
          call dtrsm('R', 'L', 'T', 'N', tb(g)%np, tb(g)%nq, 1.0_dp, tb(g)%L, tb(g)%nq, tb(g)%B, tb(g)%np)
          stats(5) = stats(5) + 8.0_dp*real(tb(g)%np,dp)*real(tb(g)%nq,dp)
       endif
       do q = 1, tb(g)%nq
          k = k + 1
          tk_g(k) = g
          tk_q(k) = q
       enddo
    enddo
    stats(3) = wall_time() - t1
    stats(7) = 0.5_dp*real(cn_nao,dp)*real(cn_nao+1,dp)*real(naux,dp)
    dfs_naux = naux
    dfs_ready = .true.
    stats(4) = wall_time() - t0

  end subroutine dfs_build

!######################################################################
! integrals: (P_G|ab) into tb(G)%B, one task per aux shell on an atom
! that leads its orbit; vals: integral values made, ntask: tasks
!######################################################################
  subroutine integrals(vals, ntask)

    real(dp), intent(out)    :: vals
    integer(is), intent(out) :: ntask

    integer(is), allocatable :: ts(:), key(:), lead(:), os(:), nsa(:), sat(:,:)
    integer(is), allocatable :: em(:,:), ea(:,:), es(:,:)
    real(dp), allocatable    :: ec(:,:)
    real(dp), allocatable, target :: S(:), cache(:)
    real(dp), allocatable    :: Z(:,:), t(:)
    type(c_ptr) :: opt
    integer(is) :: ne(8), so0(8), zo(8,8)
    integer(is) :: k, sh, i, j, a, r, ip, ie, m, g, h, b, nir

    nir = sym_nop
    ! aux shells on lead atoms, the most expensive first
    allocate(lead(cn_nat), ts(cn_ax), key(cn_ax))
    call sym_lead_atoms(cn_nat, sym_nop, sym_aimg, lead, ie)
    if (ie /= 0) call sym_abort('sym_lead_atoms', ie)
    ntask = 0
    do k = 1, cn_ax
       sh = cn_ao + k
       if (lead(sha(sh)) == 0) cycle
       ntask = ntask + 1
       ts(ntask) = sh
       key(ntask) = shn(sh)*cbas(3,sh)
    enddo
    do i = 2, ntask
       k = ts(i); r = key(i)
       j = i - 1
       do while (j >= 1)
          if (key(j) >= r) exit
          ts(j+1) = ts(j); key(j+1) = key(j)
          j = j - 1
       enddo
       ts(j+1) = k; key(j+1) = r
    enddo

    ! AO shells orbit by orbit: shell r of an atom and of its images
    allocate(nsa(cn_nat), sat(cn_ao,cn_nat), os(cn_ao))
    nsa = 0
    do sh = 1, cn_ao
       a = sha(sh)
       nsa(a) = nsa(a) + 1
       sat(nsa(a),a) = sh
    enddo
    k = 0
    do a = 1, cn_nat
       if (lead(a) == 0) cycle
       do r = 1, nsa(a)
          do ip = 1, sym_nop
             b = sym_aimg(a,ip)
             if (any(sym_aimg(a,1:ip-1) == b)) cycle
             k = k + 1
             os(k) = sat(r,b)
          enddo
       enddo
    enddo

    ! coefficients of every irrep in the order of the shells: function
    ! em, SO ea, coefficient ec; es: first entry of a shell or later ones
    allocate(em(cn_nao,8), ea(cn_nao,8), ec(cn_nao,8), es(cn_ao+1,8))
    ne = 0
    do ip = 1, cn_ao
       sh = os(ip)
       es(ip,:) = ne + 1
       do m = sho(sh)+1, sho(sh)+shn(sh)
          do g = 1, nir
             if (so_idx(m,g) == 0) cycle
             ne(g) = ne(g) + 1
             em(ne(g),g) = m
             ea(ne(g),g) = so_idx(m,g)
             ec(ne(g),g) = so_coef(m,g)
          enddo
       enddo
    enddo
    es(cn_ao+1,:) = ne + 1

    ! positions of the irreps in a vector over all SOs, and of the blocks
    ! (g = h x G, h) in the work matrix of one aux function
    so0 = 0
    do g = 2, nir
       so0(g) = so0(g-1) + so_n(g-1)
    enddo
    zo = 0
    m = 0
    do g = 1, nir
       do h = 1, nir
          zo(h,g) = m
          m = m + so_n(sym_prod(h,g))*so_n(h)
       enddo
    enddo

    opt = c_null_ptr
    call int3c2e_optimizer(opt, catm, cn_atm, cbas, cn_ao, cenv)
    vals = 0.0_dp
    !$omp parallel private(k, S, cache, Z, t) reduction(+:vals)
    call blas_sequential()
    allocate(S(cn_nao*shmax_ao*shmax_ax), cache(ncache3), Z(cn_nao*cn_nao,shmax_ax), t(cn_nao))
    !$omp do schedule(dynamic,1)
    do k = 1, ntask
       call task(ts(k), shn(ts(k)), S, cache, Z, t, vals)
    enddo
    !$omp end do
    deallocate(S, cache, Z, t)
    call blas_restore()
    !$omp end parallel
    call cint_del_optimizer(opt)
    deallocate(lead, ts, key, nsa, sat, os, em, ea, ec, es)

  contains

    subroutine task(s1, nP, Sl, cache1, Zw, tv, v1)
      integer(is), intent(in) :: s1, nP
      real(dp), intent(inout), target :: Sl(cn_nao,*), cache1(*)
      real(dp), intent(inout) :: Zw(cn_nao*cn_nao,nP), tv(*), v1
      integer(is)    :: p, pj, pi, j1, i1, dj, di, n, nn, nz, gg, hh, bb, e, G1, o, ng, nG1(shmax_ax)
      integer(is)    :: lG(8,shmax_ax), l, col, oo
      integer(c_int) :: dims(3), shls(3)
      logical        :: need
      real(dp)       :: c, f

      ! the irreps lG(1:nG1(p),p) of the aux functions
      do p = 1, nP
         nG1(p) = 0
         do G1 = 1, nir
            if (sq_idx(sho(s1)+p,G1) == 0) cycle
            nG1(p) = nG1(p) + 1
            lG(nG1(p),p) = G1
            do hh = 1, nir
               o = zo(hh,G1)
               do e = 1, so_n(sym_prod(hh,G1))*so_n(hh)
                  Zw(o+e,p) = 0.0_dp
               enddo
            enddo
         enddo
      enddo

      do pj = 1, cn_ao
         j1 = os(pj)
         dj = shn(j1)
         dims(1) = cn_nao; dims(2) = dj; dims(3) = nP
         shls(2) = j1 - 1; shls(3) = s1 - 1
         do pi = pj, cn_ao
            i1 = os(pi)
            di = shn(i1)
            shls(1) = i1 - 1
            nz = f3c(c_loc(Sl(sho(i1)+1,1)), dims, shls, catm, cn_atm, cbas, cn_bas, cenv, opt, c_loc(cache1))
            if (nz == 0 .or. pi == pj) then
               f = 0.5_dp
               if (nz == 0) f = 0.0_dp
               do n = 1, dj*nP
                  do e = sho(i1)+1, sho(i1)+di
                     if (nz == 0) then
                        Sl(e,n) = 0.0_dp
                     else
                        Sl(e,n) = f*Sl(e,n)
                     endif
                  enddo
               enddo
            endif
            v1 = v1 + real(di*dj*nP,dp)
         enddo
         do p = 1, nP
            do n = 1, dj
               nn = sho(j1) + n
               do gg = 1, nir
                  ! is this irrep of the first index needed?
                  need = .false.
                  do hh = 1, nir
                     if (so_idx(nn,hh) > 0 .and. sq_idx(sho(s1)+p,sym_prod(gg,hh)) > 0) need = .true.
                  enddo
                  if (.not. need) cycle
                  o = so0(gg)
                  do e = 1, so_n(gg)
                     tv(o+e) = 0.0_dp
                  enddo
                  do e = es(pj,gg), ne(gg)
                     tv(o+ea(e,gg)) = tv(o+ea(e,gg)) + ec(e,gg)*Sl(em(e,gg),(p-1)*dj+n)
                  enddo
               enddo
               do hh = 1, nir
                  bb = so_idx(nn,hh)
                  if (bb == 0) cycle
                  c = so_coef(nn,hh)
                  do l = 1, nG1(p)
                     G1 = lG(l,p)
                     gg = sym_prod(hh,G1)
                     ng = so_n(gg)
                     o = zo(hh,G1) + (bb-1)*ng
                     oo = so0(gg)
                     do e = 1, ng
                        Zw(o+e,p) = Zw(o+e,p) + c*tv(oo+e)
                     enddo
                  enddo
               enddo
            enddo
         enddo
      enddo

      ! both halves of the matrix into the tensor
      do p = 1, nP
         f = sqrt(real(sq_len(sho(s1)+p),dp))
         do l = 1, nG1(p)
            G1 = lG(l,p)
            col = sq_idx(sho(s1)+p,G1)
            do hh = 1, nir
               gg = sym_prod(hh,G1)
               if (gg < hh) cycle
               call add_halves(so_n(gg), so_n(hh), f, Zw(zo(hh,G1)+1,p), Zw(zo(gg,G1)+1,p), &
                    tb(G1)%B(tb(G1)%off(gg,hh)+1,col))
            enddo
         enddo
      enddo
    end subroutine task

    ! B(a,b) = f (Z1(a,b) + Z2(b,a))
    subroutine add_halves(ng, nh, f, Z1, Z2, Bo)
      integer(is), intent(in) :: ng, nh
      real(dp), intent(in)    :: f, Z1(ng,nh), Z2(nh,ng)
      real(dp), intent(out)   :: Bo(ng,nh)
      integer(is) :: a1, b1
      do b1 = 1, nh
         do a1 = 1, ng
            Bo(a1,b1) = f*(Z1(a1,b1) + Z2(b1,a1))
         enddo
      enddo
    end subroutine add_halves

  end subroutine integrals

!######################################################################
! dfs_factor: the factor X(nao,ka) (first kb columns closed) of the
! density for dfs_jk. If every column belongs to one irrep, the columns
! are sorted into their irreps. If not (start densities), the blocks of
! the closed and of the open density are factored by eigenvectors (the
! density has to be totally symmetric). xfa, kfa, kfb: the factor used,
! in the AO basis.
! ierr 1: the density is not totally symmetric
!######################################################################
  subroutine dfs_factor(nao, ka, kb, X, ierr)

    integer(is), intent(in)  :: nao, ka, kb
    real(dp), intent(in)     :: X(nao,ka)
    integer(is), intent(out) :: ierr

    real(dp), allocatable    :: C(:,:), W(:,:), D(:,:), ev(:), wk(:)
    integer(is), allocatable :: ir(:)
    integer(is) :: g, h, j, m, k, n, i, part, c0, nk, info, nn, so0(8)
    real(dp)    :: r(8), tot
    logical     :: pure

    ierr = 0
    ys_valid = .false.
    so0 = 0
    do g = 2, sym_nop
       so0(g) = so0(g-1) + so_n(g-1)
    enddo
    ! coefficients of the columns in the SO basis
    allocate(C(nao,max(ka,1)), ir(max(ka,1)))
    pure = .true.
    do j = 1, ka
       C(:,j) = 0.0_dp
       do g = 1, sym_nop
          do m = 1, nao
             if (so_idx(m,g) > 0) C(so0(g)+so_idx(m,g),j) = C(so0(g)+so_idx(m,g),j) + so_coef(m,g)*X(m,j)
          enddo
          r(g) = sum(C(so0(g)+1:so0(g)+so_n(g),j)**2)
       enddo
       ir(j) = maxloc(r(1:sym_nop), 1)
       tot = sum(r(1:sym_nop))
       r(ir(j)) = 0.0_dp
       if (sqrt(sum(r(1:sym_nop))) > pure_tol*sqrt(tot)) pure = .false.
    enddo

    do g = 1, sym_nop
       if (allocated(xs(g)%X)) deallocate(xs(g)%X)
       if (allocated(xs(g)%col)) deallocate(xs(g)%col)
       xs(g)%nc = 0
       xs(g)%no = 0
    enddo
    if (allocated(xfa)) deallocate(xfa)

    if (pure) then
       do g = 1, sym_nop
          xs(g)%nc = count(ir(1:kb) == g)
          xs(g)%no = count(ir(kb+1:ka) == g)
          n = xs(g)%nc + xs(g)%no
          allocate(xs(g)%X(max(so_n(g),1),max(n,1)), xs(g)%col(max(n,1)))
          k = 0
          do j = 1, ka
             if (ir(j) /= g) cycle
             k = k + 1
             xs(g)%X(1:so_n(g),k) = C(so0(g)+1:so0(g)+so_n(g),j)
             xs(g)%col(k) = j
          enddo
       enddo
       allocate(xfa(nao,max(ka,1)))
       if (ka > 0) xfa(:,1:ka) = X
       kfa = ka
       kfb = kb
       deallocate(C, ir)
       return
    endif

    ! blocks of the closed and open densities; the blocks between two
    ! irreps have to vanish
    allocate(W(nao,2*nao), D(nao,nao))
    do g = 1, sym_nop
       allocate(xs(g)%X(max(so_n(g),1),max(2*so_n(g),1)), xs(g)%col(max(2*so_n(g),1)))
    enddo
    kfa = 0
    do part = 1, 2
       c0 = merge(0_is, kb, part == 1)
       nk = merge(kb, ka-kb, part == 1)
       if (nk > 0) then
          call dgemm('N', 'T', nao, nao, nk, 1.0_dp, C(1,c0+1), nao, C(1,c0+1), nao, 0.0_dp, D, nao)
          do g = 1, sym_nop
             do h = 1, sym_nop
                if (h == g .or. so_n(g) == 0 .or. so_n(h) == 0) cycle
                if (maxval(abs(D(so0(g)+1:so0(g)+so_n(g),so0(h)+1:so0(h)+so_n(h)))) > sym_tol) ierr = 1
             enddo
          enddo
          do g = 1, sym_nop
             n = so_n(g)
             if (n == 0) cycle
             allocate(ev(n), wk(max(1,8*n)))
             nn = 8*n
             call dsyev('V', 'U', n, D(so0(g)+1,so0(g)+1), nao, ev, wk, nn, info)
             k = xs(g)%nc + xs(g)%no
             do i = n, 1, -1
                if (ev(i) < 1.0e-12_dp) exit
                k = k + 1
                kfa = kfa + 1
                xs(g)%X(:,k) = D(so0(g)+1:so0(g)+n,so0(g)+i)*sqrt(ev(i))
                xs(g)%col(k) = kfa
                W(:,kfa) = 0.0_dp
                do m = 1, nao
                   if (so_idx(m,g) > 0) W(m,kfa) = so_coef(m,g)*xs(g)%X(so_idx(m,g),k)
                enddo
             enddo
             if (part == 1) then
                xs(g)%nc = k
             else
                xs(g)%no = k - xs(g)%nc
             endif
             deallocate(ev, wk)
          enddo
       endif
       if (part == 1) kfb = kfa
    enddo
    allocate(xfa(nao,max(kfa,1)))
    if (kfa > 0) xfa(:,1:kfa) = W(:,1:kfa)
    deallocate(C, ir, W, D)

  end subroutine dfs_factor

!######################################################################
! dfs_jk_blocks: blocks (so_ntot, scf_sym) of J of the density
! 2 X_c X_c^T + X_o X_o^T of the factor of dfs_factor and, with wantk,
! of K1 = K[X_c X_c^T] and K2 = K[X_o X_o^T]; tj, tk: seconds, flop:
! operations of K
!######################################################################
  subroutine dfs_jk_blocks(wantk, Jb, K1b, K2b, tj, tk, flop)

    logical, intent(in)   :: wantk
    real(dp), intent(out) :: Jb(so_ntot), K1b(so_ntot), K2b(so_ntot), tj, tk, flop

    real(dp), allocatable :: Db(:)
    integer(is) :: g, h, n, nq, k, q, GG, ng, nh, og, oh, o
    integer(ib) :: need, l
    real(dp)    :: t0

    ! Coulomb
    t0 = wall_time()
    allocate(Db(so_ntot))
    Db = 0.0_dp
    K1b = 0.0_dp
    K2b = 0.0_dp
    flop = 0.0_dp
    tk = 0.0_dp
    do g = 1, sym_nop
       n = so_n(g)
       if (n == 0) cycle
       if (xs(g)%nc > 0) call dgemm('N', 'T', n, n, xs(g)%nc, 2.0_dp, xs(g)%X, size(xs(g)%X,1), xs(g)%X, &
            size(xs(g)%X,1), 0.0_dp, Db(so_off(g)+1), n)
       if (xs(g)%no > 0) call dgemm('N', 'T', n, n, xs(g)%no, 1.0_dp, xs(g)%X(1,xs(g)%nc+1), size(xs(g)%X,1), &
            xs(g)%X(1,xs(g)%nc+1), size(xs(g)%X,1), 1.0_dp, Db(so_off(g)+1), n)
    enddo
    nq = tb(1)%nq
    if (allocated(jqs)) deallocate(jqs)
    allocate(jqs(max(nq,1)))
    call dgemv('T', tb(1)%np, nq, 1.0_dp, tb(1)%B, tb(1)%np, Db, 1, 0.0_dp, jqs, 1)
    call dgemv('N', tb(1)%np, nq, 1.0_dp, tb(1)%B, tb(1)%np, jqs, 1, 0.0_dp, Jb, 1)
    deallocate(Db)
    tj = wall_time() - t0
    ys_valid = .false.
    if (.not. wantk) return

    ! exchange: slabs Y(g,h)
    t0 = wall_time()
    need = 0
    do h = 1, sym_nop
       oh = xs(h)%nc + xs(h)%no
       do g = 1, sym_nop
          yoff(g,h) = need
          l = int(so_n(g),ib)*int(tb(sym_prod(g,h))%nq,ib)*int(oh,ib)
          need = need + l
          flop = flop + real(l,dp)*(2.0_dp*real(so_n(h),dp) + real(so_n(g),dp))
       enddo
    enddo
    if (allocated(Yb)) then
       if (size(Yb,kind=ib) < need) deallocate(Yb)
    endif
    if (.not. allocated(Yb)) allocate(Yb(max(need,1_ib)))

    !$omp parallel private(k, GG, q, g, h, ng, nh, og, oh, o, nq)
    call blas_sequential()
    !$omp do schedule(dynamic,2)
    do k = 1, dfs_naux
       GG = tk_g(k)
       q = tk_q(k)
       nq = tb(GG)%nq
       do h = 1, sym_nop
          g = sym_prod(h,GG)
          if (g < h) cycle
          ng = so_n(g); nh = so_n(h)
          if (ng == 0 .or. nh == 0) cycle
          o = tb(GG)%off(g,h) + 1
          oh = xs(h)%nc + xs(h)%no
          if (oh > 0) call dgemm('N', 'N', ng, oh, nh, 1.0_dp, tb(GG)%B(o,q), ng, xs(h)%X, size(xs(h)%X,1), &
               0.0_dp, Yb(yoff(g,h)+int(q-1,ib)*ng+1), ng*nq)
          if (g == h) cycle
          og = xs(g)%nc + xs(g)%no
          if (og > 0) call dgemm('T', 'N', nh, og, ng, 1.0_dp, tb(GG)%B(o,q), ng, xs(g)%X, size(xs(g)%X,1), &
               0.0_dp, Yb(yoff(h,g)+int(q-1,ib)*nh+1), nh*nq)
       enddo
    enddo
    !$omp end do
    ! K_gg, closed and open columns
    !$omp do schedule(dynamic,1)
    do g = 1, sym_nop
       ng = so_n(g)
       if (ng == 0) cycle
       do h = 1, sym_nop
          nq = tb(sym_prod(g,h))%nq
          if (nq == 0) cycle
          if (xs(h)%nc > 0) call dsyrk('U', 'N', ng, nq*xs(h)%nc, 1.0_dp, Yb(yoff(g,h)+1), ng, 1.0_dp, &
               K1b(so_off(g)+1), ng)
          if (xs(h)%no > 0) call dsyrk('U', 'N', ng, nq*xs(h)%no, 1.0_dp, &
               Yb(yoff(g,h)+int(ng,ib)*nq*xs(h)%nc+1), ng, 1.0_dp, K2b(so_off(g)+1), ng)
       enddo
       call mirror(ng, K1b(so_off(g)+1))
       call mirror(ng, K2b(so_off(g)+1))
    enddo
    !$omp end do
    call blas_restore()
    !$omp end parallel
    ys_valid = .true.
    tk = wall_time() - t0

  end subroutine dfs_jk_blocks

  subroutine mirror(n, A)
    integer(is), intent(in) :: n
    real(dp), intent(inout) :: A(n,n)
    integer(is) :: i, j
    do j = 1, n
       do i = j+1, n
          A(i,j) = A(j,i)
       enddo
    enddo
  end subroutine mirror

!######################################################################
! dfs_fitted: fitted density of the last dfs_jk call in the basis of the
! aux functions (not SOs):
!   cvec(naux)       c = L^-T j
!   d(ka,ka,naux)    d^P_kl = sum_Q (L^-T)_PQ Z^Q_kl, Z^Q = X^T Y^Q,
!                    k, l the columns of xfa (wantd; needs K)
!   ejj              sum_Q j^Q j^Q
!   exx              sum_Q sum_kl w_kl (Z^Q_kl)^2, w = 2 for two closed
!                    orbitals, else 1
!   dj               largest |j from Z - j|
! c and d have the symmetry of the density to rounding error: the solves
! are made in the SO basis.
!######################################################################
  subroutine dfs_fitted(wantd, ka, naux, cvec, d, ejj, exx, dj)

    logical, intent(in)   :: wantd
    integer(is), intent(in) :: ka, naux
    real(dp), intent(out) :: cvec(naux), d(ka,ka,*), ejj, exx, dj

    type wblock_t
       real(dp), allocatable :: W(:,:,:)           ! (og, oh, nq)
    end type wblock_t
    type(wblock_t) :: wb(8,8)
    real(dp), allocatable :: c(:), Zt(:,:,:), jz(:)
    integer(is) :: g, h, GG, nq, og, oh, q, i, k, p, s
    real(dp)    :: acc, w

    nq = tb(1)%nq
    ejj = sum(jqs(1:nq)**2)
    exx = 0.0_dp
    dj = 0.0_dp
    allocate(c(nq))
    c = jqs(1:nq)
    call dtrsv('L', 'T', 'N', nq, tb(1)%L, nq, c, 1)
    cvec = 0.0_dp
    do p = 1, naux
       if (sq_idx(p,1) > 0) cvec(p) = sq_coef(p,1)*c(sq_idx(p,1))
    enddo
    deallocate(c)
    if (.not. wantd) return

    allocate(jz(nq))
    jz = 0.0_dp
    do h = 1, sym_nop
       oh = xs(h)%nc + xs(h)%no
       do g = 1, sym_nop
          og = xs(g)%nc + xs(g)%no
          GG = sym_prod(g,h)
          nq = tb(GG)%nq
          if (og == 0 .or. oh == 0 .or. nq == 0) cycle
          allocate(Zt(og,nq,oh), wb(g,h)%W(og,oh,nq))
          call dgemm('T', 'N', og, nq*oh, so_n(g), 1.0_dp, xs(g)%X, size(xs(g)%X,1), Yb(yoff(g,h)+1), so_n(g), &
               0.0_dp, Zt, og)
          do q = 1, nq
             acc = 0.0_dp
             do k = 1, oh
                do i = 1, og
                   w = 1.0_dp
                   if (i <= xs(g)%nc .and. k <= xs(h)%nc) w = 2.0_dp
                   wb(g,h)%W(i,k,q) = Zt(i,q,k)
                   acc = acc + w*Zt(i,q,k)**2
                enddo
             enddo
             exx = exx + acc
             if (g == h) then
                do i = 1, og
                   w = 1.0_dp
                   if (i <= xs(g)%nc) w = 2.0_dp
                   jz(q) = jz(q) + w*Zt(i,q,i)
                enddo
             endif
          enddo
          deallocate(Zt)
          call dtrsm('R', 'L', 'N', 'N', og*oh, nq, 1.0_dp, tb(GG)%L, nq, wb(g,h)%W, og*oh)
       enddo
    enddo
    if (tb(1)%nq > 0) dj = maxval(abs(jz - jqs(1:tb(1)%nq)))
    deallocate(jz)

    !$omp parallel do private(p, g, h, GG, s, i, k, og, oh) schedule(static)
    do p = 1, naux
       d(:,:,p) = 0.0_dp
       do h = 1, sym_nop
          oh = xs(h)%nc + xs(h)%no
          do g = 1, sym_nop
             if (.not. allocated(wb(g,h)%W)) cycle
             s = sq_idx(p,sym_prod(g,h))
             if (s == 0) cycle
             og = xs(g)%nc + xs(g)%no
             do k = 1, oh
                do i = 1, og
                   d(xs(g)%col(i),xs(h)%col(k),p) = sq_coef(p,sym_prod(g,h))*wb(g,h)%W(i,k,s)
                enddo
             enddo
          enddo
       enddo
    enddo
    !$omp end parallel do

  end subroutine dfs_fitted

!######################################################################
! dfs_mo: the tensor in the basis of the orbitals C(nao,nmo), which have
! to belong to one irrep each.
!   irr(nmo)     irreps of the orbitals (1, 2, ...)
!   nm(8)        orbitals per irrep; within an irrep they keep the order
!                of C
!   np, nq, off  per irrep G of the aux functions: pairs, aux functions
!                and offsets of the blocks (g,h), as in tb(G)
!   M            the arrays (np(G),nq(G)) one after the other (fill)
! One task per column Q: both products stay in the cache of a thread.
! ierr 1: no tensor or another number of AOs; 2: an orbital mixes irreps
!######################################################################
  subroutine dfs_mo(nao, nmo, C, fill, irr, nm, np, nq, off, M, ierr)

    integer(is), intent(in)  :: nao, nmo
    real(dp), intent(in)     :: C(nao,nmo)
    logical, intent(in)      :: fill
    integer(is), intent(out) :: irr(nmo), nm(8), np(8), nq(8), off(8,8,8), ierr
    real(dp), intent(inout)  :: M(*)

    type xblock_t
       real(dp), allocatable :: X(:,:)             ! (so_n(g), nm(g))
    end type xblock_t
    type(xblock_t) :: xm(8)
    real(dp), allocatable :: Cs(:,:), W(:)
    integer(is) :: so0(8), k(8), g, h, GG, j, l, q, ng, nh, ie, nwx
    integer(ib) :: m0(8), o
    real(dp)    :: r(8), tot

    irr = 0; nm = 0; np = 0; nq = 0; off = -1
    ierr = 1
    if (.not. dfs_ready .or. nao /= sym_nfn .or. nmo < 1) return
    ierr = 0

    ! coefficients in the SO basis; the irrep of every orbital
    so0 = 0
    do g = 2, sym_nop
       so0(g) = so0(g-1) + so_n(g-1)
    enddo
    allocate(Cs(nao,nmo))
    !$omp parallel do private(j, g, l, r, tot) schedule(static) reduction(max:ierr)
    do j = 1, nmo
       r = 0.0_dp
       Cs(:,j) = 0.0_dp
       do g = 1, sym_nop
          do l = 1, nao
             if (so_idx(l,g) > 0) Cs(so0(g)+so_idx(l,g),j) = Cs(so0(g)+so_idx(l,g),j) + so_coef(l,g)*C(l,j)
          enddo
          r(g) = sum(Cs(so0(g)+1:so0(g)+so_n(g),j)**2)
       enddo
       irr(j) = maxloc(r(1:sym_nop), 1)
       tot = sum(r)
       r(irr(j)) = 0.0_dp
       if (.not. sqrt(sum(r)) <= pure_tol*sqrt(tot)) ierr = 2
    enddo
    !$omp end parallel do
    if (ierr /= 0) return

    do g = 1, sym_nop
       nm(g) = count(irr == g)
       allocate(xm(g)%X(max(so_n(g),1),max(nm(g),1)))
    enddo
    k = 0
    do j = 1, nmo
       g = irr(j)
       k(g) = k(g) + 1
       xm(g)%X(1:so_n(g),k(g)) = Cs(so0(g)+1:so0(g)+so_n(g),j)
    enddo
    deallocate(Cs)
    o = 0
    m0 = 0
    do GG = 1, sym_nop
       nq(GG) = tb(GG)%nq
       call sym_so_layout(sym_code, GG-1, nm, off(1,1,GG), np(GG), ie)
       if (ie /= 0) call sym_abort('sym_so_layout', ie)
       m0(GG) = o
       o = o + int(np(GG),ib)*int(nq(GG),ib)
    enddo
    if (.not. fill) return

    nwx = max(1, maxval(so_n(1:sym_nop))*maxval(nm))
    !$omp parallel private(l, GG, q, g, h, ng, nh, o, W)
    call blas_sequential()
    allocate(W(nwx))
    !$omp do schedule(dynamic,2)
    do l = 1, dfs_naux
       GG = tk_g(l)
       q = tk_q(l)
       do h = 1, sym_nop
          g = sym_prod(h,GG)
          if (g < h) cycle
          ng = so_n(g); nh = so_n(h)
          if (nm(g) == 0 .or. nm(h) == 0) cycle
          o = m0(GG) + int(q-1,ib)*np(GG) + off(g,h,GG) + 1
          call dgemm('N', 'N', ng, nm(h), nh, 1.0_dp, tb(GG)%B(tb(GG)%off(g,h)+1,q), ng, xm(h)%X, &
               size(xm(h)%X,1), 0.0_dp, W, ng)
          call dgemm('T', 'N', nm(g), nm(h), ng, 1.0_dp, xm(g)%X, size(xm(g)%X,1), W, ng, 0.0_dp, &
               M(o), nm(g))
       enddo
    enddo
    !$omp end do
    deallocate(W)
    call blas_restore()
    !$omp end parallel

  end subroutine dfs_mo

end module scf_df_sym
