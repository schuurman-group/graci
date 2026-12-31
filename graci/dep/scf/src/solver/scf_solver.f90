!**********************************************************************
! scf_solver: the SCF iterations (ROKS/ROHF and RKS/RHF)
!   - all matrices are block diagonal in the basis of the
!     symmetry-adapted functions (scf_blocks; one block for C1): products,
!     S-orthonormal bases and diagonalisations per irrep, orbitals
!     irrep-pure by construction. The orbitals are kept block by block
!     and, within a block, in the order of the diagonalisation; perm(i) is
!     the place there of the orbital with the i-th lowest eigenvalue, and
!     the occupation rules work on lists in this order
!   - CDIIS on the Roothaan (ROKS) or Fock (RKS) matrix, error
!     X^T (F D S - S D F) X in the orthonormal basis, D = D_a + D_b
!   - occupations: PySCF's ROHF rule (closed: the nb lowest Roothaan
!     eigenvalues; open: the nopen lowest alpha energies among the rest)
!     while the occupation pattern settles (exact Fock builds), then the
!     open orbitals followed by maximum overlap and the cheaper shortcut
!     build; the rule is checked exactly at convergence
!   - convergence: |dE| < conv_tol and |g| < conv_tol_grad (PySCF's
!     orbital gradient); final step: exact build at the final orbitals,
!     canonicalisation within (irrep x closed/open/virtual) blocks, PySCF's
!     ordering (C1: ascending eigenvalue; symmetry: closed | open |
!     virtual, each sorted by the eigenvalue rounded to 1e-9)
!   - the density has to be totally symmetric (also for the skeleton grid
!     and the DF tensor in the SO basis, scf_sym). The orbitals of the
!     iterations are irrep-pure by construction; the start density is
!     projected onto the point group and factored irrep by irrep
!     (symmetric_start)
!**********************************************************************
module scf_solver

  use scf_constants
  use scf_io
  use scf_df
  use scf_grid
  use scf_fock
  use scf_sym
  use scf_blocks

  implicit none

  ! S-orthonormal bases of the blocks
  real(dp), allocatable    :: Xorth(:)

  ! options (set before scf_iterate)
  real(dp)    :: conv_tol = 1.0e-8_dp, conv_tol_grad = 1.0e-4_dp, level_shift = 0.0_dp
  integer(is) :: max_cycle = 50, diis_space = 14, diis_start = 1, exact_until = 3

  ! a start density counts as totally symmetric (nothing to report) if no
  ! element differs from its projection by more than this. PySCF's guess
  ! densities are symmetric to 1e-10 - 1e-9 only in diffuse bases
  ! (ill-conditioned overlap)
  real(dp), parameter :: start_tol = 1.0e-8_dp

  ! results
  logical     :: converged = .false., occ_rule_ok = .true.
  integer(is) :: ncycle = 0, nshort = 0
  real(dp)    :: g_final = 0.0_dp, de_final = 0.0_dp, time_diag = 0.0_dp, time_total = 0.0_dp

  external :: dsyevd, dgesv

contains

!######################################################################
! solver_layout: layout of the blocks for an SCF (blk_select), h and S in
! it, and the S-orthonormal bases of the blocks. ierr 1: no
! symmetry-adapted functions, 2: not orthonormal, 3: S not positive
! definite, 4: skeleton grid or DF tensor in the SO basis, but one block
! of AOs
!######################################################################
  subroutine solver_layout(ierr)

    integer(is), intent(out) :: ierr
    real(dp), allocatable    :: w(:)
    integer(is) :: i, n, o, j

    call blk_select(ierr)
    if (ierr /= 0) return
    if (bk_kind == 1 .and. (gskel .or. dfs_ready)) then
       ierr = 4
       return
    endif
    call fock_layout()
    if (allocated(Xorth)) deallocate(Xorth)
    allocate(Xorth(bk_tot))
    Xorth = Sb
    do i = 1, bk_num
       n = bk_n(i)
       if (n == 0) cycle
       o = bk_o(i)
       allocate(w(n))
       call eigh(n, Xorth(o+1), w, ierr)
       if (ierr /= 0 .or. minval(w) <= 0.0_dp) then
          ierr = 3
          return
       endif
       do j = 1, n
          Xorth(o+(j-1)*n+1:o+j*n) = Xorth(o+(j-1)*n+1:o+j*n)/sqrt(w(j))
       enddo
       deallocate(w)
    enddo

  end subroutine solver_layout

  subroutine solver_free()
    if (allocated(Xorth)) deallocate(Xorth)
    call blk_free()
  end subroutine solver_free

!######################################################################
! symmetric_start: start factor for the blocks. Without symmetry it is
! X0. With irreps, the densities of the two parts of X0 = [closed (kb0
! columns) | open] (RKS: one part, kb0 = ka0) are projected onto the
! totally symmetric irrep and factored block by block (columns v sqrt(n)
! for the eigenvalues n > 1e-10 of the blocks); the electron numbers do
! not change (S is totally symmetric). dev: largest deviation of a part
! from its projection, nfix: number of parts that differ (start_tol).
! Result: ksa columns, the first ksb closed, in the AO basis (X) and
! over the functions of the blocks (Y, column k in block ic(k))
!######################################################################
  subroutine symmetric_start(nao, ka0, kb0, X0, X, Y, ic, ksa, ksb, nfix, dev)

    integer(is), intent(in)               :: nao, ka0, kb0
    real(dp), intent(in)                  :: X0(nao,ka0)
    real(dp), allocatable, intent(out)    :: X(:,:), Y(:,:)
    integer(is), allocatable, intent(out) :: ic(:)
    integer(is), intent(out)              :: ksa, ksb, nfix
    real(dp), intent(out)                 :: dev

    real(dp), allocatable    :: D(:,:), P(:,:), Db(:), Yt(:,:), ev(:)
    integer(is), allocatable :: it(:)
    integer(is) :: part, off, kn, m, i, j, n, o, ierr
    real(dp)    :: t0, d1

    nfix = 0
    dev = 0.0_dp
    if (bk_kind == 1) then
       ksa = ka0
       ksb = kb0
       allocate(X(nao,ka0), Y(nao,ka0), ic(ka0))
       X = X0
       Y = X0
       ic = 1
       return
    endif
    t0 = wall_time()
    allocate(D(nao,nao), P(nao,nao), Db(bk_tot), Yt(nao,2*nao), it(2*nao), ev(nao))
    m = 0
    ksb = 0
    do part = 1, 2
       off = merge(0, kb0, part == 1)
       kn  = merge(kb0, ka0 - kb0, part == 1)
       if (kn > 0) then
          call dsyrk('U', 'N', nao, kn, 1.0_dp, X0(1,off+1), nao, 0.0_dp, D, nao)
          call fill_lower(nao, D)
          call blk_from_ao(nao, D, Db)
          call blk_to_ao(nao, Db, P)
          d1 = maxval(abs(D - P))
          dev = max(dev, d1)
          if (d1 > start_tol) nfix = nfix + 1
          do i = 1, bk_num
             n = bk_n(i)
             if (n == 0) cycle
             o = bk_o(i)
             call eigh(n, Db(o+1), ev, ierr)
             do j = n, 1, -1
                if (ev(j) <= 1.0e-10_dp) exit
                m = m + 1
                Yt(:,m) = 0.0_dp
                Yt(bk_f(i)+1:bk_f(i)+n,m) = Db(o+(j-1)*n+1:o+j*n)*sqrt(ev(j))
                it(m) = i
             enddo
          enddo
       endif
       if (part == 1) ksb = m
    enddo
    ksa = m
    allocate(X(nao,ksa), Y(nao,ksa), ic(ksa))
    Y = Yt(:,1:ksa)
    ic = it(1:ksa)
    call blk_cols_ao(nao, ksa, ic, Y, X)
    deallocate(D, P, Db, Yt, it, ev)
    time_sym = time_sym + wall_time() - t0

  end subroutine symmetric_start

!######################################################################
! eigh: symmetric eigenproblem in place (eigenvectors in A)
!######################################################################
  subroutine eigh(n, A, w, ierr)
    integer(is), intent(in)  :: n
    real(dp), intent(inout)  :: A(n,n)
    real(dp), intent(out)    :: w(n)
    integer(is), intent(out) :: ierr
    real(dp), allocatable    :: work(:)
    integer(is), allocatable :: iwork(:)
    integer(is) :: lwork, liwork
    real(dp)    :: wq(1)
    integer(is) :: iq(1)
    call dsyevd('V', 'U', n, A, n, w, wq, -1, iq, -1, ierr)
    lwork = int(wq(1)); liwork = iq(1)
    allocate(work(lwork), iwork(liwork))
    call dsyevd('V', 'U', n, A, n, w, work, lwork, iwork, liwork, ierr)
    deallocate(work, iwork)
  end subroutine eigh

!######################################################################
! diag_irrep: eigenpairs of F, block by block (ascending in a block), and
! the order perm of all eigenvalues (stable)
!######################################################################
  subroutine diag_irrep(nao, F, e, C, perm)

    integer(is), intent(in)  :: nao
    real(dp), intent(in)     :: F(bk_tot)
    real(dp), intent(out)    :: e(nao), C(bk_tot)
    integer(is), intent(out) :: perm(nao)

    real(dp), allocatable :: T(:), Fp(:)
    integer(is) :: i, ierr
    real(dp) :: t0

    t0 = wall_time()
    allocate(T(bk_tot), Fp(bk_tot))
    call blk_mul('N', 'N', 1.0_dp, F, Xorth, 0.0_dp, T)
    call blk_mul('T', 'N', 1.0_dp, Xorth, T, 0.0_dp, Fp)
    do i = 1, bk_num
       if (bk_n(i) > 0) call eigh(bk_n(i), Fp(bk_o(i)+1), e(bk_f(i)+1), ierr)
    enddo
    call blk_mul('N', 'N', 1.0_dp, Xorth, Fp, 0.0_dp, C)
    call stable_sort(nao, e, perm)
    deallocate(T, Fp)
    time_diag = time_diag + wall_time() - t0

  end subroutine diag_irrep

!######################################################################
! stable_sort: perm such that key(perm) is ascending, equal keys kept in
! their original order (merge sort)
!######################################################################
  subroutine stable_sort(n, key, perm)
    integer(is), intent(in)  :: n
    real(dp), intent(in)     :: key(n)
    integer(is), intent(out) :: perm(n)
    integer(is), allocatable :: tmp(:)
    integer(is) :: width, lo, mid, hi, i, j, k
    allocate(tmp(n))
    do i = 1, n
       perm(i) = i
    enddo
    width = 1
    do while (width < n)
       lo = 1
       do while (lo <= n)
          mid = min(lo + width - 1, n)
          hi  = min(lo + 2*width - 1, n)
          i = lo; j = mid + 1; k = lo
          do while (i <= mid .and. j <= hi)
             if (key(perm(j)) < key(perm(i))) then
                tmp(k) = perm(j); j = j + 1
             else
                tmp(k) = perm(i); i = i + 1
             endif
             k = k + 1
          enddo
          do while (i <= mid)
             tmp(k) = perm(i); i = i + 1; k = k + 1
          enddo
          do while (j <= hi)
             tmp(k) = perm(j); j = j + 1; k = k + 1
          enddo
          lo = lo + 2*width
       enddo
       perm = tmp
       width = 2*width
    enddo
    deallocate(tmp)
  end subroutine stable_sort

!######################################################################
! DIIS: store (F, err) and return the extrapolated matrix
!######################################################################
  subroutine diis_step(F, D, hist_F, hist_e, nh, Fx)

    real(dp), intent(in)       :: F(bk_tot), D(bk_tot)
    real(dp), intent(inout)    :: hist_F(bk_tot,*), hist_e(bk_tot,*)
    integer(is), intent(inout) :: nh
    real(dp), intent(out)      :: Fx(bk_tot)

    real(dp), allocatable    :: T1(:), T2(:), Bm(:,:), c(:), Bv(:,:), w(:), g(:)
    integer(is), allocatable :: ipiv(:)
    integer(is) :: i, k, n, info

    allocate(T1(bk_tot), T2(bk_tot))
    ! err = X^T (F D S - S D F) X
    call blk_mul('N', 'N', 1.0_dp, F, D, 0.0_dp, T1)
    call blk_mul('N', 'N', 1.0_dp, T1, Sb, 0.0_dp, T2)
    call blk_transpose(T2, T1)
    T1 = T2 - T1
    call blk_mul('N', 'N', 1.0_dp, T1, Xorth, 0.0_dp, T2)
    if (nh == diis_space) then
       do i = 1, nh - 1
          hist_F(:,i) = hist_F(:,i+1)
          hist_e(:,i) = hist_e(:,i+1)
       enddo
       nh = nh - 1
    endif
    nh = nh + 1
    hist_F(:,nh) = F
    call blk_mul('T', 'N', 1.0_dp, Xorth, T2, 0.0_dp, hist_e(1,nh))
    n = nh
    allocate(Bm(n+1,n+1), c(n+1), ipiv(n+1))
    Bm = 0.0_dp
    Bm(1,2:n+1) = 1.0_dp
    Bm(2:n+1,1) = 1.0_dp
    do i = 1, n
       do k = 1, i
          Bm(i+1,k+1) = sum(hist_e(:,i)*hist_e(:,k))
          Bm(k+1,i+1) = Bm(i+1,k+1)
       enddo
    enddo
    ! PySCF's rule: solve, or the pseudo-inverse without the eigenvalues
    ! below 1e-14 in magnitude
    allocate(Bv(n+1,n+1), w(n+1), g(n+1))
    Bv = Bm
    call eigh(n+1, Bv, w, info)
    g = 0.0_dp
    g(1) = 1.0_dp
    if (any(abs(w) < 1.0e-14_dp) .or. info /= 0) then
       c = 0.0_dp
       do i = 1, n+1
          if (abs(w(i)) > 1.0e-14_dp) c = c + Bv(:,i)*(Bv(1,i)/w(i))
       enddo
    else
       c = g
       call dgesv(n+1, 1, Bm, n+1, ipiv, c, n+1, info)
    endif
    deallocate(Bv, w, g)
    Fx = 0.0_dp
    do i = 1, n
       Fx = Fx + c(i+1)*hist_F(:,i)
    enddo
    deallocate(T1, T2, Bm, c, ipiv)

  end subroutine diis_step

!######################################################################
! rohf_occupations: PySCF's rule; ea = alpha energies of the orbitals
!######################################################################
  subroutine rohf_occupations(nao, na, nb, e, ea, occ)
    integer(is), intent(in) :: nao, na, nb
    real(dp), intent(in)    :: e(nao), ea(nao)
    real(dp), intent(out)   :: occ(nao)
    integer(is), allocatable :: order(:), rest(:), o2(:)
    real(dp), allocatable    :: er(:)
    integer(is) :: i, nr
    allocate(order(nao), rest(nao), o2(nao), er(nao))
    call stable_sort(nao, e, order)
    occ = 0.0_dp
    do i = 1, nb
       occ(order(i)) = 2.0_dp
    enddo
    nr = nao - nb
    do i = 1, nr
       rest(i) = order(nb+i)
       er(i) = ea(rest(i))
    enddo
    call stable_sort(nr, er(1:nr), o2(1:nr))
    do i = 1, na - nb
       occ(rest(o2(i))) = 1.0_dp
    enddo
    deallocate(order, rest, o2, er)
  end subroutine rohf_occupations

!######################################################################
! occupied: the occupied orbitals [closed | open], each part in the order
! of the eigenvalues, over the functions of the blocks (Y, block ic) and
! in the AO basis (X); pos: their places among the orbitals. occ: the
! occupations in the order perm
!######################################################################
  subroutine occupied(nao, C, perm, occ, nc, pos, ic, Y, X)

    integer(is), intent(in)  :: nao, perm(nao), nc
    real(dp), intent(in)     :: C(bk_tot), occ(nao)
    integer(is), intent(out) :: pos(nc), ic(nc)
    real(dp), intent(out)    :: Y(nao,nc), X(nao,nc)
    integer(is) :: i, k, cls

    k = 0
    do cls = 2, 1, -1
       do i = 1, nao
          if (abs(occ(i) - real(cls,dp)) < 1.0e-6_dp .and. k < nc) then
             k = k + 1
             pos(k) = perm(i)
          endif
       enddo
    enddo
    call columns(nao, C, k, pos, ic, Y)
    call blk_cols_ao(nao, k, ic, Y, X)

  end subroutine occupied

!######################################################################
! columns: the orbitals pos(1:nc) as columns over all functions
!######################################################################
  subroutine columns(nao, C, nc, pos, ic, Y)
    integer(is), intent(in)  :: nao, nc, pos(nc)
    real(dp), intent(in)     :: C(bk_tot)
    integer(is), intent(out) :: ic(nc)
    real(dp), intent(out)    :: Y(nao,nc)
    integer(is) :: k, i, n, o
    do k = 1, nc
       i = bk_of(pos(k))
       n = bk_n(i)
       o = bk_o(i) + (pos(k) - bk_f(i) - 1)*n
       ic(k) = i
       Y(:,k) = 0.0_dp
       Y(bk_f(i)+1:bk_f(i)+n,k) = C(o+1:o+n)
    enddo
  end subroutine columns

!######################################################################
! expectation: ea(i) = <c|F|c> for the orbitals c in the order perm
!######################################################################
  subroutine expectation(nao, F, C, perm, ea)
    integer(is), intent(in) :: nao, perm(nao)
    real(dp), intent(in)    :: F(bk_tot), C(bk_tot)
    real(dp), intent(out)   :: ea(nao)
    real(dp), allocatable   :: T(:)
    integer(is) :: i, b, n, o
    allocate(T(bk_tot))
    call blk_mul('N', 'N', 1.0_dp, F, C, 0.0_dp, T)
    do i = 1, nao
       b = bk_of(perm(i))
       n = bk_n(b)
       o = bk_o(b) + (perm(i) - bk_f(b) - 1)*n
       ea(i) = dot_product(C(o+1:o+n), T(o+1:o+n))
    enddo
    deallocate(T)
  end subroutine expectation

!######################################################################
! scf_iterate_roks: the ROKS/ROHF SCF from the start factor of
! symmetric_start (ka0 columns, the first kb0 closed: alpha density of all
! columns, beta density of the closed ones); outputs C, mo_energy,
! mo_occ, mo_irrep (ordered), Fa, Fb (AO basis), E
!######################################################################
  subroutine scf_iterate_roks(nao, na, nb, ka0, kb0, X0, Y0, ic0, C, e, occ, irr, Fa, Fb, Etot)

    integer(is), intent(in)  :: nao, na, nb, ka0, kb0, ic0(ka0)
    real(dp), intent(in)     :: X0(nao,ka0), Y0(nao,ka0)
    real(dp), intent(out)    :: C(nao,nao), e(nao), occ(nao), Fa(nao,nao), Fb(nao,nao), Etot
    integer(is), intent(out) :: irr(nao)

    ! blocks: Fab, Fbb, Fc, Da, Db, R, Rx, D, T, Cb (orbitals), fcmo; in the
    ! order of the blocks: en, ob, ib; in the order perm: es, ea, occ, occn, irr
    real(dp), allocatable    :: X(:,:), Y(:,:), dCO(:,:), dmo(:,:), SCo(:,:)
    real(dp), allocatable    :: Fab(:), Fbb(:), Fc(:), Da(:), Db(:), R(:), Rx(:), D(:), T(:), Cb(:), fcmo(:)
    real(dp), allocatable    :: hF(:,:), he(:,:), en(:), es(:), ea(:), occn(:), ob(:), sc(:)
    integer(is), allocatable :: ic(:), pos(:), perm(:), ib(:), pat(:), patl(:), order(:), rest(:), o2(:)
    real(dp)    :: E_last, dE, gn, t0
    integer(is) :: cyc, nh, i, k, no, stable, nr, attempt, b, n
    logical     :: exact, have_orb, last_exact

    t0 = wall_time()
    no = na - nb
    ! dCO: the start factor may hold more open columns than na - nb
    allocate(X(nao,na), Y(nao,na), ic(na), pos(na), dCO(nao,max(no,ka0-kb0,1)), dmo(nao,max(no,1)), &
         SCo(nao,max(no,1)), Fab(bk_tot), Fbb(bk_tot), Fc(bk_tot), Da(bk_tot), Db(bk_tot), R(bk_tot), &
         Rx(bk_tot), D(bk_tot), T(bk_tot), Cb(bk_tot), fcmo(bk_tot), hF(bk_tot,diis_space), &
         he(bk_tot,diis_space), en(nao), es(nao), ea(nao), occn(nao), ob(nao), sc(nao), perm(nao), ib(nao), &
         pat(2*max(no,1)), patl(2*max(no,1)), order(nao), rest(nao), o2(nao))
    ib = bk_id(bk_of)

    ! first Fock build from the start factor (exact)
    call build_roks(nao, ka0, kb0, X0, Y0, ic0, 0, Etot, Fab, Fbb, Fc, dCO, Da, Db)
    call roothaan_ao(Fab, Fbb, Da, Db, R)
    E_last = Etot
    dE = 0.0_dp
    last_exact = .true.
    nh = 0
    exact = .true.
    stable = 0
    patl = -1
    have_orb = .false.
    converged = .false.
    nshort = 0
    ncycle = 0
    occ = 0.0_dp

    do attempt = 1, 2
       do cyc = ncycle + 1, max_cycle
          ncycle = cyc
          D = Da + Db
          if (cyc >= diis_start) then
             call diis_step(R, D, hF, he, nh, Rx)
          else
             Rx = R
          endif
          if (level_shift > 0.0_dp) then
             ! PySCF's level shift with D/2: virtual by s, open by s/2
             call blk_mul('N', 'N', 1.0_dp, Sb, D, 0.0_dp, T)
             call blk_mul('N', 'N', -0.5_dp*level_shift, T, Sb, 1.0_dp, Rx)
             Rx = Rx + level_shift*Sb
          endif
          call diag_irrep(nao, Rx, en, Cb, perm)
          es = en(perm)
          irr = ib(perm)
          ! occupations
          if (exact .or. .not. have_orb) then
             call expectation(nao, Fab, Cb, perm, ea)
             call rohf_occupations(nao, na, nb, es, ea, occn)
          else
             ! closed: the nb lowest eigenvalues; open: largest overlap with the previous open orbitals
             call stable_sort(nao, es, order)
             occn = 0.0_dp
             do i = 1, nb
                occn(order(i)) = 2.0_dp
             enddo
             nr = nao - nb
             do i = 1, nr
                rest(i) = order(nb+i)
                call columns(nao, Cb, 1, perm(rest(i)), ic, ea)
                sc(i) = 0.0_dp
                b = bk_f(ic(1))
                n = bk_n(ic(1))
                do k = 1, no
                   sc(i) = sc(i) - dot_product(SCo(b+1:b+n,k), ea(b+1:b+n))**2
                enddo
             enddo
             call stable_sort(nr, sc, o2)
             do i = 1, no
                occn(rest(o2(i))) = 1.0_dp
             enddo
          endif
          ! pattern of the open orbitals (index and irrep)
          k = 0
          do i = 1, nao
             if (abs(occn(i) - 1.0_dp) < 1.0e-6_dp) then
                k = k + 1
                pat(k) = i
                pat(no+k) = irr(i)
             endif
          enddo
          if (all(pat(1:2*no) == patl(1:2*no))) then
             stable = stable + 1
          else
             stable = 0
          endif
          patl = pat
          occ = occn
          ob(perm) = occ
          have_orb = .true.
          if (exact .and. stable >= exact_until) exact = .false.
          ! factor [closed | open] and S C_O
          call occupied(nao, Cb, perm, occ, na, pos, ic, Y, X)
          do k = 1, no
             i = ic(nb+k)
             SCo(:,k) = 0.0_dp
             call dgemm('N', 'N', bk_n(i), 1, bk_n(i), 1.0_dp, Sb(bk_o(i)+1), bk_n(i), Y(bk_f(i)+1,nb+k), nao, &
                  0.0_dp, SCo(bk_f(i)+1,k), nao)
          enddo
          if (exact) then
             call build_roks(nao, na, nb, X, Y, ic, 0, Etot, Fab, Fbb, Fc, dCO, Da, Db)
             call roothaan_ao(Fab, Fbb, Da, Db, R)
             gn = gnorm_roks_exact(nao, Cb, ob, ib, Fab, Fbb)
          else
             call build_roks(nao, na, nb, X, Y, ic, 1, Etot, Fab, Fbb, Fc, dCO, Da, Db)
             call roothaan_short(nao, Cb, ob, no, pos(nb+1), Fc, dCO, R, fcmo, dmo)
             gn = gnorm_roks_short(nao, ob, ib, no, pos(nb+1), fcmo, dmo)
             nshort = nshort + 1
          endif
          last_exact = exact
          dE = Etot - E_last
          E_last = Etot
          if (verbose) then
             write(6,'(2x,a,i4,a,f20.12,a,es10.2,a,es10.2,2x,a)') 'cycle ', cyc, '  E = ', Etot, '  dE = ', dE, &
                  '  |g| = ', gn, merge('exact   ', 'shortcut', exact)
             flush(6)
          endif
          if (abs(dE) < conv_tol .and. gn < conv_tol_grad) then
             converged = .true.
             exit
          endif
       enddo

       ! final step: exact build (unless the last cycle made one),
       ! canonicalisation, occupation check
       if (.not. last_exact) then
          call build_roks(nao, na, nb, X, Y, ic, 0, Etot, Fab, Fbb, Fc, dCO, Da, Db)
          call roothaan_ao(Fab, Fbb, Da, Db, R)
          last_exact = .true.
       endif
       call canonicalise(nao, Cb, ob, R, en)
       es = en(perm)
       call expectation(nao, Fab, Cb, perm, ea)
       call rohf_occupations(nao, na, nb, es, ea, occn)
       occ_rule_ok = all(abs(occn - occ) < 1.0e-6_dp)
       if (occ_rule_ok .or. .not. converged .or. ncycle >= max_cycle) exit
       ! the rule picks other orbitals: continue with exact builds
       exact = .true.
       stable = 0
       converged = .false.
    enddo

    g_final = gnorm_roks_exact(nao, Cb, ob, ib, Fab, Fbb)
    de_final = dE
    call blk_to_ao(nao, Fab, Fa)
    call blk_to_ao(nao, Fbb, Fb)
    deallocate(X, Y, ic, pos, dCO, dmo, SCo, Fab, Fbb, Fc, Da, Db, R, Rx, D, T, fcmo, hF, he, ea, occn, ob, &
         sc, ib, pat, patl, order, rest, o2, en)
    e = es
    call orbitals_ao(nao, Cb, perm, C)
    call order_orbitals(nao, C, e, occ, irr)
    deallocate(Cb, es, perm)
    time_total = time_total + wall_time() - t0

  end subroutine scf_iterate_roks

!######################################################################
! scf_iterate_rks: closed-shell SCF from the start factor (D = 2 X0 X0^T)
!######################################################################
  subroutine scf_iterate_rks(nao, nocc, k0, X0, Y0, ic0, C, e, occ, irr, F, Etot)

    integer(is), intent(in)  :: nao, nocc, k0, ic0(k0)
    real(dp), intent(in)     :: X0(nao,k0), Y0(nao,k0)
    real(dp), intent(out)    :: C(nao,nao), e(nao), occ(nao), F(nao,nao), Etot
    integer(is), intent(out) :: irr(nao)

    real(dp), allocatable    :: X(:,:), Y(:,:), Fo(:), D(:), Fx(:), Cb(:), hF(:,:), he(:,:), en(:), ob(:)
    integer(is), allocatable :: ic(:), pos(:), perm(:), ib(:)
    real(dp)    :: E_last, dE, gn, t0
    integer(is) :: cyc, nh, i

    t0 = wall_time()
    allocate(X(nao,nocc), Y(nao,nocc), ic(nocc), pos(nocc), Fo(bk_tot), D(bk_tot), Fx(bk_tot), Cb(bk_tot), &
         hF(bk_tot,diis_space), he(bk_tot,diis_space), en(nao), ob(nao), perm(nao), ib(nao))
    ib = bk_id(bk_of)
    call build_rks(nao, k0, X0, Y0, ic0, Etot, Fo, D)
    E_last = Etot
    dE = 0.0_dp
    nh = 0
    converged = .false.
    ncycle = 0
    nshort = 0
    do cyc = 1, max_cycle
       ncycle = cyc
       if (cyc >= diis_start) then
          call diis_step(Fo, D, hF, he, nh, Fx)
       else
          Fx = Fo
       endif
       ! the nocc lowest eigenvalues are occupied
       call diag_irrep(nao, Fx, en, Cb, perm)
       occ = 0.0_dp
       do i = 1, nocc
          occ(i) = 2.0_dp
       enddo
       ob(perm) = occ
       call occupied(nao, Cb, perm, occ, nocc, pos, ic, Y, X)
       call build_rks(nao, nocc, X, Y, ic, Etot, Fo, D)
       gn = gnorm_rks(nao, Cb, ob, ib, Fo)
       dE = Etot - E_last
       E_last = Etot
       if (verbose) then
          write(6,'(2x,a,i4,a,f20.12,a,es10.2,a,es10.2)') 'cycle ', cyc, '  E = ', Etot, '  dE = ', dE, '  |g| = ', gn
          flush(6)
       endif
       if (abs(dE) < conv_tol .and. gn < conv_tol_grad) then
          converged = .true.
          exit
       endif
    enddo
    call canonicalise(nao, Cb, ob, Fo, en)
    g_final = gnorm_rks(nao, Cb, ob, ib, Fo)
    de_final = dE
    occ_rule_ok = .true.
    call blk_to_ao(nao, Fo, F)
    e = en(perm)
    irr = ib(perm)
    deallocate(X, Y, ic, pos, Fo, D, Fx, hF, he, en, ob, ib)
    call orbitals_ao(nao, Cb, perm, C)
    call order_orbitals(nao, C, e, occ, irr)
    deallocate(Cb, perm)
    time_total = time_total + wall_time() - t0

  end subroutine scf_iterate_rks

!######################################################################
! orbitals_ao: all orbitals in the AO basis, in the order perm
!######################################################################
  subroutine orbitals_ao(nao, Cb, perm, C)
    integer(is), intent(in)  :: nao, perm(nao)
    real(dp), intent(in)     :: Cb(bk_tot)
    real(dp), intent(out)    :: C(nao,nao)
    real(dp), allocatable    :: Y(:,:)
    integer(is), allocatable :: ic(:)
    allocate(Y(nao,nao), ic(nao))
    call columns(nao, Cb, nao, perm, ic, Y)
    call blk_cols_ao(nao, nao, ic, Y, C)
    deallocate(Y, ic)
  end subroutine orbitals_ao

!######################################################################
! canonicalise: diagonalise R within the (irrep x occupation class)
! blocks of the orbitals C with the occupations occ (order of the
! blocks); e = eigenvalues
!######################################################################
  subroutine canonicalise(nao, C, occ, R, e)

    integer(is), intent(in) :: nao
    real(dp), intent(inout) :: C(bk_tot)
    real(dp), intent(in)    :: occ(nao), R(bk_tot)
    real(dp), intent(out)   :: e(nao)

    real(dp), allocatable    :: Cc(:,:), T(:,:), Rb(:,:), w(:)
    integer(is), allocatable :: idx(:)
    integer(is) :: cls, i, j, n, m, o, ierr

    allocate(idx(nao))
    e = 0.0_dp
    do i = 1, bk_num
       m = bk_n(i)
       o = bk_o(i)
       do cls = 0, 2
          n = 0
          do j = 1, m
             if (abs(occ(bk_f(i)+j) - real(cls,dp)) < 1.0e-6_dp) then
                n = n + 1
                idx(n) = j
             endif
          enddo
          if (n == 0) cycle
          allocate(Cc(m,n), T(m,n), Rb(n,n), w(n))
          do j = 1, n
             Cc(:,j) = C(o+(idx(j)-1)*m+1:o+idx(j)*m)
          enddo
          call dgemm('N', 'N', m, n, m, 1.0_dp, R(o+1), m, Cc, m, 0.0_dp, T, m)
          call dgemm('T', 'N', n, n, m, 1.0_dp, Cc, m, T, m, 0.0_dp, Rb, n)
          call eigh(n, Rb, w, ierr)
          call dgemm('N', 'N', m, n, n, 1.0_dp, Cc, m, Rb, n, 0.0_dp, T, m)
          do j = 1, n
             C(o+(idx(j)-1)*m+1:o+idx(j)*m) = T(:,j)
             e(bk_f(i)+idx(j)) = w(j)
          enddo
          deallocate(Cc, T, Rb, w)
       enddo
    enddo
    deallocate(idx)

  end subroutine canonicalise

!######################################################################
! order_orbitals: PySCF's final ordering
!######################################################################
  subroutine order_orbitals(nao, C, e, occ, irr)

    integer(is), intent(in)    :: nao
    real(dp), intent(inout)    :: C(nao,nao), e(nao), occ(nao)
    integer(is), intent(inout) :: irr(nao)

    real(dp), allocatable    :: C0(:,:), e0(:), o0(:), key(:)
    integer(is), allocatable :: i0(:), perm(:), idx(:), p2(:)
    integer(is) :: i, n, m, cls

    allocate(C0(nao,nao), e0(nao), o0(nao), i0(nao), perm(nao), key(nao), idx(nao), p2(nao))
    C0 = C; e0 = e; o0 = occ; i0 = irr
    if (bk_num <= 1) then
       call stable_sort(nao, e0, perm)
    else
       m = 0
       do cls = 2, 0, -1
          n = 0
          do i = 1, nao
             if (abs(o0(i) - real(cls,dp)) < 1.0e-6_dp) then
                n = n + 1
                idx(n) = i
                key(n) = anint(e0(i)*1.0e9_dp)
             endif
          enddo
          call stable_sort(n, key(1:n), p2(1:n))
          do i = 1, n
             perm(m+i) = idx(p2(i))
          enddo
          m = m + n
       enddo
    endif
    do i = 1, nao
       C(:,i) = C0(:,perm(i))
       e(i) = e0(perm(i))
       occ(i) = o0(perm(i))
       irr(i) = i0(perm(i))
    enddo
    deallocate(C0, e0, o0, i0, perm, key, idx, p2)

  end subroutine order_orbitals

end module scf_solver
