!**********************************************************************
! mrsf_overlap: overlaps <Psi_I|Psi'_J> between MRSF-TDDFT states of two
! geometries (bra, ket), by determinant factorisation (Lee, Kim, Lee,
! Choi, JCTC 15, 882 (2019)): exact overlaps (see mrsf_ovlexact; also for
! CV-MRSF-TDDFT states) or, for MRSF-TDDFT, the two-index determinants by
! the truncated Leibniz formula TLF(0/1/2), which is described here.
!
! Determinants are taken in the canonical form (alpha MOs ascending,
! then beta MOs ascending). With R+ = |C Cbar O1 O2|, R- = |C Cbar O1bar
! O2bar|, Phi+_{ia} = a+_{a beta} a_{i alpha} R+, Phi-_{ia} = a+_{a alpha}
! a_{i beta} R- (reduced to canonical form with the fermionic phases
! c+_{ia} = (-1)^(posH(i) + nC + 1 + qC(a)), c-_{ia} = -c+_{ia}, where
! posH(i) is the rank of hole i among the hole MOs and qC(a) the number
! of core MOs below particle a), the state of an expanded amplitude
! matrix X~ (particle a, hole i) is
!   |Psi> = sum_{non-OO} X~_{ai} (Phi+_{ia} + s' Phi-_{ia})/sqrt2
!         + sum_{OO slots} X~_{ai} Phi+_{ia}
! with s' = -1 (singlets), +1 (triplets); verified against brute-force
! Loewdin overlaps, S^2 and the library's densities (Phase-0 prototype
! mrsf_overlap_ref.py). With the plain minors of M = Cb^T Sao Ck,
!   Sa_{ij} = det M[H\i, H'\j],  Sb_{ab} = det M[C+a, C'+b],
!   T_{ib}  = det M[H\i, C'+b],  U_{aj}  = det M[C+a, H'\j]
! (rows/columns in ascending MO order) and the phase-absorbed families
! A+_{ai} = c+ X~/sqrt2 (OO: c+ X~), A-_{ai} = s' c- X~/sqrt2 (OO: 0):
!   <Psi|Psi'> = sum (A+ A'+ + A- A'-) Sa Sb + sum (A+ A'- + A- A'+) T U,
! evaluated as Z = A Sa, Y = Sb A', W = A T, Q = U A'^T and dgemm over
! all state pairs.
!**********************************************************************
module mrsf_overlap

  use mrsf_constants
  use mrsf_io
  use mrsf_space, only: classify_orbitals
  use mrsf_density_mod, only: expand_one
  use mrsf_cvsets
  use mrsf_ovlexact

  implicit none

  real(dp)    :: time_ovl = 0.0_dp
  integer(is) :: novl_calls = 0

contains

!######################################################################
! state_overlap: entry point. occ_b/occ_k: reference occupations (2/1/0)
! of the bra/ket MOs; method: 0 exact, 1/2/3 = TLF(0/1/2); align: 1 =
! align the ket MOs to the bra MOs within each orbital class (C, O, V)
! by orthogonal Procrustes rotations of the MO overlap blocks (the ket
! amplitudes are transformed accordingly), which makes the TLF expansions
! valid when the orbitals are reordered, sign-flipped or mixed between
! the two calculations; the exact overlaps do not depend on it;
! ncolb/ncolk: columns of the bra/ket vectors: nocca (MRSF) or nocca +
! 4 nC (CV-MRSF, exact overlaps only);
! xb(nvirb*ncolb,nb), xk(nvirb*ncolk,nk): compressed amplitudes
! (particle fastest); S(nb,nk) out. ierr: 0 ok, 1 class mismatch,
! 3 unknown method, 4 SVD failure, 8 invalid column count, 9 no TLF
! overlaps for CV-MRSF.
!######################################################################
  subroutine state_overlap(nao_b, nao_k, nmo, occ_b, occ_k, mult, method, align, nb, nk, ncolb, ncolk, &
       Cb, Ck, Sao, xb, xk, S, ierr)

    integer(is), intent(in)  :: nao_b, nao_k, nmo, mult, method, align, nb, nk, ncolb, ncolk
    real(dp), intent(in)     :: occ_b(nmo), occ_k(nmo), Cb(nao_b,nmo), Ck(nao_k,nmo)
    real(dp), intent(in)     :: Sao(nao_b,nao_k), xb(*), xk(*)
    real(dp), intent(out)    :: S(nb,nk)
    integer(is), intent(out) :: ierr

    integer(is), allocatable :: hb(:), pb(:), hk(:), pk(:)
    real(dp), allocatable :: M(:,:)
    integer(is) :: ncb, nvb, nck, nvk, io1b, io2b, io1k, io2k, nocca, nvirb
    real(dp) :: t0

    t0 = wall_time()
    ierr = 0
    S = 0.0_dp
    call classify_orbitals(nmo, occ_b, ncb, nvb, hb, pb, io1b, io2b)
    call classify_orbitals(nmo, occ_k, nck, nvk, hk, pk, io1k, io2k)
    if (ncb /= nck .or. nvb /= nvk) then
       ierr = 1
       return
    endif
    if (method < 0 .or. method > 3) then
       ierr = 3
       return
    endif
    nocca = ncb + 2
    nvirb = nvb + 2
    if (all(ncolb /= (/ nocca, nocca + nset_cv*ncb /)) .or. all(ncolk /= (/ nocca, nocca + nset_cv*nck /))) then
       ierr = 8
       return
    endif
    if (method > 0 .and. max(ncolb, ncolk) > nocca) then
       ierr = 9
       return
    endif
    allocate(M(nmo,nmo))
    call mo_overlap(nao_b, nao_k, nmo, Cb, Ck, Sao, M)
    if (method == 0) then
       call overlap_exact(nmo, ncb, nocca, nvirb, hb, pb, hk, pk, mult, nb, nk, ncolb, ncolk, M, xb, xk, S, ierr)
    else
       call overlap_tlf(nmo, ncb, nocca, nvirb, hb, pb, hk, pk, mult, method, align, nb, nk, M, xb, xk, S, ierr)
    endif
    deallocate(hb, pb, hk, pk)
    time_ovl = time_ovl + wall_time() - t0
    novl_calls = novl_calls + 1

  end subroutine state_overlap

!######################################################################
! mo_overlap: M = Cb^T Sao Ck (bra rows, ket columns)
!######################################################################
  subroutine mo_overlap(nao_b, nao_k, nmo, Cb, Ck, Sao, M)

    integer(is), intent(in) :: nao_b, nao_k, nmo
    real(dp), intent(in)    :: Cb(nao_b,nmo), Ck(nao_k,nmo), Sao(nao_b,nao_k)
    real(dp), intent(out)   :: M(nmo,nmo)
    real(dp), allocatable   :: tmp(:,:)

    allocate(tmp(nao_b,nmo))
    call dgemm('N','N', nao_b, nmo, nao_k, 1.0_dp, Sao, nao_b, Ck, nao_k, 0.0_dp, tmp, nao_b)
    call dgemm('T','N', nmo, nmo, nao_b, 1.0_dp, Cb, nao_b, tmp, nao_b, 0.0_dp, M, nmo)
    deallocate(tmp)

  end subroutine mo_overlap

!######################################################################
! overlap_tlf: truncated Leibniz formula (M is overwritten if align = 1)
!######################################################################
  subroutine overlap_tlf(nmo, nc, nocca, nvirb, hb, pb, hk, pk, mult, method, align, nb, nk, M, xb, xk, S, ierr)

    integer(is), intent(in)    :: nmo, nc, nocca, nvirb, mult, method, align, nb, nk
    integer(is), intent(in)    :: hb(nocca), pb(nvirb), hk(nocca), pk(nvirb)
    real(dp), intent(inout)    :: M(nmo,nmo)
    real(dp), intent(in)       :: xb(nvirb*nocca,nb), xk(nvirb*nocca,nk)
    real(dp), intent(out)      :: S(nb,nk)
    integer(is), intent(inout) :: ierr

    real(dp), allocatable :: Sa(:,:), Sb(:,:), T(:,:), U(:,:)
    real(dp), allocatable :: Ap(:,:,:), Am(:,:,:), Bp(:,:,:), Bm(:,:,:)
    real(dp), allocatable :: Zp(:,:,:), Zm(:,:,:), Yp(:,:,:), Ym(:,:,:)
    real(dp), allocatable :: Wp(:,:,:), Wm(:,:,:), Qp(:,:,:), Qm(:,:,:)
    real(dp), allocatable :: Uh(:,:), Up(:,:), Xe(:,:), Xt(:,:)
    real(dp) :: sgn_o
    integer(is) :: v, nz, nw, info

    ! alignment of the ket MOs to the bra MOs within the classes: M -> M U,
    ! ket amplitudes X~ -> det(U_O) U_P^T X~ U_H
    allocate(Uh(nocca,nocca), Up(nvirb,nvirb))
    sgn_o = 1.0_dp
    if (align == 1) then
       call align_ket(nmo, nc, nocca, nvirb, hb, pb, hk, pk, M, Uh, Up, sgn_o, info)
       if (info /= 0) then
          ierr = 4
          deallocate(Uh, Up)
          return
       endif
    endif

    ! two-index blocks
    allocate(Sa(nocca,nocca), Sb(nvirb,nvirb), T(nocca,nvirb), U(nvirb,nocca))
    call blocks_tlf(nmo, nc, nocca, nvirb, hb, pb, hk, pk, M, method-1, Sa, Sb, T, U)

    ! phase-absorbed amplitude families
    allocate(Ap(nvirb,nocca,nb), Am(nvirb,nocca,nb), Bp(nvirb,nocca,nk), Bm(nvirb,nocca,nk))
    do v = 1, nb
       call families(nmo, nc, nocca, nvirb, hb, pb, mult, xb(1,v), Ap(1,1,v), Am(1,1,v))
    enddo
    allocate(Xe(nvirb,nocca), Xt(nvirb,nocca))
    do v = 1, nk
       call expand_one(nc, nvirb, nocca, mult, xk(1,v), Xe)
       if (align == 1) then
          call dgemm('T','N', nvirb, nocca, nvirb, sgn_o, Up, nvirb, Xe, nvirb, 0.0_dp, Xt, nvirb)
          call dgemm('N','N', nvirb, nocca, nocca, 1.0_dp, Xt, nvirb, Uh, nocca, 0.0_dp, Xe, nvirb)
       endif
       call families_expanded(nc, nocca, nvirb, hk, pk, mult, Xe, Bp(1,1,v), Bm(1,1,v))
    enddo
    deallocate(Xe, Xt)

    ! direct term: Z = A Sa (nvirb x nocca), Y = Sb B (nvirb x nocca), S += <Z, Y>
    nz = nvirb*nocca
    allocate(Zp(nvirb,nocca,nb), Zm(nvirb,nocca,nb), Yp(nvirb,nocca,nk), Ym(nvirb,nocca,nk))
    do v = 1, nb
       call dgemm('N','N', nvirb, nocca, nocca, 1.0_dp, Ap(1,1,v), nvirb, Sa, nocca, 0.0_dp, Zp(1,1,v), nvirb)
       call dgemm('N','N', nvirb, nocca, nocca, 1.0_dp, Am(1,1,v), nvirb, Sa, nocca, 0.0_dp, Zm(1,1,v), nvirb)
    enddo
    do v = 1, nk
       call dgemm('N','N', nvirb, nocca, nvirb, 1.0_dp, Sb, nvirb, Bp(1,1,v), nvirb, 0.0_dp, Yp(1,1,v), nvirb)
       call dgemm('N','N', nvirb, nocca, nvirb, 1.0_dp, Sb, nvirb, Bm(1,1,v), nvirb, 0.0_dp, Ym(1,1,v), nvirb)
    enddo
    call dgemm('T','N', nb, nk, nz, 1.0_dp, Zp, nz, Yp, nz, 0.0_dp, S, nb)
    call dgemm('T','N', nb, nk, nz, 1.0_dp, Zm, nz, Ym, nz, 1.0_dp, S, nb)
    deallocate(Zp, Zm, Yp, Ym)

    ! cross term: W = A T (nvirb x nvirb), Q = U B^T (nvirb x nvirb), S += <W+, Q-> + <W-, Q+>
    nw = nvirb*nvirb
    allocate(Wp(nvirb,nvirb,nb), Wm(nvirb,nvirb,nb), Qp(nvirb,nvirb,nk), Qm(nvirb,nvirb,nk))
    do v = 1, nb
       call dgemm('N','N', nvirb, nvirb, nocca, 1.0_dp, Ap(1,1,v), nvirb, T, nocca, 0.0_dp, Wp(1,1,v), nvirb)
       call dgemm('N','N', nvirb, nvirb, nocca, 1.0_dp, Am(1,1,v), nvirb, T, nocca, 0.0_dp, Wm(1,1,v), nvirb)
    enddo
    do v = 1, nk
       call dgemm('N','T', nvirb, nvirb, nocca, 1.0_dp, U, nvirb, Bp(1,1,v), nvirb, 0.0_dp, Qp(1,1,v), nvirb)
       call dgemm('N','T', nvirb, nvirb, nocca, 1.0_dp, U, nvirb, Bm(1,1,v), nvirb, 0.0_dp, Qm(1,1,v), nvirb)
    enddo
    call dgemm('T','N', nb, nk, nw, 1.0_dp, Wp, nw, Qm, nw, 1.0_dp, S, nb)
    call dgemm('T','N', nb, nk, nw, 1.0_dp, Wm, nw, Qp, nw, 1.0_dp, S, nb)
    deallocate(Wp, Wm, Qp, Qm)

    deallocate(Ap, Am, Bp, Bm, Sa, Sb, T, U, Uh, Up)

  end subroutine overlap_tlf

!######################################################################
! families: A+ and A- (nvirb x nocca) of one compressed vector
!######################################################################
  subroutine families(nmo, nc, nocca, nvirb, hmap, pmap, mult, x, Ap, Am)

    integer(is), intent(in) :: nmo, nc, nocca, nvirb, hmap(nocca), pmap(nvirb), mult
    real(dp), intent(in)    :: x(nvirb,nocca)
    real(dp), intent(out)   :: Ap(nvirb,nocca), Am(nvirb,nocca)

    real(dp), allocatable :: Xe(:,:)

    allocate(Xe(nvirb,nocca))
    call expand_one(nc, nvirb, nocca, mult, x, Xe)
    call families_expanded(nc, nocca, nvirb, hmap, pmap, mult, Xe, Ap, Am)
    deallocate(Xe)

  end subroutine families

  subroutine families_expanded(nc, nocca, nvirb, hmap, pmap, mult, Xe, Ap, Am)

    integer(is), intent(in) :: nc, nocca, nvirb, hmap(nocca), pmap(nvirb), mult
    real(dp), intent(in)    :: Xe(nvirb,nocca)
    real(dp), intent(out)   :: Ap(nvirb,nocca), Am(nvirb,nocca)

    integer(is), allocatable :: posH(:), qC(:)
    integer(is) :: il, al
    real(dp) :: cp, spair

    allocate(posH(nocca), qC(nvirb))
    call positions(nc, nocca, nvirb, hmap, pmap, posH, qC)
    spair = -1.0_dp
    if (mult /= 1) spair = 1.0_dp
    do il = 1, nocca
       do al = 1, nvirb
          cp = real((-1)**(posH(il) + nc + 1 + qC(al)), dp)
          if (al <= 2 .and. il > nc) then
             Ap(al,il) = Xe(al,il)*cp
             Am(al,il) = 0.0_dp
          else
             Ap(al,il) = Xe(al,il)*cp*isqrt2
             Am(al,il) = -spair*Xe(al,il)*cp*isqrt2
          endif
       enddo
    enddo
    deallocate(posH, qC)

  end subroutine families_expanded

!######################################################################
! align_ket: orthogonal Procrustes alignment of the ket MOs to the bra
! MOs within the core, SOMO and virtual classes. For each class block
! B = M[bra X, ket X] = V S W^T, U_X = W V^T makes B U_X symmetric
! positive definite; M(:, ket X) <- M(:, ket X) U_X. Uh/Up: the hole /
! particle rotations in the local orderings; sgn_o = det(U_O) (global
! sign of the rotated reference determinants)
!######################################################################
  subroutine align_ket(nmo, nc, nocca, nvirb, hb, pb, hk, pk, M, Uh, Up, sgn_o, info)

    integer(is), intent(in)    :: nmo, nc, nocca, nvirb, hb(nocca), pb(nvirb), hk(nocca), pk(nvirb)
    real(dp), intent(inout)    :: M(nmo,nmo)
    real(dp), intent(out)      :: Uh(nocca,nocca), Up(nvirb,nvirb), sgn_o
    integer(is), intent(out)   :: info

    real(dp), allocatable :: Uc(:,:), Uo(:,:), Uv(:,:)
    integer(is) :: nv

    nv = nvirb - 2
    allocate(Uc(nc,nc), Uo(2,2), Uv(nv,nv))
    info = 0
    call procrustes(nmo, nc, hb(1:nc), hk(1:nc), M, Uc, info)
    if (info == 0) call procrustes(nmo, 2_is, hb(nc+1:nc+2), hk(nc+1:nc+2), M, Uo, info)
    if (info == 0) call procrustes(nmo, nv, pb(3:nvirb), pk(3:nvirb), M, Uv, info)
    Uh = 0.0_dp; Up = 0.0_dp
    Uh(1:nc,1:nc) = Uc
    Uh(nc+1:nc+2,nc+1:nc+2) = Uo
    Up(1:2,1:2) = Uo
    Up(3:nvirb,3:nvirb) = Uv
    sgn_o = Uo(1,1)*Uo(2,2) - Uo(1,2)*Uo(2,1)
    sgn_o = sign(1.0_dp, sgn_o)
    deallocate(Uc, Uo, Uv)

  end subroutine align_ket

  subroutine procrustes(nmo, n, rows, cols, M, U, info)

    integer(is), intent(in)    :: nmo, n, rows(n), cols(n)
    real(dp), intent(inout)    :: M(nmo,nmo)
    real(dp), intent(out)      :: U(n,n)
    integer(is), intent(out)   :: info

    real(dp), allocatable :: B(:,:), Usv(:,:), VT(:,:), sv(:), work(:), tmp(:,:), tmp2(:,:)
    integer(is) :: i, j, lwork

    info = 0
    if (n == 0) return
    allocate(B(n,n), Usv(n,n), VT(n,n), sv(n), tmp(nmo,n), tmp2(nmo,n))
    do j = 1, n
       do i = 1, n
          B(i,j) = M(rows(i), cols(j))
       enddo
    enddo
    lwork = max(1, 5*n)*n + 64*n
    allocate(work(lwork))
    call dgesvd('A', 'A', n, n, B, n, sv, Usv, n, VT, n, work, lwork, info)
    if (info /= 0) then
       deallocate(B, Usv, VT, sv, work, tmp, tmp2)
       return
    endif
    ! U = W V^T = VT^T Usv^T
    call dgemm('T','T', n, n, n, 1.0_dp, VT, n, Usv, n, 0.0_dp, U, n)
    ! M(:, cols) <- M(:, cols) U
    do j = 1, n
       tmp(:,j) = M(:,cols(j))
    enddo
    call dgemm('N','N', nmo, n, n, 1.0_dp, tmp, nmo, U, n, 0.0_dp, tmp2, nmo)
    do j = 1, n
       M(:,cols(j)) = tmp2(:,j)
    enddo
    deallocate(B, Usv, VT, sv, work, tmp, tmp2)

  end subroutine procrustes

!######################################################################
! positions: posH(il) = rank (0-based) of hole il among the hole MOs,
! qC(al) = number of core MOs below particle al
!######################################################################
  subroutine positions(nc, nocca, nvirb, hmap, pmap, posH, qC)

    integer(is), intent(in)  :: nc, nocca, nvirb, hmap(nocca), pmap(nvirb)
    integer(is), intent(out) :: posH(nocca), qC(nvirb)
    integer(is) :: il, kl, al

    do il = 1, nocca
       posH(il) = 0
       do kl = 1, nocca
          if (hmap(kl) < hmap(il)) posH(il) = posH(il) + 1
       enddo
    enddo
    do al = 1, nvirb
       qC(al) = 0
       do kl = 1, nc
          if (hmap(kl) < pmap(al)) qC(al) = qC(al) + 1
       enddo
    enddo

  end subroutine positions

!######################################################################
! sort_list: ascending insertion sort of a short integer list
!######################################################################
  subroutine sort_list(n, a)
    integer(is), intent(in)    :: n
    integer(is), intent(inout) :: a(n)
    integer(is) :: i, j, t
    do i = 2, n
       t = a(i); j = i - 1
       do while (j >= 1)
          if (a(j) <= t) exit
          a(j+1) = a(j); j = j - 1
       enddo
       a(j+1) = t
    enddo
  end subroutine sort_list

!######################################################################
! remove_one: list a without its k-th element
!######################################################################
  subroutine remove_one(n, a, k, b)
    integer(is), intent(in)  :: n, a(n), k
    integer(is), intent(out) :: b(n-1)
    integer(is) :: i, j
    j = 0
    do i = 1, n
       if (i == k) cycle
       j = j + 1
       b(j) = a(i)
    enddo
  end subroutine remove_one

!######################################################################
! blocks_tlf: truncated Leibniz expansions of the same minors, keeping
! the permutations with at most k off-diagonal factors
!######################################################################
  subroutine blocks_tlf(nmo, nc, nocca, nvirb, hb, pb, hk, pk, M, k, Sa, Sb, T, U)

    integer(is), intent(in) :: nmo, nc, nocca, nvirb, hb(nocca), pb(nvirb), hk(nocca), pk(nvirb), k
    real(dp), intent(in)    :: M(nmo,nmo)
    real(dp), intent(out)   :: Sa(nocca,nocca), Sb(nvirb,nvirb), T(nocca,nvirb), U(nvirb,nocca)

    integer(is), allocatable :: rows(:), cols(:)
    integer(is) :: il, jl, al, bl, n1

    n1 = nocca - 1
    allocate(rows(n1), cols(n1))
    !$omp parallel private(rows, cols, il, jl, al, bl)
    !$omp do
    do jl = 1, nocca
       call remove_one(nocca, hk, jl, cols)
       call sort_list(n1, cols)
       do il = 1, nocca
          call remove_one(nocca, hb, il, rows)
          call sort_list(n1, rows)
          Sa(il,jl) = tlf_minor(nmo, M, n1, rows, cols, k)
       enddo
       do al = 1, nvirb
          rows(1:nc) = hb(1:nc); rows(n1) = pb(al)
          call sort_list(n1, rows)
          U(al,jl) = tlf_minor(nmo, M, n1, rows, cols, k)
       enddo
    enddo
    !$omp end do
    !$omp do
    do bl = 1, nvirb
       cols(1:nc) = hk(1:nc); cols(n1) = pk(bl)
       call sort_list(n1, cols)
       do al = 1, nvirb
          rows(1:nc) = hb(1:nc); rows(n1) = pb(al)
          call sort_list(n1, rows)
          Sb(al,bl) = tlf_minor(nmo, M, n1, rows, cols, k)
       enddo
       do il = 1, nocca
          call remove_one(nocca, hb, il, rows)
          call sort_list(n1, rows)
          T(il,bl) = tlf_minor(nmo, M, n1, rows, cols, k)
       enddo
    enddo
    !$omp end do
    !$omp end parallel
    deallocate(rows, cols)

  end subroutine blocks_tlf

!######################################################################
! tlf_minor: det M[rows, cols] (sorted MO lists, length n) truncated to
! permutations with at most k off-diagonal factors (bra MO /= ket MO)
!######################################################################
  function tlf_minor(nmo, M, n, rows, cols, k) result(total)

    integer(is), intent(in) :: nmo, n, rows(n), cols(n), k
    real(dp), intent(in)    :: M(nmo,nmo)
    real(dp) :: total

    integer(is) :: common(n), extra_r(2), extra_c(2), ncom, mext, mr, mc, i, j, a, b, kk, p
    integer(is) :: map(n)         ! map(i) = ket MO assigned to row i
    logical :: found

    total = 0.0_dp
    if (n == 0) then
       total = 1.0_dp
       return
    endif
    ! common elements and the extra rows/columns
    ncom = 0; mr = 0; mc = 0
    do i = 1, n
       found = .false.
       do j = 1, n
          if (cols(j) == rows(i)) then
             found = .true.; exit
          endif
       enddo
       if (found) then
          ncom = ncom + 1; common(ncom) = rows(i)
       else
          mr = mr + 1
          if (mr > 2) return
          extra_r(mr) = rows(i)
       endif
    enddo
    do j = 1, n
       found = .false.
       do i = 1, n
          if (rows(i) == cols(j)) then
             found = .true.; exit
          endif
       enddo
       if (.not. found) then
          mc = mc + 1
          if (mc > 2) return
          extra_c(mc) = cols(j)
       endif
    enddo
    mext = mr
    if (mext > k) return
    ! base mapping: common elements to themselves
    do i = 1, n
       map(i) = rows(i)
    enddo
    if (mext == 0) then
       total = total + term(map)
       if (k >= 2) then
          do a = 1, ncom
             do b = a + 1, ncom
                call swap_map(map, common(a), common(b))
                total = total + term(map)
                call swap_map(map, common(a), common(b))
             enddo
          enddo
       endif
    else if (mext == 1) then
       call set_map(map, extra_r(1), extra_c(1))
       total = total + term(map)
       if (k >= 2) then
          do kk = 1, ncom
             call set_map(map, extra_r(1), common(kk))
             call set_map(map, common(kk), extra_c(1))
             total = total + term(map)
             call set_map(map, common(kk), common(kk))
          enddo
          call set_map(map, extra_r(1), extra_c(1))
       endif
    else
       call set_map(map, extra_r(1), extra_c(1)); call set_map(map, extra_r(2), extra_c(2))
       total = total + term(map)
       call set_map(map, extra_r(1), extra_c(2)); call set_map(map, extra_r(2), extra_c(1))
       total = total + term(map)
    endif

  contains

    subroutine set_map(mp, r, c)
      integer(is), intent(inout) :: mp(n)
      integer(is), intent(in)    :: r, c
      integer(is) :: q
      do q = 1, n
         if (rows(q) == r) then
            mp(q) = c; return
         endif
      enddo
    end subroutine set_map

    subroutine swap_map(mp, r1, r2)
      integer(is), intent(inout) :: mp(n)
      integer(is), intent(in)    :: r1, r2
      integer(is) :: q1, q2, t
      q1 = 0; q2 = 0
      do p = 1, n
         if (rows(p) == r1) q1 = p
         if (rows(p) == r2) q2 = p
      enddo
      t = mp(q1); mp(q1) = mp(q2); mp(q2) = t
    end subroutine swap_map

    function term(mp) result(val)
      integer(is), intent(in) :: mp(n)
      real(dp) :: val
      integer(is) :: perm(n), q, r, s, ninv
      ! column positions of the assigned ket MOs
      do q = 1, n
         perm(q) = 0
         do r = 1, n
            if (cols(r) == mp(q)) then
               perm(q) = r; exit
            endif
         enddo
      enddo
      ninv = 0
      do q = 1, n
         do r = q + 1, n
            if (perm(q) > perm(r)) ninv = ninv + 1
         enddo
      enddo
      val = 1.0_dp
      if (mod(ninv, 2) == 1) val = -1.0_dp
      do s = 1, n
         val = val*M(rows(s), mp(s))
      enddo
    end function term

  end function tlf_minor

!######################################################################
! align_vectors: warm-start transformation of vectors of a previous
! geometry (ket: MOs Ck) to the present one (bra: MOs Cb). The ket MOs
! are aligned to the bra MOs within the classes (align_ket) from M =
! Cb^T Sao Ck, and the nk vectors xk (compressed layout, ncolk columns,
! particle fastest) are transformed in place:
!   mode 0 (amplitudes): expand -> X~ <- sgn_o Up^T X~ Uh -> fold back
!          to the compressed layout; the C -> V sets: see cv_rotate
!   mode 1 (Z-vector-type matrices Z(nvirb,nocca), O-O block zero):
!          Z <- Up^T Z Uh (no reference sign, no expand/fold)
! dmin(3): smallest diagonal element of the aligned MO overlap matrix
! within the core, SOMO and virtual classes (1 = identical MOs);
! ierr: 0 ok, 1 class mismatch, 4 SVD failure, 8 invalid column count
!######################################################################
  subroutine align_vectors(nao_b, nao_k, nmo, occ_b, occ_k, mult, mode, nk, ncolk, &
       Cb, Ck, Sao, xk, dmin, ierr)

    integer(is), intent(in)  :: nao_b, nao_k, nmo, mult, mode, nk, ncolk
    real(dp), intent(in)     :: occ_b(nmo), occ_k(nmo), Cb(nao_b,nmo), Ck(nao_k,nmo), Sao(nao_b,nao_k)
    real(dp), intent(inout)  :: xk(*)
    real(dp), intent(out)    :: dmin(3)
    integer(is), intent(out) :: ierr

    integer(is), allocatable :: hb(:), pb(:), hk(:), pk(:)
    real(dp), allocatable    :: M(:,:), Uh(:,:), Up(:,:), Xe(:,:), Xt(:,:)
    integer(is) :: ncb, nvb, nck, nvk, io1b, io2b, io1k, io2k, nocca, nvirb, nv, nc, info, v, i0, i
    real(dp)    :: sgn_o, xoo

    ierr = 0
    dmin = 0.0_dp
    call classify_orbitals(nmo, occ_b, ncb, nvb, hb, pb, io1b, io2b)
    call classify_orbitals(nmo, occ_k, nck, nvk, hk, pk, io1k, io2k)
    if (ncb /= nck .or. nvb /= nvk) then
       ierr = 1
       deallocate(hb, pb, hk, pk)
       return
    endif
    nc = ncb
    nocca = nc + 2
    nvirb = nvb + 2
    nv = nvb
    if (ncolk /= nocca .and. (mode /= 0 .or. ncolk /= nocca + nset_cv*nc)) then
       ierr = 8
       deallocate(hb, pb, hk, pk)
       return
    endif

    ! MO overlap matrix (bra rows, ket columns) and the class alignment
    allocate(M(nmo,nmo), Uh(nocca,nocca), Up(nvirb,nvirb))
    call mo_overlap(nao_b, nao_k, nmo, Cb, Ck, Sao, M)
    call align_ket(nmo, nc, nocca, nvirb, hb, pb, hk, pk, M, Uh, Up, sgn_o, info)
    if (info /= 0) then
       ierr = 4
       deallocate(M, Uh, Up, hb, pb, hk, pk)
       return
    endif
    if (mode == 1) sgn_o = 1.0_dp

    ! similarity diagnostic: smallest aligned diagonal overlap per class
    dmin = huge(1.0_dp)
    do i = 1, nc
       dmin(1) = min(dmin(1), abs(M(hb(i), hk(i))))
    enddo
    do i = nc+1, nc+2
       dmin(2) = min(dmin(2), abs(M(hb(i), hk(i))))
    enddo
    do i = 3, nvirb
       dmin(3) = min(dmin(3), abs(M(pb(i), pk(i))))
    enddo
    if (nc == 0) dmin(1) = 1.0_dp
    if (nv == 0) dmin(3) = 1.0_dp

    ! transform the vectors in place
    allocate(Xe(nvirb,nocca), Xt(nvirb,nocca))
    do v = 1, nk
       i0 = nvirb*ncolk*(v-1)
       if (mode == 0) then
          call expand_one(nc, nvirb, nocca, mult, xk(i0+1), Xe)
       else
          Xe = reshape(xk(i0+1:i0+nvirb*nocca), (/ nvirb, nocca /))
       endif
       call dgemm('T','N', nvirb, nocca, nvirb, sgn_o, Up, nvirb, Xe, nvirb, 0.0_dp, Xt, nvirb)
       call dgemm('N','N', nvirb, nocca, nocca, 1.0_dp, Xt, nvirb, Uh, nocca, 0.0_dp, Xe, nvirb)
       if (mode == 0) then
          ! fold back: x_OO = (X~(1,hO1) -/+ X~(2,hO2))/sqrt2, redundant slots zeroed
          xoo = Xe(1,nc+1)
          if (mult == 1) then
             Xe(1,nc+1) = (xoo - Xe(2,nc+2)) * isqrt2
          else
             Xe(1,nc+1) = (xoo + Xe(2,nc+2)) * isqrt2
             Xe(1,nc+2) = 0.0_dp
             Xe(2,nc+1) = 0.0_dp
          endif
          Xe(2,nc+2) = 0.0_dp
       endif
       xk(i0+1:i0+nvirb*nocca) = reshape(Xe, (/ nvirb*nocca /))
       if (ncolk > nocca) call cv_rotate(nvirb, nc, Uh(1:nc,1:nc), Uh(nc+1:nocca,nc+1:nocca), &
            Up(3:nvirb,3:nvirb), xk(i0+nvirb*nocca+1))
    enddo
    deallocate(Xe, Xt, M, Uh, Up, hb, pb, hk, pk)

  end subroutine align_vectors

end module mrsf_overlap

!**********************************************************************
! C-bound entry point
!**********************************************************************
module mrsf_overlap_interface

  use iso_c_binding
  use mrsf_constants
  use mrsf_overlap

  implicit none

contains

  subroutine mrsf_state_overlap_c(nao_b, nao_k, nmo, occ_b, occ_k, mult, method, align, nb, nk, ncolb, ncolk, &
       Cb, Ck, Sao, xb, xk, S, ierr) bind(c, name='mrsf_state_overlap')
    integer(is), intent(in)  :: nao_b, nao_k, nmo, mult, method, align, nb, nk, ncolb, ncolk
    real(dp), intent(in)     :: occ_b(*), occ_k(*), Cb(*), Ck(*), Sao(*), xb(*), xk(*)
    real(dp), intent(out)    :: S(*)
    integer(is), intent(out) :: ierr
    call state_overlap(nao_b, nao_k, nmo, occ_b, occ_k, mult, method, align, nb, nk, ncolb, ncolk, &
         Cb, Ck, Sao, xb, xk, S, ierr)
  end subroutine mrsf_state_overlap_c

  subroutine mrsf_align_vectors_c(nao_b, nao_k, nmo, occ_b, occ_k, mult, mode, nk, ncolk, &
       Cb, Ck, Sao, xk, dmin, ierr) bind(c, name='mrsf_align_vectors')
    integer(is), intent(in)  :: nao_b, nao_k, nmo, mult, mode, nk, ncolk
    real(dp), intent(in)     :: occ_b(*), occ_k(*), Cb(*), Ck(*), Sao(*)
    real(dp), intent(inout)  :: xk(*)
    real(dp), intent(out)    :: dmin(3)
    integer(is), intent(out) :: ierr
    call align_vectors(nao_b, nao_k, nmo, occ_b, occ_k, mult, mode, nk, ncolk, Cb, Ck, Sao, &
         xk, dmin, ierr)
  end subroutine mrsf_align_vectors_c

end module mrsf_overlap_interface
