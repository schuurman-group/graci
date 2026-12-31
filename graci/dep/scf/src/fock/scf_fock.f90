!**********************************************************************
! scf_fock: Fock matrices, energies, the ROKS Roothaan matrix and the
! orbital gradients in PySCF's conventions:
!   ROKS: F_s = h + J[D_a + D_b] - c_x K[D_s] + V_xc^s,
!         E = E_nuc + Tr(h D) + 1/2 Tr(D J) - 1/2 c_x sum_s Tr(D_s K_s) + E_xc
!         Roothaan matrix (MO blocks): F_c on closed-closed, open-open,
!         virtual-virtual and closed-virtual, F_b on closed-open, F_a on
!         open-virtual (PySCF's projector formula); gradient elements
!         virtual-closed F_a + F_b, virtual-open F_a, open-closed F_b
!   RKS:  F = h + J[D] - 1/2 c_x K[D] + V_xc, gradient 2 F(virtual, occ)
! Shortcut (orbital densities): F_a - F_b is needed only in the rows and
! columns of the open orbitals, so the iterations form only F_c and
! (F_a - F_b) C_O.
!
! All matrices are block-diagonal arrays (bk_tot) in the layout that
! scf_blocks has selected: one block per irrep, or the AO matrices
! themselves as one block; fock_layout makes h and S for it. Orbitals are
! columns over the functions of the layout with the block ic of each;
! the XC pass and the AO algorithm of J and K also get them in the AO
! basis (X). In a layout with irreps the density is totally symmetric.
!
! On a skeleton grid (symmetry-unique points, scf_sym) the XC matrices
! of the grid pass have to be projected onto the point group: the
! transformation to the blocks does it; in the AO basis (one block) they
! are projected here. The densities must be totally symmetric.
!**********************************************************************
module scf_fock

  use scf_constants
  use scf_io
  use scf_df
  use scf_grid
  use scf_xc
  use scf_sym
  use scf_blocks

  implicit none

  integer(is)           :: nao_f = 0
  real(dp), allocatable :: Hc(:,:), Sm(:,:)       ! AO basis
  real(dp), allocatable :: Hb(:), Sb(:)           ! in the layout of the blocks
  real(dp)              :: enuc_f = 0.0_dp, cx_f = 0.0_dp
  logical               :: have_xc = .false.
  real(dp)              :: ecomp(6) = 0.0_dp      ! E_tot, E_1e, E_coul, E_exch(HF), E_xc, E_nuc
  real(dp)              :: time_mat = 0.0_dp

  ! dgemm (scf_grid) and dsyrk (scf_df) are declared external there

contains

  subroutine fock_set(nao, h, S, enuc, cx, xc)
    integer(is), intent(in) :: nao
    real(dp), intent(in)    :: h(nao,nao), S(nao,nao), enuc, cx
    logical, intent(in)     :: xc
    call fock_free()
    allocate(Hc(nao,nao), Sm(nao,nao))
    nao_f = nao
    Hc = h
    Sm = S
    enuc_f = enuc
    cx_f = cx
    have_xc = xc
  end subroutine fock_set

  subroutine fock_free()
    if (allocated(Hc)) deallocate(Hc, Sm)
    if (allocated(Hb)) deallocate(Hb, Sb)
    nao_f = 0
  end subroutine fock_free

!######################################################################
! fock_layout: h and S in the layout of the blocks (after blk_select or
! blk_single)
!######################################################################
  subroutine fock_layout()
    if (allocated(Hb)) deallocate(Hb, Sb)
    allocate(Hb(bk_tot), Sb(bk_tot))
    call blk_from_ao(nao_f, Hc, Hb)
    call blk_from_ao(nao_f, Sm, Sb)
  end subroutine fock_layout

!######################################################################
! density of orbitals: D = f sum_k Y(:,k) Y(:,k)^T, column k in block
! ic(k)
!######################################################################
  subroutine density(nao, nc, ic, Y, f, D)
    integer(is), intent(in) :: nao, nc, ic(*)
    real(dp), intent(in)    :: Y(nao,*), f
    real(dp), intent(out)   :: D(bk_tot)
    real(dp), allocatable   :: W(:,:)
    integer(is) :: i, k, m, n, o
    D = 0.0_dp
    if (nc < 1) return
    do i = 1, bk_num
       n = bk_n(i)
       m = count(ic(1:nc) == i)
       if (n == 0 .or. m == 0) cycle
       allocate(W(n,m))
       m = 0
       do k = 1, nc
          if (ic(k) /= i) cycle
          m = m + 1
          W(:,m) = Y(bk_f(i)+1:bk_f(i)+n,k)
       enddo
       o = bk_o(i) + 1
       call dsyrk('U', 'N', n, m, f, W, n, 0.0_dp, D(o), n)
       call fill_lower(n, D(o))
       deallocate(W)
    enddo
  end subroutine density

!######################################################################
! coulomb_exchange: df_jk for blocks. The AO algorithm works in the AO
! basis; the tensor in libsym's SO basis gives the blocks directly
!######################################################################
  subroutine coulomb_exchange(nao, D, ka, kb, X, wk, J, K1, K2)

    integer(is), intent(in) :: nao, ka, kb, wk
    real(dp), intent(in)    :: D(bk_tot), X(nao,ka)
    real(dp), intent(out)   :: J(bk_tot), K1(bk_tot), K2(bk_tot)
    real(dp), allocatable   :: Da(:,:), A1(:,:), A2(:,:), A3(:,:)

    if (bk_kind == 1) then
       call df_jk(nao, D, ka, kb, X, wk, J, K1, K2)
    else if (bk_kind == 2 .and. dfs_ready) then
       call df_jk_so(nao, ka, kb, X, wk, J, K1, K2)
    else
       allocate(Da(nao,nao), A1(nao,nao), A2(nao,nao), A3(nao,nao))
       call blk_to_ao(nao, D, Da)
       call df_jk(nao, Da, ka, kb, X, wk, A1, A2, A3)
       call blk_from_ao(nao, A1, J)
       K1 = 0.0_dp
       K2 = 0.0_dp
       if (wk /= 0) call blk_from_ao(nao, A2, K1)
       if (wk == 1) call blk_from_ao(nao, A3, K2)
       deallocate(Da, A1, A2, A3)
    endif

  end subroutine coulomb_exchange

!######################################################################
! xc_blocks: an XC matrix of the grid pass in the layout of the blocks,
! projected onto the point group for a skeleton grid
!######################################################################
  subroutine xc_blocks(nao, V, Vb)
    integer(is), intent(in) :: nao
    real(dp), intent(inout) :: V(nao,nao)
    real(dp), intent(out)   :: Vb(bk_tot)
    real(dp) :: t0
    if (bk_kind == 1 .and. gskel) call sym_matrix(nao, V)
    t0 = wall_time()
    call blk_from_ao(nao, V, Vb)
    if (bk_kind /= 1 .and. gskel) then
       sym_nproj = sym_nproj + 1
       time_sym = time_sym + wall_time() - t0
    endif
  end subroutine xc_blocks

!######################################################################
! build_roks: densities D_a = Y Y^T, D_b = Y(:,1:kb) Y(:,1:kb)^T of the
! orbitals Y (blocks ic; X: the same in the AO basis); mode 0 (exact):
! F_a, F_b and F_c; mode 1 (shortcut): F_c; both: dCO = (F_a - F_b)
! Y(:,kb+1:ka); returns the energy
!######################################################################
  subroutine build_roks(nao, ka, kb, X, Y, ic, mode, E, Fa, Fb, Fc, dCO, Da, Db)

    integer(is), intent(in) :: nao, ka, kb, mode, ic(ka)
    real(dp), intent(in)    :: X(nao,ka), Y(nao,ka)
    real(dp), intent(out)   :: E, Fa(bk_tot), Fb(bk_tot), Fc(bk_tot), dCO(nao,*), Da(bk_tot), Db(bk_tot)

    real(dp), allocatable :: D(:), J(:), Kb_(:), Ko(:), V1(:), V2(:), Va(:,:), Vb(:,:), dV(:,:), dW(:,:)
    real(dp) :: exc, e1, ec, ex
    integer(is) :: no, wk

    no = ka - kb
    allocate(D(bk_tot), J(bk_tot), Kb_(bk_tot), Ko(bk_tot), V1(bk_tot), V2(bk_tot))
    call density(nao, ka, ic, Y, 1.0_dp, Da)
    call density(nao, kb, ic, Y, 1.0_dp, Db)
    D = Da + Db
    wk = 0
    if (cx_f /= 0.0_dp) wk = 1
    call coulomb_exchange(nao, D, ka, kb, X, wk, J, Kb_, Ko)
    exc = 0.0_dp
    V1 = 0.0_dp; V2 = 0.0_dp
    if (have_xc) then
       allocate(Va(nao,nao), Vb(nao,nao), dV(nao,max(no,1)))
       call grid_pass_roks(nao, ka, kb, X, mode, exc, Va, Vb, dV)
       ! skeleton grid: (V_a - V_b) c is projected onto the irrep of the
       ! open orbital c
       if (mode /= 0 .and. gskel .and. bk_kind == 1 .and. no > 0) call sym_columns(nao, no, X(1,kb+1), dV)
       call xc_blocks(nao, Va, V1)
       if (mode == 0) call xc_blocks(nao, Vb, V2)
       deallocate(Va, Vb)
    endif
    e1 = sum(Hb*D)
    ec = 0.5_dp*sum(D*J)
    ex = -0.5_dp*cx_f*(sum(Da*(Kb_ + Ko)) + sum(Db*Kb_))
    E  = enuc_f + e1 + ec + ex + exc
    ecomp = [E, e1, ec, ex, exc, enuc_f]
    if (mode == 0) then
       Fa = Hb + J - cx_f*(Kb_ + Ko) + V1
       Fb = Hb + J - cx_f*Kb_ + V2
       Fc = 0.5_dp*(Fa + Fb)
       D = Fa - Fb
       if (no > 0) call blk_apply(1.0_dp, D, dCO)
    else
       Fc = Hb + J - 0.5_dp*cx_f*(2.0_dp*Kb_ + Ko) + V1
       if (no > 0) then
          call blk_apply(-cx_f, Ko, dCO)
          if (have_xc) then
             allocate(dW(nao,no))
             call blk_cols_so(nao, no, ic(kb+1), dV, dW)
             dCO(1:nao,1:no) = dCO(1:nao,1:no) + dW
             deallocate(dW)
          endif
       endif
    endif
    if (allocated(dV)) deallocate(dV)
    deallocate(D, J, Kb_, Ko, V1, V2)

  contains

    ! Z = f A Y(:,kb+1:ka)
    subroutine blk_apply(f, A, Z)
      real(dp), intent(in)  :: f, A(bk_tot)
      real(dp), intent(out) :: Z(nao,no)
      integer(is) :: k, i, n
      Z = 0.0_dp
      do k = 1, no
         i = ic(kb+k)
         n = bk_n(i)
         call dgemm('N', 'N', n, 1, n, f, A(bk_o(i)+1), n, Y(bk_f(i)+1,kb+k), nao, 0.0_dp, Z(bk_f(i)+1,k), nao)
      enddo
    end subroutine blk_apply

  end subroutine build_roks

!######################################################################
! build_rks: D = 2 Y Y^T; F; returns the energy
!######################################################################
  subroutine build_rks(nao, k, X, Y, ic, E, F, D)

    integer(is), intent(in) :: nao, k, ic(k)
    real(dp), intent(in)    :: X(nao,k), Y(nao,k)
    real(dp), intent(out)   :: E, F(bk_tot), D(bk_tot)

    real(dp), allocatable :: J(:), K1(:), K2(:), V(:), Va(:,:)
    real(dp) :: exc, e1, ec, ex
    integer(is) :: wk

    allocate(J(bk_tot), K1(bk_tot), K2(bk_tot), V(bk_tot))
    call density(nao, k, ic, Y, 2.0_dp, D)
    wk = 0
    if (cx_f /= 0.0_dp) wk = 2
    call coulomb_exchange(nao, D, k, k, X, wk, J, K1, K2)
    exc = 0.0_dp
    V = 0.0_dp
    if (have_xc) then
       allocate(Va(nao,nao))
       call grid_pass_rks(nao, k, X, exc, Va)
       call xc_blocks(nao, Va, V)
       deallocate(Va)
    endif
    ! K[D] = 2 K1
    e1 = sum(Hb*D)
    ec = 0.5_dp*sum(D*J)
    ex = -0.5_dp*cx_f*sum(D*K1)
    E  = enuc_f + e1 + ec + ex + exc
    ecomp = [E, e1, ec, ex, exc, enuc_f]
    F = Hb + J - cx_f*K1 + V
    deallocate(J, K1, K2, V)

  end subroutine build_rks

!######################################################################
! roothaan_ao: PySCF's projector formula (any densities)
!######################################################################
  subroutine roothaan_ao(Fa, Fb, Da, Db, R)

    real(dp), intent(in)  :: Fa(bk_tot), Fb(bk_tot), Da(bk_tot), Db(bk_tot)
    real(dp), intent(out) :: R(bk_tot)

    real(dp), allocatable :: fc(:), pc(:), po(:), pv(:), T(:)
    integer(is) :: i, j
    real(dp) :: t0

    t0 = wall_time()
    allocate(fc(bk_tot), pc(bk_tot), po(bk_tot), pv(bk_tot), T(bk_tot))
    fc = 0.5_dp*(Fa + Fb)
    T = Da - Db
    call blk_mul('N', 'N', 1.0_dp, Db, Sb, 0.0_dp, pc)
    call blk_mul('N', 'N', 1.0_dp, T, Sb, 0.0_dp, po)
    call blk_mul('N', 'N', -1.0_dp, Da, Sb, 0.0_dp, pv)
    do i = 1, bk_num
       do j = 1, bk_n(i)
          pv(bk_o(i)+(j-1)*bk_n(i)+j) = pv(bk_o(i)+(j-1)*bk_n(i)+j) + 1.0_dp
       enddo
    enddo
    R = 0.0_dp
    call sandwich(pc, fc, pc, 0.5_dp)
    call sandwich(po, fc, po, 0.5_dp)
    call sandwich(pv, fc, pv, 0.5_dp)
    call sandwich(po, Fb, pc, 1.0_dp)
    call sandwich(po, Fa, pv, 1.0_dp)
    call sandwich(pv, fc, pc, 1.0_dp)
    call blk_transpose(R, T)
    R = R + T
    deallocate(fc, pc, po, pv, T)
    time_mat = time_mat + wall_time() - t0

  contains

    ! R += f A^T F B
    subroutine sandwich(A, Fm, Bm, f)
      real(dp), intent(in) :: A(bk_tot), Fm(bk_tot), Bm(bk_tot), f
      call blk_mul('N', 'N', 1.0_dp, Fm, Bm, 0.0_dp, T)
      call blk_mul('T', 'N', f, A, T, 1.0_dp, R)
    end subroutine sandwich

  end subroutine roothaan_ao

!######################################################################
! roothaan_short: the same matrix for orbital densities from F_c and
! dCO = (F_a - F_b) C_O; also returns fcmo = C^T F_c C and dmo = C^T dCO
! for the gradient. C: orbitals in blocks, occ(p) the occupation of
! orbital p (counted over the blocks), op(k) the orbital of column k of
! dCO
!######################################################################
  subroutine roothaan_short(nao, C, occ, no, op, Fc, dCO, R, fcmo, dmo)

    integer(is), intent(in) :: nao, no, op(*)
    real(dp), intent(in)    :: C(bk_tot), occ(nao), Fc(bk_tot), dCO(nao,*)
    real(dp), intent(out)   :: R(bk_tot), fcmo(bk_tot), dmo(nao,*)

    real(dp), allocatable :: T(:), SC(:), RM(:)
    integer(is) :: p, k, i, n, o, f, q
    real(dp) :: t0, x

    t0 = wall_time()
    allocate(T(bk_tot), SC(bk_tot), RM(bk_tot))
    call blk_mul('N', 'N', 1.0_dp, Fc, C, 0.0_dp, T)
    call blk_mul('T', 'N', 1.0_dp, C, T, 0.0_dp, fcmo)
    RM = fcmo
    do k = 1, no
       i = bk_of(op(k))
       n = bk_n(i)
       o = bk_o(i)
       f = bk_f(i)
       q = op(k) - f
       dmo(1:nao,k) = 0.0_dp
       call dgemm('T', 'N', n, 1, n, 1.0_dp, C(o+1), n, dCO(f+1,k), nao, 0.0_dp, dmo(f+1,k), nao)
       do p = 1, n
          x = 0.0_dp
          if (abs(occ(f+p) - 2.0_dp) < 1.0e-6_dp) x = -0.5_dp*dmo(f+p,k)
          if (abs(occ(f+p)) < 1.0e-6_dp) x = 0.5_dp*dmo(f+p,k)
          RM(o+(q-1)*n+p) = RM(o+(q-1)*n+p) + x
          RM(o+(p-1)*n+q) = RM(o+(p-1)*n+q) + x
       enddo
    enddo
    call blk_mul('N', 'N', 1.0_dp, Sb, C, 0.0_dp, SC)
    call blk_mul('N', 'N', 1.0_dp, SC, RM, 0.0_dp, T)
    call blk_mul('N', 'T', 1.0_dp, T, SC, 0.0_dp, R)
    deallocate(T, SC, RM)
    time_mat = time_mat + wall_time() - t0

  end subroutine roothaan_short

!######################################################################
! gradient norms (PySCF's get_grad) of the orbitals C (blocks) with
! occupations occ and irreps irr, counted over the blocks; elements
! between irreps are zero (irr matters only in the layout with one
! block)
!######################################################################
  function gnorm_roks_exact(nao, C, occ, irr, Fa, Fb) result(gn)

    integer(is), intent(in) :: nao, irr(nao)
    real(dp), intent(in)    :: C(bk_tot), occ(nao), Fa(bk_tot), Fb(bk_tot)
    real(dp)                :: gn
    real(dp), allocatable   :: T(:), fam(:), fbm(:)
    integer(is) :: i, p, q, pq
    real(dp) :: g

    allocate(T(bk_tot), fam(bk_tot), fbm(bk_tot))
    call blk_mul('N', 'N', 1.0_dp, Fa, C, 0.0_dp, T)
    call blk_mul('T', 'N', 1.0_dp, C, T, 0.0_dp, fam)
    call blk_mul('N', 'N', 1.0_dp, Fb, C, 0.0_dp, T)
    call blk_mul('T', 'N', 1.0_dp, C, T, 0.0_dp, fbm)
    gn = 0.0_dp
    do i = 1, bk_num
       pq = bk_o(i)
       do q = bk_f(i) + 1, bk_f(i) + bk_n(i)
          do p = bk_f(i) + 1, bk_f(i) + bk_n(i)
             pq = pq + 1
             if (irr(p) /= irr(q)) cycle
             g = 0.0_dp
             if (occ(p) < 0.5_dp .and. occ(q) > 0.5_dp) g = g + fam(pq)
             if (occ(p) < 1.5_dp .and. occ(q) > 1.5_dp) g = g + fbm(pq)
             gn = gn + g*g
          enddo
       enddo
    enddo
    gn = sqrt(gn)
    deallocate(T, fam, fbm)

  end function gnorm_roks_exact

  function gnorm_roks_short(nao, occ, irr, no, op, fcmo, dmo) result(gn)

    integer(is), intent(in) :: nao, irr(nao), no, op(*)
    real(dp), intent(in)    :: occ(nao), fcmo(bk_tot), dmo(nao,*)
    real(dp)                :: gn
    integer(is), allocatable :: oslot(:)
    integer(is) :: i, p, q, k, pq
    real(dp) :: g

    allocate(oslot(nao))
    oslot = 0
    do k = 1, no
       oslot(op(k)) = k
    enddo
    gn = 0.0_dp
    do i = 1, bk_num
       pq = bk_o(i)
       do q = bk_f(i) + 1, bk_f(i) + bk_n(i)
          do p = bk_f(i) + 1, bk_f(i) + bk_n(i)
             pq = pq + 1
             if (irr(p) /= irr(q)) cycle
             g = 0.0_dp
             if (occ(p) < 0.5_dp .and. occ(q) > 1.5_dp) then
                g = 2.0_dp*fcmo(pq)                               ! virtual-closed: F_a + F_b
             else if (occ(p) < 0.5_dp .and. oslot(q) > 0) then
                g = fcmo(pq) + 0.5_dp*dmo(p,oslot(q))             ! virtual-open: F_a
             else if (oslot(p) > 0 .and. occ(q) > 1.5_dp) then
                g = fcmo(pq) - 0.5_dp*dmo(q,oslot(p))             ! open-closed: F_b
             endif
             gn = gn + g*g
          enddo
       enddo
    enddo
    gn = sqrt(gn)
    deallocate(oslot)

  end function gnorm_roks_short

  function gnorm_rks(nao, C, occ, irr, F) result(gn)

    integer(is), intent(in) :: nao, irr(nao)
    real(dp), intent(in)    :: C(bk_tot), occ(nao), F(bk_tot)
    real(dp)                :: gn
    real(dp), allocatable   :: T(:), fm(:)
    integer(is) :: i, p, q, pq

    allocate(T(bk_tot), fm(bk_tot))
    call blk_mul('N', 'N', 1.0_dp, F, C, 0.0_dp, T)
    call blk_mul('T', 'N', 1.0_dp, C, T, 0.0_dp, fm)
    gn = 0.0_dp
    do i = 1, bk_num
       pq = bk_o(i)
       do q = bk_f(i) + 1, bk_f(i) + bk_n(i)
          do p = bk_f(i) + 1, bk_f(i) + bk_n(i)
             pq = pq + 1
             if (irr(p) /= irr(q)) cycle
             if (occ(p) < 0.5_dp .and. occ(q) > 0.5_dp) gn = gn + 4.0_dp*fm(pq)**2
          enddo
       enddo
    enddo
    gn = sqrt(gn)
    deallocate(T, fm)

  end function gnorm_rks

end module scf_fock
