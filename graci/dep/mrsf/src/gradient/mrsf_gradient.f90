!**********************************************************************
! mrsf_gradient: MO-space density-fitted kernels for the analytic
! RO-MRSF-TDDFT nuclear gradient
!
! All quantities are in the local layouts of the energy code:
!   holes     i in H = C + [O1,O2]   (nocca),  particles a in P = [O1,O2] + V (nvirb)
!   B^Q_{HH} = BooQ(nocca,nocca,naux), B^Q_{HP} = Bhp(nocca,nvirb,naux),
!   B^Q_{PP} = paired planes Bvv (+ Dall diagonals) of the energy code.
! "Families" are the B-space three-index densities
!   Gamma~^Q = [HH: Ghh(:,:,Q)] + [HP+PH: F(:,:,Q), both orientations
!   summed] + [PP: Yf^Q X~^T + X~ Yf^Q^T],
! from which the gradient driver forms Gamma^P = L^-T Gamma~ and
! gamma = L^-T g L^-1 with g = <B^Q, Gamma~^Q'>.
! The gradient path requires double-precision integral storage.
! With the integrals in symmetry blocks every routine hands over to its
! counterpart in mrsf_sgrad; Bhp and BooQ are not allocated then.
!**********************************************************************
module mrsf_gradient

  use mrsf_constants
  use mrsf_global
  use mrsf_io
  use mrsf_space
  use mrsf_kernels, only: ensure_work, plane_apply, exchange_contract, coulomb_pp
  use mrsf_etensor, only: etensor_kx, etensor_ready, etensor_nfc
  use mrsf_sblocks, only: sb_ready
  use mrsf_sexch, only: sx_add_kx
  use mrsf_sgrad, only: sg_bso, sg_booq, sg_jq, sg_jblocks, sg_gfock, sg_state, sg_finish, sg_reffam, &
       sg_bvec, sg_bdot

  implicit none

  real(dp), allocatable :: Bhp(:,:,:)    ! (nocca,nvirb,naux)  B^Q_{Hmap(i),Pmap(a)}
  real(dp), allocatable :: BooQ(:,:,:)   ! (nocca,nocca,naux)  plane-contiguous B^Q_{HH}
  logical               :: grad_ready = .false.
  integer(is)           :: grad_nload = -1     ! integral load the blocks belong to

contains

!######################################################################
! grad_init: second streaming pass over the Ao2mo file collecting the
! hole-particle block, plus the plane-contiguous hole-hole copy
!######################################################################
  subroutine grad_init(fname, ierr)

    character(len=*), intent(in) :: fname
    integer(is), intent(out)     :: ierr

    integer(is)           :: unit, dims(2), nrec, cpr, irec, c0, c1, ncol
    integer(is)           :: n_ij, ip, iq, ij, k, i, a, i2, a2, Q, blk, Ql
    integer(is), allocatable :: ptab(:), qtab(:)
    real(dp), allocatable :: buf(:,:)
    logical               :: exists
    real(dp)              :: t0

    ierr = 0
    t0 = wall_time()
    if (.not. ints_loaded) then
       ierr = 1; return
    endif
    if (store_sp) then
       ierr = 2; return
    endif
    ! the blocks of the loaded integral set are kept across sections
    if (grad_ready .and. grad_nload == nload) then
       if (verbose) write(6,'(/,2x,a)') 'MRSF gradient blocks already loaded: reusing them'
       return
    endif

    call grad_free()
    if (sb_ready) then
       grad_ready = .true.
       grad_nload = nload
       return
    endif
    allocate(Bhp(nocca,nvirb,naux), source=0.0_dp)
    allocate(BooQ(nocca,nocca,naux), source=0.0_dp)

    ! plane-contiguous copy of the Q-blocked hole-hole integrals
    do Q = 1, naux
       blk = (Q-1)/nQ + 1
       Ql  = Q - (blk-1)*nQ
       BooQ(:,:,Q) = Boo(Ql,:,:,blk)
    enddo

    if (allocated(Bcv)) then
       ! the hole-particle block from the resident blocks (C -> V sets)
       call bhp_from_blocks()
    else
       inquire(file=trim(fname), exist=exists)
       if (.not. exists) then
          ierr = 3; return
       endif
       ! pair tables (1-based, p >= q, ij = p(p-1)/2 + q)
       n_ij = nmo*(nmo+1)/2
       allocate(ptab(n_ij), qtab(n_ij))
       ij = 0
       do ip = 1, nmo
          do iq = 1, ip
             ij = ij + 1
             ptab(ij) = ip
             qtab(ij) = iq
          enddo
       enddo
       call freeunit(unit)
       open(unit, file=trim(fname), form='unformatted', status='old')
       read(unit) dims(1)
       read(unit) dims(2)
       if (dims(1) /= naux .or. dims(2) /= n_ij) then
          close(unit); ierr = 4; return
       endif
       read(unit) nrec
       read(unit) cpr
       allocate(buf(naux,cpr))
       do irec = 1, nrec
          c0   = (irec-1)*cpr + 1
          c1   = min(irec*cpr, n_ij)
          ncol = c1 - c0 + 1
          read(unit) buf(1:naux, 1:ncol)
          !$omp parallel do private(ij, ip, iq, i, a, i2, a2)
          do k = 1, ncol
             ij = c0 + k - 1
             ip = ptab(ij); iq = qtab(ij)
             i = Hinv(ip); a = Pinv(iq)
             if (i > 0 .and. a > 0) Bhp(i,a,:) = buf(:,k)
             i2 = Hinv(iq); a2 = Pinv(ip)
             if (i2 > 0 .and. a2 > 0) Bhp(i2,a2,:) = buf(:,k)
          enddo
          !$omp end parallel do
       enddo
       close(unit)
       deallocate(buf, ptab, qtab)
    endif

    grad_ready = .true.
    grad_nload = nload
    if (verbose) write(6,'(/,2x,a,f10.2,a,f8.3,a)') 'MRSF gradient blocks loaded in ', &
         wall_time() - t0, ' s (Bhp ', 8.0_dp*nocca*nvirb*naux/1.0e9_dp, ' GB)'

  end subroutine grad_init

  subroutine bhp_from_blocks()

    ! Bhp(i,a,Q) = B^Q_{i a} for i in H = [C, O1, O2], a in P = [O1, O2, V]
    ! from Bcv (C rows), Boo (SOMO-SOMO) and Bvo (SOMO-V)
    integer(is) :: i, a, Q, x, y, blk, Ql

    !$omp parallel do private(i, a, x, y, blk, Ql)
    do Q = 1, naux
       blk = (Q-1)/nQ + 1
       Ql  = Q - (blk-1)*nQ
       do i = 1, nC
          do a = 1, nvirb
             Bhp(i,a,Q) = Bcv(a,i,Q)
          enddo
       enddo
       do x = 1, 2
          do y = 1, 2
             Bhp(nC+x,y,Q) = Boo(Ql,nC+x,nC+y,blk)
          enddo
          do a = 3, nvirb
             Bhp(nC+x,a,Q) = Bvo(Q,a-2,x)
          enddo
       enddo
    enddo
    !$omp end parallel do

  end subroutine bhp_from_blocks

  subroutine grad_free()
    if (allocated(Bhp)) deallocate(Bhp)
    if (allocated(BooQ)) deallocate(BooQ)
    grad_ready = .false.
    grad_nload = -1
  end subroutine grad_free

!######################################################################
! grad_bso: B^Q_{p,O_x} for all MOs p (for the pairing terms)
!######################################################################
  subroutine grad_bso(Bso)

    real(dp), intent(out) :: Bso(naux,nmo,2)
    integer(is) :: x, p, hO

    if (sb_ready) then
       call sg_bso(Bso)
       return
    endif
    do x = 1, 2
       hO = nC + x
       do p = 1, nmo
          if (Hinv(p) > 0) then
             Bso(:,p,x) = BooQ(Hinv(p),hO,:)
          else
             Bso(:,p,x) = Bhp(hO,Pinv(p),:)
          endif
       enddo
    enddo

  end subroutine grad_bso

!######################################################################
! kx_pp_hh: S(:,:,v) += scale * sum_Q B^Q_PP Z(:,:,v) B^Q_HH
! (the sigma exchange kernel with a general particle-hole matrix)
!######################################################################
  subroutine kx_pp_hh(nvec, scale, Z, S)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: scale
    real(dp), intent(in)    :: Z(nvirb,nocca,nvec)
    real(dp), intent(inout) :: S(nvirb,nocca,nvec)

    if (sb_ready) then
       call sx_add_kx(nvec, scale, Z, S)
    else if (use_etensor .and. etensor_ready .and. etensor_nfc == 0) then
       call etensor_kx(nvec, scale, Z, S)
    else
       call exchange_contract(nvec, scale, Z, S)
    endif

  end subroutine kx_pp_hh

!######################################################################
! gfock: Coulomb and exchange parts of the spin Fock response
!   G^s[D] = J[D^a + D^b] - cx K[D^s]
! for the symmetric MO densities
!   D^a = Ahh (on HxH) + Za (on PxH) + Za^T (on HxP)
!   D^b =                Zb (on PxH) + Zb^T (on HxP)
! plus an externally supplied Coulomb vector jq_add (e.g. of a PP
! density).  Outputs on the HP blocks (i in H, a in P) and, if wanted,
! the HH blocks.  flags bits: 1 Ahh, 2 Za, 4 Zb, 8 jq_add, 16 want HP,
! 32 want HH.
!######################################################################
  subroutine gfock(nvec, cx, flags, Ahh, Za, Zb, jq_add, Ghpa, Ghpb, Ghha, Ghhb)

    integer(is), intent(in) :: nvec, flags
    real(dp), intent(in)    :: cx
    real(dp), intent(in)    :: Ahh(nocca,nocca,nvec), Za(nvirb,nocca,nvec), &
                               Zb(nvirb,nocca,nvec), jq_add(naux,nvec)
    real(dp), intent(out)   :: Ghpa(nocca,nvirb,nvec), Ghpb(nocca,nvirb,nvec), &
                               Ghha(nocca,nocca,nvec), Ghhb(nocca,nocca,nvec)

    logical :: hasA, hasZa, hasZb, hasJ, wantHP, wantHH
    integer(is) :: v, Q, i, a
    real(dp), allocatable :: jq(:,:), ZT(:,:,:), JHP(:,:,:), JHH(:,:,:)
    real(dp), allocatable :: KaHP(:,:,:), KbHP(:,:,:), KaHH(:,:,:), KbHH(:,:,:)
    real(dp), allocatable :: W1(:,:), W2(:,:), Sz(:,:,:)

    if (sb_ready) then
       call sg_gfock(nvec, cx, flags, Ahh, Za, Zb, jq_add, Ghpa, Ghpb, Ghha, Ghhb)
       return
    endif
    hasA   = iand(flags, 1_is) /= 0
    hasZa  = iand(flags, 2_is) /= 0
    hasZb  = iand(flags, 4_is) /= 0
    hasJ   = iand(flags, 8_is) /= 0
    wantHP = iand(flags, 16_is) /= 0
    wantHH = iand(flags, 32_is) /= 0

    allocate(jq(naux,nvec), source=0.0_dp)
    allocate(ZT(nocca,nvirb,nvec), source=0.0_dp)

    ! Coulomb vector j^Q = sum_pq B^Q_pq D_pq
    if (hasA) call dgemm('T','N', naux, nvec, nocca*nocca, 1.0_dp, BooQ, nocca*nocca, &
         Ahh, nocca*nocca, 1.0_dp, jq, naux)
    if (hasZa .or. hasZb) then
       do v = 1, nvec
          do a = 1, nvirb
             do i = 1, nocca
                ZT(i,a,v) = 0.0_dp
                if (hasZa) ZT(i,a,v) = ZT(i,a,v) + Za(a,i,v)
                if (hasZb) ZT(i,a,v) = ZT(i,a,v) + Zb(a,i,v)
             enddo
          enddo
       enddo
       call dgemm('T','N', naux, nvec, nocca*nvirb, 2.0_dp, Bhp, nocca*nvirb, &
            ZT, nocca*nvirb, 1.0_dp, jq, naux)
    endif
    if (hasJ) jq = jq + jq_add

    ! Coulomb matrices on the HP / HH blocks
    allocate(JHP(nocca,nvirb,nvec), source=0.0_dp)
    allocate(JHH(nocca,nocca,nvec), source=0.0_dp)
    if (wantHP) call dgemm('N','N', nocca*nvirb, nvec, naux, 1.0_dp, Bhp, nocca*nvirb, &
         jq, naux, 0.0_dp, JHP, nocca*nvirb)
    if (wantHH) call dgemm('N','N', nocca*nocca, nvec, naux, 1.0_dp, BooQ, nocca*nocca, &
         jq, naux, 0.0_dp, JHH, nocca*nocca)

    ! exchange matrices
    allocate(KaHP(nocca,nvirb,nvec), KbHP(nocca,nvirb,nvec), source=0.0_dp)
    allocate(KaHH(nocca,nocca,nvec), KbHH(nocca,nocca,nvec), source=0.0_dp)
    allocate(W1(nocca,nocca), W2(nocca,nocca))

    if (hasA) then
       do v = 1, nvec
          do Q = 1, naux
             ! W1 = B^Q_HH Ahh
             call dgemm('N','N', nocca, nocca, nocca, 1.0_dp, BooQ(1,1,Q), nocca, &
                  Ahh(1,1,v), nocca, 0.0_dp, W1, nocca)
             if (wantHP) call dgemm('N','N', nocca, nvirb, nocca, 1.0_dp, W1, nocca, &
                  Bhp(1,1,Q), nocca, 1.0_dp, KaHP(1,1,v), nocca)
             if (wantHH) call dgemm('N','N', nocca, nocca, nocca, 1.0_dp, W1, nocca, &
                  BooQ(1,1,Q), nocca, 1.0_dp, KaHH(1,1,v), nocca)
          enddo
       enddo
    endif

    ! PH part of Z (D_{a i} = Z(a,i)):  sum_Q (B^Q_HP Z) B^Q_HP   /  (B^Q_HP Z) B^Q_HH (+ h.c.)
    if (hasZa .or. hasZb) then
       do v = 1, nvec
          do Q = 1, naux
             if (hasZa) then
                call dgemm('N','N', nocca, nocca, nvirb, 1.0_dp, Bhp(1,1,Q), nocca, &
                     Za(1,1,v), nvirb, 0.0_dp, W2, nocca)
                if (wantHP) call dgemm('N','N', nocca, nvirb, nocca, 1.0_dp, W2, nocca, &
                     Bhp(1,1,Q), nocca, 1.0_dp, KaHP(1,1,v), nocca)
                if (wantHH) then
                   call dgemm('N','N', nocca, nocca, nocca, 1.0_dp, W2, nocca, &
                        BooQ(1,1,Q), nocca, 1.0_dp, KaHH(1,1,v), nocca)
                   call dgemm('T','T', nocca, nocca, nocca, 1.0_dp, BooQ(1,1,Q), nocca, &
                        W2, nocca, 1.0_dp, KaHH(1,1,v), nocca)
                endif
             endif
             if (hasZb) then
                call dgemm('N','N', nocca, nocca, nvirb, 1.0_dp, Bhp(1,1,Q), nocca, &
                     Zb(1,1,v), nvirb, 0.0_dp, W2, nocca)
                if (wantHP) call dgemm('N','N', nocca, nvirb, nocca, 1.0_dp, W2, nocca, &
                     Bhp(1,1,Q), nocca, 1.0_dp, KbHP(1,1,v), nocca)
                if (wantHH) then
                   call dgemm('N','N', nocca, nocca, nocca, 1.0_dp, W2, nocca, &
                        BooQ(1,1,Q), nocca, 1.0_dp, KbHH(1,1,v), nocca)
                   call dgemm('T','T', nocca, nocca, nocca, 1.0_dp, BooQ(1,1,Q), nocca, &
                        W2, nocca, 1.0_dp, KbHH(1,1,v), nocca)
                endif
             endif
          enddo
       enddo
       ! HP part of Z (D_{i a} = Z(a,i)):  [sum_Q B^Q_PP Z B^Q_HH]^T on HP
       if (wantHP) then
          allocate(Sz(nvirb,nocca,nvec))
          if (hasZa) then
             Sz = 0.0_dp
             call kx_pp_hh(nvec, 1.0_dp, Za, Sz)
             do v = 1, nvec
                KaHP(:,:,v) = KaHP(:,:,v) + transpose(Sz(:,:,v))
             enddo
          endif
          if (hasZb) then
             Sz = 0.0_dp
             call kx_pp_hh(nvec, 1.0_dp, Zb, Sz)
             do v = 1, nvec
                KbHP(:,:,v) = KbHP(:,:,v) + transpose(Sz(:,:,v))
             enddo
          endif
          deallocate(Sz)
       endif
    endif

    if (wantHP) then
       Ghpa = JHP - cx*KaHP
       Ghpb = JHP - cx*KbHP
    endif
    if (wantHH) then
       Ghha = JHH - cx*KaHH
       Ghhb = JHH - cx*KbHH
    endif

    deallocate(jq, ZT, JHP, JHH, KaHP, KbHP, KaHH, KbHH, W1, W2)

  end subroutine gfock

!######################################################################
! jblocks: J_pq = sum_Q B^Q_pq jq(Q) on the HH, HP and PP blocks for a
! set of auxiliary vectors
!######################################################################
  subroutine jblocks(nvec, jq, JHH, JHP, JPP)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: jq(naux,nvec)
    real(dp), intent(out)   :: JHH(nocca,nocca,nvec), JHP(nocca,nvirb,nvec), &
                               JPP(nvirb,nvirb,nvec)

    if (sb_ready) then
       call sg_jblocks(nvec, jq, JHH, JHP, JPP)
       return
    endif
    call dgemm('N','N', nocca*nocca, nvec, naux, 1.0_dp, BooQ, nocca*nocca, &
         jq, naux, 0.0_dp, JHH, nocca*nocca)
    call dgemm('N','N', nocca*nvirb, nvec, naux, 1.0_dp, Bhp, nocca*nvirb, &
         jq, naux, 0.0_dp, JHP, nocca*nvirb)
    call coulomb_pp(nvec, jq, JPP)

  end subroutine jblocks

!######################################################################
! grad_state: per-state exchange-channel quantities in one pass over
! the Q-blocks, for a state with the exchange energy -cx sum_m K[X_m]
! (m = 1..nset; one matrix X~ for MRSF, one per set for CV-MRSF):
!   T_m^Q = B^Q_PP X_m,  U^Q = sum_m X_m^T T_m^Q,  Y_m^Q = X_m B^Q_HH,
!   S_m^Q = B^Q_HP X_m
!   LaH = -2cx sum_Q B^Q_HH U^Q,     LaP = -2cx sum_Q (B^Q_HP)^T U^Q
!   LbH = -2cx sum_Qm S_m^Q (Y_m^Q)^T,  LbP = -2cx sum_Qm T_m^Q (Y_m^Q)^T
!   Ghh^Q = -cx/2 U^Q,  Yf_m^Q = -cx/4 Y_m^Q + dqf(Q)/4 X_m
!   (dqf: Coulomb vector of the density whose J pair with sum X_m X_m^T
!   enters the families, the reference d^Q for MRSF; dq returns the
!   reference d^Q)
!   gpp(Q,Q') = 2 sum_m sum_aj T_m^Q_aj Yf_m^Q'_aj
! Exchange matrices of the densities sum_m X_m 1_s X_m^T, s = 1: all
! columns, s = 2: the two SOMO columns:
!   KT_HP(s) = sum_Qm S_m^Q 1_s (T_m^Q)^T,  KT_HH(s) = sum_Qm S_m^Q 1_s (S_m^Q)^T
! and Coulomb vectors of the pairs of columns:
!   jC(Q,m,n)   = sum_{a, j in C} T_m^Q_aj X_n_aj
!   jO(Q,x,y,m) = sum_a T_m^Q_{a,O_x} X_m_{a,O_y}
!######################################################################
  subroutine grad_state(nset, cx, dqf, Xt, LaH, LaP, LbH, LbP, Ghh, Fhp, Yf, Sq, gpp, &
       KT_HP, KT_HH, jC, jO, dq)

    integer(is), intent(in) :: nset
    real(dp), intent(in)  :: cx, dqf(naux), Xt(nvirb,nocca,nset)
    real(dp), intent(out) :: dq(naux)
    real(dp), intent(out) :: LaH(nocca,nocca), LaP(nvirb,nocca), LbH(nocca,nvirb), &
                             LbP(nvirb,nvirb)
    real(dp), intent(out) :: Ghh(nocca,nocca,naux), Fhp(nocca,nvirb,naux), &
                             Yf(nvirb,nocca,naux,nset), Sq(nocca,nocca,naux,nset), gpp(naux,naux)
    real(dp), intent(out) :: KT_HP(nocca,nvirb,2), KT_HH(nocca,nocca,2), jC(naux,nset,nset), &
                             jO(naux,2,2,nset)

    integer(is)           :: blk, Q0, Ql, Q, kk, k, j, ldT, nQb, p, m, n, x, y, ncol, nph1
    real(dp), allocatable :: dd(:), U(:,:,:), Tc(:,:,:), S1(:,:,:), jT(:)
    real(dp), external    :: ddot

    ! Coulomb vector of the reference density: d^Q = sum_p B^Q_pp occ_p
    do Q = 1, naux
       dq(Q) = 0.0_dp
       do p = 1, nmo
          dq(Q) = dq(Q) + Dall(Q,p)*occ(p)
       enddo
    enddo
    if (sb_ready) then
       call sg_state(nset, cx, dqf, Xt, LaH, LaP, LbH, LbP, Ghh, Fhp, Yf, Sq, gpp, KT_HP, KT_HH, jC, jO)
       return
    endif

    call ensure_work(nset)
    ldT  = nvirb*nQ
    ncol = nocca*nset
    nph1 = nvirb*nocca
    allocate(dd(nvirb), U(nocca,nocca,nQ), Tc(nvirb,nocca,nQ), S1(nocca,nocca,nset), jT(naux))

    ! Yf_m^Q = -cx/4 X_m B^Q_HH for all Q in one dgemm
    do m = 1, nset
       call dgemm('N','N', nvirb, nocca*naux, nocca, -0.25_dp*cx, Xt(1,1,m), nvirb, BooQ, nocca, &
            0.0_dp, Yf(1,1,1,m), nvirb)
    enddo
    ! S_m^Q = B^Q_HP X_m
    LbH = 0.0_dp; KT_HH = 0.0_dp
    do Q = 1, naux
       call dgemm('N','N', nocca, ncol, nvirb, 1.0_dp, Bhp(1,1,Q), nocca, Xt, nvirb, &
            0.0_dp, S1, nocca)
       call dgemm('N','T', nocca, nocca, ncol, 1.0_dp, S1, nocca, S1, nocca, 1.0_dp, KT_HH, nocca)
       do m = 1, nset
          Sq(:,:,Q,m) = S1(:,:,m)
          call dgemm('N','T', nocca, nvirb, nocca, 8.0_dp, S1(1,1,m), nocca, Yf(1,1,Q,m), nvirb, &
               1.0_dp, LbH, nocca)
          call dgemm('N','T', nocca, nocca, 2_is, 1.0_dp, S1(1,nC+1,m), nocca, S1(1,nC+1,m), nocca, &
               1.0_dp, KT_HH(1,1,2), nocca)
       enddo
    enddo

    LaH = 0.0_dp; LaP = 0.0_dp; LbP = 0.0_dp; KT_HP = 0.0_dp; gpp = 0.0_dp
    Fhp = 0.0_dp; jC = 0.0_dp; jO = 0.0_dp

    do blk = 1, nblk
       Q0  = (blk-1)*nQ
       nQb = min(nQ, naux - Q0)
       ! T_m^Q = B^Q_PP X_m into Twork(:,Ql,:,m)
       if (vv_full) then
          do Ql = 1, nQb
             call dgemm('N','N', nvirb, ncol, nvirb, 1.0_dp, Bvv(1,1,Q0+Ql), nvirb, &
                  Xt, nvirb, 0.0_dp, Twork(1,Ql,1,1), ldT)
          enddo
       else
          do kk = 1, npblk
             k = (blk-1)*npblk + kk
             if (k > nplane) exit
             Q  = 2*k - 1
             Ql = 2*kk - 1
             call plane_apply(ncol, Bvv(1,1,k), Xt, Q, Ql, ldT, dd)
          enddo
       endif
       U = 0.0_dp
       do m = 1, nset
          !$omp parallel do private(Ql, j)
          do Ql = 1, nQb
             do j = 1, nocca
                Tc(:,j,Ql) = Twork(:,Ql,j,m)
             enddo
          enddo
          !$omp end parallel do
          call dgemm('T','N', nocca, nocca*nQb, nvirb, 1.0_dp, Xt(1,1,m), nvirb, Tc, nvirb, &
               1.0_dp, U, nocca)
          call dgemm('N','T', nvirb, nvirb, nocca*nQb, 8.0_dp, Tc, nvirb, Yf(1,1,Q0+1,m), nvirb, &
               1.0_dp, LbP, nvirb)
          call dgemm('N','T', nocca, nvirb, nocca*nQb, 1.0_dp, Sq(1,1,Q0+1,m), nocca, Tc, nvirb, &
               1.0_dp, KT_HP, nocca)
          ! gpp(Q0+1:Q0+nQb, :) += 2 sum_aj T_m^Q_aj Yf_m^Q'_aj
          call dgemm('T','N', nQb, naux, nph1, 2.0_dp, Tc, nph1, Yf(1,1,1,m), nph1, &
               1.0_dp, gpp(Q0+1,1), naux)
          do n = 1, m
             if (nC > 0) call dgemv('T', nvirb*nC, nQb, 1.0_dp, Tc, nph1, Xt(1,1,n), 1_is, 0.0_dp, &
                  jC(Q0+1,m,n), 1_is)
          enddo
          do Ql = 1, nQb
             call dgemm('N','T', nocca, nvirb, 2_is, 1.0_dp, Sq(1,nC+1,Q0+Ql,m), nocca, Tc(1,nC+1,Ql), nvirb, &
                  1.0_dp, KT_HP(1,1,2), nocca)
             do y = 1, 2
                do x = 1, 2
                   jO(Q0+Ql,x,y,m) = ddot(nvirb, Tc(1,nC+x,Ql), 1_is, Xt(1,nC+y,m), 1_is)
                enddo
             enddo
          enddo
       enddo
       do Ql = 1, nQb
          Q = Q0 + Ql
          Ghh(:,:,Q) = -0.5_dp*cx*U(:,:,Ql)
          call dgemm('N','N', nocca, nocca, nocca, -2.0_dp*cx, BooQ(1,1,Q), nocca, U(1,1,Ql), nocca, &
               1.0_dp, LaH, nocca)
          call dgemm('T','N', nvirb, nocca, nocca, -2.0_dp*cx, Bhp(1,1,Q), nocca, U(1,1,Ql), nocca, &
               1.0_dp, LaP, nvirb)
       enddo
    enddo
    do m = 1, nset
       do n = 1, m-1
          jC(:,n,m) = jC(:,m,n)
       enddo
    enddo

    ! the Coulomb pair with the external vector
    if (any(dqf /= 0.0_dp)) then
       jT = 0.0_dp
       do m = 1, nset
          jT = jT + jC(:,m,m) + jO(:,1,1,m) + jO(:,2,2,m)
       enddo
       !$omp parallel do private(Q, m)
       do Q = 1, naux
          gpp(:,Q) = gpp(:,Q) + 0.5_dp*dqf(Q)*jT
          do m = 1, nset
             Yf(:,:,Q,m) = Yf(:,:,Q,m) + 0.25_dp*dqf(Q)*Xt(:,:,m)
          enddo
       enddo
       !$omp end parallel do
    endif

    deallocate(dd, U, Tc, S1, jT)

  end subroutine grad_state

!######################################################################
! grad_finish: z-dependent and mean-field contributions to the families
! and the metric matrix g, for the state densities
!   T^a = Ta (on HxH, including the HxH part of T^b) + sum_m X_m w_a X_m^T,
!   T^b = sum_m X_m w_b X_m^T
! and the particle-hole densities sym(Za), sym(Zb).
! wpp(c,r): weight of the columns c (1 C, 2 SOMOs) of X_m in the exchange
! with the occupied orbitals r: wpp(:,1) = w_a + w_b (rows C),
! wpp(:,2) = w_a (rows SOMO); jT: Coulomb vector of sum_m X_m (w_a + w_b) X_m^T.
!   pq(Q) = sum_HH B^Q.Ta + jT(Q) + 2 sum_HP B^Q.(Za+Zb)       (Coulomb vector of P_t)
!   J-type:  Ghh += dq/2 Ta + pq/2 diag(occ_H),  Fhp += dq (Za+Zb)^T
!   K-type (alpha, D^a = 1_H):
!        Ghh += -cx/2 [Ta B^Q_HH + B^Q_HH Ta + Za^T B^Q_HP^T + B^Q_HP Za]
!        Fhp += -cx   [B^Q_HH Za^T]
!   K-type (beta, D^b = 1_C; 1_C on the side of the occupied orbital):
!        Ghh += -cx/2 [Zb^T B^Q_HP^T 1_C + 1_C B^Q_HP Zb]
!        Fhp += -cx 1_C [B^Q_HH Zb^T]
!   K-type (X_m, both spins):  Fhp(i,a) += -cx sum_mj S_m^Q(i,j) wpp(j,i) X_m(a,j)
!   g(Q,Q') = sum_HH B^Q Ghh^Q' + sum_HP B^Q Fhp^Q' + gpp(Q,Q')
!######################################################################
  subroutine grad_finish(nset, cx, dq, jT, Ta, Xt, wpp, Za, Zb, Sq, occH, Ghh, Fhp, gpp, g, pq)

    integer(is), intent(in) :: nset
    real(dp), intent(in)    :: cx, dq(naux), jT(naux), Ta(nocca,nocca), Xt(nvirb,nocca,nset), wpp(2,2)
    real(dp), intent(in)    :: Za(nvirb,nocca), Zb(nvirb,nocca), Sq(nocca,nocca,naux,nset)
    real(dp), intent(in)    :: occH(nocca)
    real(dp), intent(inout) :: Ghh(nocca,nocca,naux), Fhp(nocca,nvirb,naux)
    real(dp), intent(in)    :: gpp(naux,naux)
    real(dp), intent(out)   :: g(naux,naux), pq(naux)

    integer(is)           :: Q, i, j, a, m
    real(dp), allocatable :: ZT(:,:), ZaT(:,:), ZbT(:,:), W(:,:), Wb(:,:), WF(:,:)

    if (sb_ready) then
       call sg_finish(nset, cx, dq, jT, Ta, Xt, wpp, Za, Zb, Sq, occH, Ghh, Fhp, gpp, g, pq)
       return
    endif
    allocate(ZT(nocca,nvirb), ZaT(nocca,nvirb), ZbT(nocca,nvirb))
    allocate(W(nocca,nocca), Wb(nocca,nocca), WF(nocca,nvirb))
    ZaT = transpose(Za); ZbT = transpose(Zb); ZT = ZaT + ZbT

    ! Coulomb vector of the relaxed density
    call dgemv('T', nocca*nocca, naux, 1.0_dp, BooQ, nocca*nocca, Ta, 1_is, 0.0_dp, pq, 1_is)
    call dgemv('T', nocca*nvirb, naux, 2.0_dp, Bhp, nocca*nvirb, ZT, 1_is, 1.0_dp, pq, 1_is)
    pq = pq + jT

    do Q = 1, naux
       ! J-type pieces
       Ghh(:,:,Q) = Ghh(:,:,Q) + 0.5_dp*dq(Q)*Ta
       do i = 1, nocca
          Ghh(i,i,Q) = Ghh(i,i,Q) + 0.5_dp*pq(Q)*occH(i)
       enddo
       Fhp(:,:,Q) = Fhp(:,:,Q) + dq(Q)*ZT
       ! alpha mean-field exchange: Ta B_HH + B_HH Ta
       call dgemm('N','N', nocca, nocca, nocca, 1.0_dp, Ta, nocca, BooQ(1,1,Q), nocca, 0.0_dp, W, nocca)
       Ghh(:,:,Q) = Ghh(:,:,Q) - 0.5_dp*cx*(W + transpose(W))
       ! B_HP Za (+ transpose)
       call dgemm('N','N', nocca, nocca, nvirb, 1.0_dp, Bhp(1,1,Q), nocca, Za, nvirb, 0.0_dp, W, nocca)
       Ghh(:,:,Q) = Ghh(:,:,Q) - 0.5_dp*cx*(W + transpose(W))
       ! Fhp += -cx B_HH Za^T
       call dgemm('N','N', nocca, nvirb, nocca, -cx, BooQ(1,1,Q), nocca, ZaT, nocca, 1.0_dp, Fhp(1,1,Q), nocca)
       ! beta mean-field exchange: the rows of B_HP Zb and B_HH Zb^T are core orbitals
       call dgemm('N','N', nocca, nocca, nvirb, 1.0_dp, Bhp(1,1,Q), nocca, Zb, nvirb, 0.0_dp, Wb, nocca)
       Wb(nC+1:,:) = 0.0_dp
       Ghh(:,:,Q) = Ghh(:,:,Q) - 0.5_dp*cx*(Wb + transpose(Wb))
       call dgemm('N','N', nocca, nvirb, nocca, 1.0_dp, BooQ(1,1,Q), nocca, ZbT, nocca, 0.0_dp, WF, nocca)
       WF(nC+1:,:) = 0.0_dp
       ! exchange of the densities of the amplitudes
       do m = 1, nset
          do j = 1, nocca
             W(1:nC,j)  = Sq(1:nC,j,Q,m)*wpp(merge(1,2,j <= nC),1)
             W(nC+1:,j) = Sq(nC+1:,j,Q,m)*wpp(merge(1,2,j <= nC),2)
          enddo
          call dgemm('N','T', nocca, nvirb, nocca, 1.0_dp, W, nocca, Xt(1,1,m), nvirb, 1.0_dp, WF, nocca)
       enddo
       do a = 1, nvirb
          Fhp(:,a,Q) = Fhp(:,a,Q) - cx*WF(:,a)
       enddo
    enddo

    ! metric matrix
    call dgemm('T','N', naux, naux, nocca*nocca, 1.0_dp, BooQ, nocca*nocca, Ghh, nocca*nocca, &
         0.0_dp, g, naux)
    call dgemm('T','N', naux, naux, nocca*nvirb, 1.0_dp, Bhp, nocca*nvirb, Fhp, nocca*nvirb, &
         1.0_dp, g, naux)
    g = g + gpp

    deallocate(ZT, ZaT, ZbT, W, Wb, WF)

  end subroutine grad_finish

!######################################################################
! grad_reffam: B-space families of the ROKS reference two-electron
! energy  E = 1/2 (D_t J[D_t]) - cx/2 sum_s (D^s K[D^s]):
!   Ghh^Q = dq(Q)/2 diag(occ_H) - cx/2 [B^Q_HH + B^Q_CC]   (alpha: 1_H, beta: 1_C)
!   g(Q,Q') = sum_HH B^Q Ghh^Q'
!######################################################################
  subroutine grad_reffam(cx, dq, occH, Ghh, g)

    real(dp), intent(in)  :: cx, dq(naux), occH(nocca)
    real(dp), intent(out) :: Ghh(nocca,nocca,naux), g(naux,naux)
    integer(is) :: Q, i, j

    if (sb_ready) then
       call sg_reffam(cx, dq, occH, Ghh, g)
       return
    endif
    do Q = 1, naux
       Ghh(:,:,Q) = -0.5_dp*cx*BooQ(:,:,Q)
       do j = 1, nC
          do i = 1, nC
             Ghh(i,j,Q) = Ghh(i,j,Q) - 0.5_dp*cx*BooQ(i,j,Q)
          enddo
       enddo
       do i = 1, nocca
          Ghh(i,i,Q) = Ghh(i,i,Q) + 0.5_dp*dq(Q)*occH(i)
       enddo
    enddo
    call dgemm('T','N', naux, naux, nocca*nocca, 1.0_dp, BooQ, nocca*nocca, Ghh, nocca*nocca, &
         0.0_dp, g, naux)

  end subroutine grad_reffam

!######################################################################
! grad_dq: Coulomb vector of a diagonal MO density, dq(Q) = sum_p B^Q_pp occ_p
!######################################################################
  subroutine grad_dq(occ1, dq)

    real(dp), intent(in)  :: occ1(nmo)
    real(dp), intent(out) :: dq(naux)

    call dgemv('N', naux, nmo, 1.0_dp, Dall, naux, occ1, 1_is, 0.0_dp, dq, 1_is)

  end subroutine grad_dq

!######################################################################
! grad_booq: copy of the hole-hole block B^Q_hh' (nocca, nocca, naux)
!######################################################################
  subroutine grad_booq(B)

    real(dp), intent(out) :: B(nocca,nocca,naux)

    if (.not. grad_ready) call mrsf_error('grad_booq: gradient blocks not initialised')
    if (sb_ready) then
       call sg_booq(B)
    else
       B = BooQ
    endif

  end subroutine grad_booq

!######################################################################
! grad_jq: Coulomb vectors jq(Q,v) = sum_hh' B^Q_hh' Ahh(h,h',v)
!                                   + sum_hp B^Q_hp Ahp(p,h,v)
! (hole-hole and particle-hole MO matrices in the local orders; no
! symmetrisation: a symmetric density with HP + PH blocks needs 2 Ahp)
!######################################################################
  subroutine grad_jq(nvec, Ahh, Ahp, jq)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: Ahh(nocca,nocca,nvec), Ahp(nvirb,nocca,nvec)
    real(dp), intent(out)   :: jq(naux,nvec)

    real(dp), allocatable   :: AhpT(:,:,:)
    integer(is)             :: v

    if (.not. grad_ready) call mrsf_error('grad_jq: gradient blocks not initialised')
    if (sb_ready) then
       call sg_jq(nvec, Ahh, Ahp, jq)
       return
    endif
    allocate(AhpT(nocca,nvirb,nvec))
    do v = 1, nvec
       AhpT(:,:,v) = transpose(Ahp(:,:,v))
    enddo
    call dgemm('T','N', naux, nvec, nocca*nocca, 1.0_dp, BooQ, nocca*nocca, Ahh, nocca*nocca, &
         0.0_dp, jq, naux)
    call dgemm('T','N', naux, nvec, nocca*nvirb, 1.0_dp, Bhp, nocca*nvirb, AhpT, nocca*nvirb, &
         1.0_dp, jq, naux)
    deallocate(AhpT)

  end subroutine grad_jq

!######################################################################
! grad_bvec: out(Q, t, v) = sum_{q in cls} B^Q_{t q} U(q, v) for all MOs t
!   cls = 1: q runs over the doubly occupied MOs (local hole order 1..nC)
!   cls = 2: q runs over the virtuals (local particle order 3..nvirb)
! one pass over BooQ / Bhp, and for cls = 2 one sweep over the vir-vir
! planes (dsymm with nv columns per plane)
!######################################################################
  subroutine grad_bvec(nvu, cls, U, out)

    integer(is), intent(in) :: nvu, cls
    real(dp), intent(in)    :: U(*)
    real(dp), intent(out)   :: out(naux,nmo,nvu)

    integer(is)           :: Q, h, a, v, k, ncl
    real(dp), allocatable :: Uemb(:,:), W(:,:), T1(:,:), T2(:,:)

    if (.not. grad_ready) call mrsf_error('grad_bvec: gradient blocks not initialised')
    out = 0.0_dp
    if (sb_ready .and. (cls == 1 .or. cls == 2)) then
       ncl = merge(nC, nV, cls == 1)
       if (ncl > 0) call sg_bvec(nvu, cls, ncl, U, out)
       return
    endif
    if (cls == 1) then
       ncl = nC
       if (ncl == 0) return
       allocate(W(nocca,nvu), T1(nvirb,nvu))
       do Q = 1, naux
          ! t in H: sum_q BooQ(h, q, Q) U(q, v)
          call dgemm('N','N', nocca, nvu, ncl, 1.0_dp, BooQ(1,1,Q), nocca, U, ncl, 0.0_dp, W, nocca)
          ! t in V: sum_q Bhp(q, a, Q) U(q, v)
          call dgemm('T','N', nvirb, nvu, ncl, 1.0_dp, Bhp(1,1,Q), nocca, U, ncl, 0.0_dp, T1, nvirb)
          do v = 1, nvu
             do h = 1, nocca
                out(Q,Hmap(h),v) = W(h,v)
             enddo
             do a = 3, nvirb
                out(Q,Pmap(a),v) = T1(a,v)
             enddo
          enddo
       enddo
       deallocate(W, T1)
    else if (cls == 2) then
       ncl = nV
       if (ncl == 0) return
       allocate(Uemb(nvirb,nvu), source=0.0_dp)
       call copy_rows(ncl, nvu, U, Uemb)
       allocate(W(nocca,nvu), T1(nvirb,nvu), T2(nvirb,nvu))
       ! t in H: sum_a Bhp(h, a, Q) Uemb(a, v)
       do Q = 1, naux
          call dgemm('N','N', nocca, nvu, nvirb, 1.0_dp, Bhp(1,1,Q), nocca, Uemb, nvirb, 0.0_dp, W, nocca)
          do v = 1, nvu
             do h = 1, nocca
                out(Q,Hmap(h),v) = W(h,v)
             enddo
          enddo
       enddo
       ! t in V: sum_a' B^Q_{a a'} Uemb(a', v) from the planes
       if (vv_full) then
          do Q = 1, naux
             call dgemm('N','N', nvirb, nvu, nvirb, 1.0_dp, Bvv(1,1,Q), nvirb, Uemb, nvirb, &
                  0.0_dp, T1, nvirb)
             do v = 1, nvu
                do a = 3, nvirb
                   out(Q,Pmap(a),v) = T1(a,v)
                enddo
             enddo
          enddo
       else
          do k = 1, nplane
             Q = 2*k - 1
             call dsymm('L','L', nvirb, nvu, 1.0_dp, Bvv(1,1,k), nvirb, Uemb, nvirb, 0.0_dp, T1, nvirb)
             do v = 1, nvu
                do a = 3, nvirb
                   out(Q,Pmap(a),v) = T1(a,v)
                enddo
             enddo
             if (Q + 1 <= naux) then
                call dsymm('L','U', nvirb, nvu, 1.0_dp, Bvv(1,1,k), nvirb, Uemb, nvirb, 0.0_dp, T2, nvirb)
                do v = 1, nvu
                   do a = 3, nvirb
                      out(Q+1,Pmap(a),v) = T2(a,v) + (Dall(Q+1,Pmap(a)) - Dall(Q,Pmap(a)))*Uemb(a,v)
                   enddo
                enddo
             endif
          enddo
       endif
       deallocate(Uemb, W, T1, T2)
    else
       call mrsf_error('grad_bvec: cls must be 1 (core) or 2 (virtual)')
    endif

  end subroutine grad_bvec

!######################################################################
! grad_bdot: out(t, w) = sum_Q sum_{s in cls} B^Q_{t s} W(s, Q, w) for all
! MOs t (cls as in grad_bvec); for cls = 2 one sweep over the planes
!######################################################################
  subroutine grad_bdot(nw, cls, W, out)

    integer(is), intent(in) :: nw, cls
    real(dp), intent(in)    :: W(*)
    real(dp), intent(out)   :: out(nmo,nw)

    integer(is)           :: Q, h, a, v, k, ncl
    real(dp), allocatable :: Wq(:,:), OH(:,:), OP(:,:), T1(:,:), T2(:,:)

    if (.not. grad_ready) call mrsf_error('grad_bdot: gradient blocks not initialised')
    out = 0.0_dp
    ncl = merge(nC, nV, cls == 1)
    if (cls /= 1 .and. cls /= 2) call mrsf_error('grad_bdot: cls must be 1 (core) or 2 (virtual)')
    if (ncl == 0) return
    if (sb_ready) then
       call sg_bdot(nw, cls, ncl, W, out)
       return
    endif
    allocate(OH(nocca,nw), OP(nvirb,nw), source=0.0_dp)
    if (cls == 1) then
       allocate(Wq(ncl,nw))
       do Q = 1, naux
          call gather_q(ncl, nw, Q, W, Wq)
          call dgemm('N','N', nocca, nw, ncl, 1.0_dp, BooQ(1,1,Q), nocca, Wq, ncl, 1.0_dp, OH, nocca)
          call dgemm('T','N', nvirb, nw, ncl, 1.0_dp, Bhp(1,1,Q), nocca, Wq, ncl, 1.0_dp, OP, nvirb)
       enddo
       deallocate(Wq)
    else
       allocate(Wq(nvirb,nw), source=0.0_dp)
       allocate(T1(nvirb,nw), T2(nvirb,nw))
       do Q = 1, naux
          call gather_q_emb(ncl, nw, Q, W, Wq)
          call dgemm('N','N', nocca, nw, nvirb, 1.0_dp, Bhp(1,1,Q), nocca, Wq, nvirb, 1.0_dp, OH, nocca)
       enddo
       if (vv_full) then
          do Q = 1, naux
             call gather_q_emb(ncl, nw, Q, W, Wq)
             call dgemm('N','N', nvirb, nw, nvirb, 1.0_dp, Bvv(1,1,Q), nvirb, Wq, nvirb, 1.0_dp, OP, nvirb)
          enddo
       else
          do k = 1, nplane
             Q = 2*k - 1
             call gather_q_emb(ncl, nw, Q, W, Wq)
             call dsymm('L','L', nvirb, nw, 1.0_dp, Bvv(1,1,k), nvirb, Wq, nvirb, 1.0_dp, OP, nvirb)
             if (Q + 1 <= naux) then
                call gather_q_emb(ncl, nw, Q+1, W, Wq)
                call dsymm('L','U', nvirb, nw, 1.0_dp, Bvv(1,1,k), nvirb, Wq, nvirb, 1.0_dp, OP, nvirb)
                do v = 1, nw
                   do a = 3, nvirb
                      OP(a,v) = OP(a,v) + (Dall(Q+1,Pmap(a)) - Dall(Q,Pmap(a)))*Wq(a,v)
                   enddo
                enddo
             endif
          enddo
       endif
       deallocate(Wq, T1, T2)
    endif
    do v = 1, nw
       do h = 1, nocca
          out(Hmap(h),v) = OH(h,v)
       enddo
       do a = 3, nvirb
          out(Pmap(a),v) = OP(a,v)
       enddo
    enddo
    deallocate(OH, OP)

  end subroutine grad_bdot

  ! U(ncl, nv) -> rows 3..nvirb of Uemb(nvirb, nv)
  subroutine copy_rows(ncl, nv, U, Uemb)
    integer(is), intent(in) :: ncl, nv
    real(dp), intent(in)    :: U(ncl,nv)
    real(dp), intent(inout) :: Uemb(nvirb,nv)
    Uemb(3:2+ncl,:) = U
  end subroutine copy_rows

  ! Wq(:, w) = W(:, Q, w)
  subroutine gather_q(ncl, nw, Q, W, Wq)
    integer(is), intent(in) :: ncl, nw, Q
    real(dp), intent(in)    :: W(ncl,naux,nw)
    real(dp), intent(out)   :: Wq(ncl,nw)
    Wq = W(:,Q,:)
  end subroutine gather_q

  ! Wq(3:, w) = W(:, Q, w) (rows 1:2 stay zero)
  subroutine gather_q_emb(ncl, nw, Q, W, Wq)
    integer(is), intent(in) :: ncl, nw, Q
    real(dp), intent(in)    :: W(ncl,naux,nw)
    real(dp), intent(inout) :: Wq(nvirb,nw)
    Wq(3:2+ncl,:) = W(:,Q,:)
  end subroutine gather_q_emb

!######################################################################
! grad_fam_outer: F(i0:i1, j0:j1, Q) += sum_t Mats(:,:,t) vecs(Q,t) on a
! sub-block of an (n1, n2, naux) family (Ghh, Fhp, Yf), in place
!######################################################################
  subroutine grad_fam_outer(nt, n1, n2, nq, i0, i1, j0, j1, Mats, vecs, F)

    integer(is), intent(in) :: nt, n1, n2, nq, i0, i1, j0, j1
    real(dp), intent(in)    :: Mats(i1-i0+1,j1-j0+1,nt), vecs(nq,nt)
    real(dp), intent(inout) :: F(n1,n2,nq)

    integer(is) :: Q, t, j, ni

    if (i0 < 1 .or. i1 > n1 .or. j0 < 1 .or. j1 > n2) call mrsf_error('grad_fam_outer: block out of range')
    ni = i1 - i0 + 1
    !$omp parallel do private(t, j)
    do Q = 1, nq
       do t = 1, nt
          do j = j0, j1
             F(i0:i1,j,Q) = F(i0:i1,j,Q) + vecs(Q,t)*Mats(1:ni,j-j0+1,t)
          enddo
       enddo
    enddo
    !$omp end parallel do

  end subroutine grad_fam_outer

end module mrsf_gradient
