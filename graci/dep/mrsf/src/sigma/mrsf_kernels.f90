!**********************************************************************
! mrsf_kernels: products with the DF integrals shared by the sigma
! vectors and the gradient
!   exchange_add       S += scale (ij|ab) Z for matrices Z on P x H, from
!                      the explicit tensor (ij|ab), the DF plane sweep or
!                      the integrals in symmetry blocks
!   exchange_contract  the DF plane sweep
!   coulomb_pp         sum_Q B^Q_ab jq(Q) on the particle space
!**********************************************************************
module mrsf_kernels

  use mrsf_constants
  use mrsf_global
  use mrsf_io
  use mrsf_etensor
  use mrsf_sblocks, only: sb_ready, sb_j_pp
  use mrsf_sexch, only: sx_add_kx

  implicit none

  ! matrices per batch of the DF sweep (size of Twork, see load_df_setup)
  integer(is), parameter :: nv_sweep = 16

contains

!######################################################################
! exchange_add: S(a,i,v) += scale sum_{jb} (ij|ab) Z(b,j,v); Z must
! vanish in the columns of frozen core orbitals (the tensor leaves them
! out)
!######################################################################
  subroutine exchange_add(nvec, scale, Z, S)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: scale
    real(dp), intent(in)    :: Z(nvirb,nocca,nvec)
    real(dp), intent(inout) :: S(nvirb,nocca,nvec)
    real(dp)                :: t0

    if (sb_ready) then
       t0 = wall_time()
       call sx_add_kx(nvec, scale, Z, S)
       time_exch = time_exch + wall_time() - t0
    else if (use_etensor .and. etensor_ready) then
       call etensor_contract(nvec, scale, Z, S)
    else
       call exchange_contract(nvec, scale, Z, S)
    endif

  end subroutine exchange_add

!######################################################################
! exchange_contract: S(a,i,v) += scale sum_{jb} (ij|ab) Z(b,j,v) for
! nvec matrices on P x H (the sigma vectors and the gradient).
! Paired-plane path: per plane two dsymm calls into T(nvirb,nQ,nocca,
! nvec) for all columns of a batch of at most nv_sweep matrices, then
! per matrix one dgemm with the Q-blocked hole-hole integrals.
!######################################################################
  subroutine exchange_contract(nvec, scale, Z, S)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: scale
    real(dp), intent(in)    :: Z(nvirb,nocca,nvec)
    real(dp), intent(inout) :: S(nvirb,nocca,nvec)
    integer(is)             :: v0
    real(dp)                :: t0

    t0 = wall_time()
    do v0 = 1, nvec, nv_sweep
       call sweep(min(nv_sweep, nvec-v0+1), scale, Z(1,1,v0), S(1,1,v0))
    enddo
    time_exch = time_exch + wall_time() - t0

  end subroutine exchange_contract

  subroutine sweep(nvec, scale, Z, S)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: scale
    real(dp), intent(in)    :: Z(nvirb,nocca,nvec)
    real(dp), intent(inout) :: S(nvirb,nocca,nvec)

    integer(is)           :: blk, Q0, Ql, Q, kk, k, v, ldT, ncols
    real(dp), allocatable :: dd(:)

    call ensure_work(nvec)
    allocate(dd(nvirb))
    ldT   = nvirb * nQ
    ncols = nocca * nvec

    do blk = 1, nblk
       Q0 = (blk-1)*nQ

       ! step 1: T(a,Q,j,v) = sum_b B^Q_ab Z(b,j,v)
       if (vv_full) then
          do Ql = 1, nQ
             Q = Q0 + Ql
             if (Q > naux) exit
             if (store_sp) then
                plane_scr = real(Bvv_sp(:,:,Q), dp)
                call dgemm('N','N', nvirb, ncols, nvirb, 1.0_dp, plane_scr, nvirb, &
                     Z, nvirb, 0.0_dp, Twork(1,Ql,1,1), ldT)
             else
                call dgemm('N','N', nvirb, ncols, nvirb, 1.0_dp, Bvv(1,1,Q), nvirb, &
                     Z, nvirb, 0.0_dp, Twork(1,Ql,1,1), ldT)
             endif
          enddo
       else
          do kk = 1, npblk
             k = (blk-1)*npblk + kk
             if (k > nplane) exit
             Q  = 2*k - 1
             Ql = 2*kk - 1
             if (store_sp) then
                plane_scr = real(Bvv_sp(:,:,k), dp)
                call plane_apply(ncols, plane_scr, Z, Q, Ql, ldT, dd)
             else
                call plane_apply(ncols, Bvv(1,1,k), Z, Q, Ql, ldT, dd)
             endif
          enddo
       endif

       ! step 2: S(a,i,v) += scale sum_{Q,j} T(a,Q,j,v) B^Q_ij
       if (store_sp) Boo_scr = real(Boo_sp(:,:,:,blk), dp)
       do v = 1, nvec
          if (store_sp) then
             call dgemm('N','N', nvirb, nocca, nQ*nocca, scale, Twork(1,1,1,v), nvirb, &
                  Boo_scr, nQ*nocca, 1.0_dp, S(1,1,v), nvirb)
          else
             call dgemm('N','N', nvirb, nocca, nQ*nocca, scale, Twork(1,1,1,v), nvirb, &
                  Boo(1,1,1,blk), nQ*nocca, 1.0_dp, S(1,1,v), nvirb)
          endif
       enddo
    enddo

    deallocate(dd)

  end subroutine sweep

!######################################################################
! ensure_work: work arrays for a batch of nvec vectors
!######################################################################
  subroutine ensure_work(nvec)

    integer(is), intent(in) :: nvec

    if (nvec > nvmax) then
       if (allocated(Twork)) deallocate(Twork)
       nvmax = nvec
       allocate(Twork(nvirb,nQ,nocca,nvmax), source=0.0_dp)
    endif
    if (store_sp) then
       if (.not. allocated(plane_scr)) allocate(plane_scr(nvirb,nvirb))
       if (.not. allocated(Boo_scr)) allocate(Boo_scr(nQ,nocca,nocca))
    endif

  end subroutine ensure_work

!######################################################################
! plane_apply: the two dsymm calls (lower -> Q, upper -> Q+1) for one
! paired plane on ncols columns Xt(nvirb,ncols), plus the diagonal
! correction of the upper plane
!######################################################################
  subroutine plane_apply(ncols, plane, Xt, Q, Ql, ldT, dd)

    integer(is), intent(in) :: ncols, Q, Ql, ldT
    real(dp), intent(in)    :: plane(nvirb,nvirb)
    real(dp), intent(in)    :: Xt(nvirb,ncols)
    real(dp), intent(inout) :: dd(nvirb)
    integer(is)             :: a

    call dsymm('L','L', nvirb, ncols, 1.0_dp, plane, nvirb, Xt, nvirb, &
         0.0_dp, Twork(1,Ql,1,1), ldT)

    if (Q + 1 <= naux) then
       call dsymm('L','U', nvirb, ncols, 1.0_dp, plane, nvirb, Xt, nvirb, &
            0.0_dp, Twork(1,Ql+1,1,1), ldT)
       do a = 1, nvirb
          dd(a) = Dall(Q+1,Pmap(a)) - Dall(Q,Pmap(a))
       enddo
       call diag_correct(nvirb, nQ, ncols, Twork, Ql+1, dd, Xt)
    endif

  end subroutine plane_apply

!######################################################################
! diag_correct: T(:,Ql,c) += dd * Xt(:,c) for all columns c
!######################################################################
  subroutine diag_correct(n1, n2, ncols, T, Ql, dd, Xt)

    integer(is), intent(in) :: n1, n2, ncols, Ql
    real(dp), intent(inout) :: T(n1,n2,ncols)
    real(dp), intent(in)    :: dd(n1), Xt(n1,ncols)
    integer(is)             :: c

    !$omp parallel do private(c)
    do c = 1, ncols
       T(:,Ql,c) = T(:,Ql,c) + dd(:) * Xt(:,c)
    enddo
    !$omp end parallel do

  end subroutine diag_correct

!######################################################################
! coulomb_pp: J(a,b,v) = sum_Q B^Q_ab jq(Q,v) on P x P
!######################################################################
  subroutine coulomb_pp(nvec, jq, JPP)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: jq(naux,nvec)
    real(dp), intent(out)   :: JPP(nvirb,nvirb,nvec)
    integer(is)             :: v, k, a, b, Q

    if (sb_ready) then
       call sb_j_pp(nvec, jq, JPP)
       return
    endif
    if (vv_full) then
       call dgemm('N','N', nvirb*nvirb, nvec, naux, 1.0_dp, Bvv, nvirb*nvirb, &
            jq, naux, 0.0_dp, JPP, nvirb*nvirb)
    else
       ! paired planes: plane k holds B^{2k-1} (lower triangle, incl. the
       ! diagonal) and B^{2k} (strict upper triangle). Two dgemms over the
       ! planes give T1(a,b) = sum_k Bvv(a,b,k) jq(2k-1) and
       ! T2(a,b) = sum_k Bvv(a,b,k) jq(2k); for a > b the lower element of
       ! J is T1(a,b) + T2(b,a).
       block
         real(dp), allocatable :: jodd(:,:), jeven(:,:), T1(:,:,:), T2(:,:,:)
         allocate(jodd(nplane,nvec), jeven(nplane,nvec), source=0.0_dp)
         allocate(T1(nvirb,nvirb,nvec), T2(nvirb,nvirb,nvec))
         do k = 1, nplane
            jodd(k,:) = jq(2*k-1,:)
            if (2*k <= naux) jeven(k,:) = jq(2*k,:)
         enddo
         call dgemm('N','N', nvirb*nvirb, nvec, nplane, 1.0_dp, Bvv, nvirb*nvirb, &
              jodd, nplane, 0.0_dp, T1, nvirb*nvirb)
         call dgemm('N','N', nvirb*nvirb, nvec, nplane, 1.0_dp, Bvv, nvirb*nvirb, &
              jeven, nplane, 0.0_dp, T2, nvirb*nvirb)
         do v = 1, nvec
            !$omp parallel do private(a)
            do b = 1, nvirb
               do a = b+1, nvirb
                  JPP(a,b,v) = T1(a,b,v) + T2(b,a,v)
                  JPP(b,a,v) = JPP(a,b,v)
               enddo
            enddo
            !$omp end parallel do
            do a = 1, nvirb
               JPP(a,a,v) = 0.0_dp
               do Q = 1, naux
                  JPP(a,a,v) = JPP(a,a,v) + Dall(Q,Pmap(a))*jq(Q,v)
               enddo
            enddo
         enddo
         deallocate(jodd, jeven, T1, T2)
       end block
    endif

  end subroutine coulomb_pp

end module mrsf_kernels
