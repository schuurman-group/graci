!**********************************************************************
! mrsf_sigma: the MRSF-TDDFT (TDA) sigma vector
!   sigma = U^T [ Fb X~ - X~ Fa - c (ij|ab) X~ ] + pairing(x)
! sessions with the C -> V sets: CV-MRSF-TDDFT, see mrsf_cv
!**********************************************************************
module mrsf_sigma_mod

  use mrsf_constants
  use mrsf_global
  use mrsf_io
  use mrsf_space
  use mrsf_kernels
  use mrsf_cv, only: cv_sigma, cv_diagonal

  implicit none

contains

!######################################################################
! sigma_batch: A x for nvec compressed vectors of one (mult, irrep)
! block; irrep < 0 means no irrep projection
!######################################################################
  subroutine sigma_batch(nvec, mult, irrep, x, ax)

    integer(is), intent(in) :: nvec, mult, irrep
    real(dp), intent(in)    :: x(xdim_tot,nvec)
    real(dp), intent(out)   :: ax(xdim_tot,nvec)
    real(dp)                :: t0

    if (.not. ints_loaded) call mrsf_error('integrals not loaded')

    t0 = wall_time()
    if (nset == 0) then
       call sigma_core(nvec, mult, x, ax)
    else
       call cv_sigma(nvec, mult, irrep, x, ax)
       call pairing_terms(mult, nvec, x, ax)
    endif
    call apply_mask(mult, irrep, nvec, ax)
    time_sigma = time_sigma + wall_time() - t0
    nsigma_calls = nsigma_calls + 1
    nsigma_vecs  = nsigma_vecs + nvec

  end subroutine sigma_batch

!######################################################################
! sigma_core: X(nvirb,ncol,nvec) compressed -> S(nvirb,ncol,nvec)
! compressed (masks not applied)
!######################################################################
  subroutine sigma_core(nvec, mult, X, S)

    integer(is), intent(in) :: nvec, mult
    real(dp), intent(in)    :: X(nvirb,ncol,nvec)
    real(dp), intent(out)   :: S(nvirb,ncol,nvec)
    real(dp), allocatable   :: Xt(:,:,:)
    integer(is)             :: v

    allocate(Xt(nvirb,ncol,nvec))
    call expand(mult, nvec, X, Xt)

    ! Fock terms: S = Fb_PP X~ - X~ Fa_HH
    call dgemm('N','N', nvirb, nocca*nvec, nvirb, 1.0_dp, FbPP, nvirb, Xt, nvirb, &
         0.0_dp, S, nvirb)
    do v = 1, nvec
       call dgemm('N','N', nvirb, nocca, nocca, -1.0_dp, Xt(1,1,v), nvirb, FaHH, nocca, &
            1.0_dp, S(1,1,v), nvirb)
    enddo

    ! exchange term: S -= c (ij|ab) X~
    call exchange_add(nvec, -chf, Xt, S)

    ! fold back to the compressed representation
    call fold(mult, nvec, S)

    ! pairing-strength couplings (compressed amplitudes in and out)
    call pairing_terms(mult, nvec, X, S)

    deallocate(Xt)

  end subroutine sigma_core

!######################################################################
! pairing_terms: spin-pairing couplings between the CO and OV
! amplitudes (compressed representation), added to S
!######################################################################
  subroutine pairing_terms(mult, nvec, X, S)

    integer(is), intent(in) :: mult, nvec
    real(dp), intent(in)    :: X(nvirb,ncol,nvec)
    real(dp), intent(inout) :: S(nvirb,ncol,nvec)

    real(dp), allocatable :: tC1(:,:), tC2(:,:), oC1(:,:), oC2(:,:), oV1(:,:), oV2(:,:)
    real(dp)              :: sgn, kc, ko, kv
    integer(is)           :: v, hO1, hO2

    sgn = merge(1.0_dp, -1.0_dp, mult == 1)
    kc = sgn * spc(1)
    ko = sgn * spc(2)
    kv = sgn * spc(3)
    hO1 = nC + 1
    hO2 = nC + 2

    allocate(tC1(max(nC,1_is),nvec), tC2(max(nC,1_is),nvec))
    allocate(oC1(max(nC,1_is),nvec), oC2(max(nC,1_is),nvec))
    allocate(oV1(max(nV,1_is),nvec), oV2(max(nV,1_is),nvec))
    oC1 = 0.0_dp; oC2 = 0.0_dp; oV1 = 0.0_dp; oV2 = 0.0_dp

    do v = 1, nvec
       tC1(1:nC,v) = X(1,1:nC,v)
       tC2(1:nC,v) = X(2,1:nC,v)
    enddo

    ! core -> O1/O2 outputs
    if (nC > 0) then
       if (nV > 0) then
          call dgemm('N','N', nC, nvec, nV,  kv, Hp, nC, X(3,hO2,1), xdim_tot, 0.0_dp, oC1, nC)
          call dgemm('N','N', nC, nvec, nV, -kv, Hp, nC, X(3,hO1,1), xdim_tot, 0.0_dp, oC2, nC)
       endif
       call dgemm('N','N', nC, nvec, nC,  kc, Gp(1,1,2,2), nC, tC1, nC, 1.0_dp, oC1, nC)
       call dgemm('N','N', nC, nvec, nC, -kc, Gp(1,1,1,2), nC, tC2, nC, 1.0_dp, oC1, nC)
       call dgemm('N','N', nC, nvec, nC, -kc, Gp(1,1,2,1), nC, tC1, nC, 1.0_dp, oC2, nC)
       call dgemm('N','N', nC, nvec, nC,  kc, Gp(1,1,1,1), nC, tC2, nC, 1.0_dp, oC2, nC)
    endif

    ! O1/O2 -> virtual outputs
    if (nV > 0) then
       if (nC > 0) then
          call dgemm('T','N', nV, nvec, nC, -kv, Hp, nC, tC2, nC, 0.0_dp, oV1, nV)
          call dgemm('T','N', nV, nvec, nC,  kv, Hp, nC, tC1, nC, 0.0_dp, oV2, nV)
       endif
       call dgemm('N','N', nV, nvec, nV,  ko, Mp(1,1,2,2), nV, X(3,hO1,1), xdim_tot, 1.0_dp, oV1, nV)
       call dgemm('N','N', nV, nvec, nV, -ko, Mp(1,1,1,2), nV, X(3,hO2,1), xdim_tot, 1.0_dp, oV1, nV)
       call dgemm('N','N', nV, nvec, nV,  ko, Mp(1,1,1,1), nV, X(3,hO2,1), xdim_tot, 1.0_dp, oV2, nV)
       call dgemm('N','N', nV, nvec, nV, -ko, Mp(1,1,2,1), nV, X(3,hO1,1), xdim_tot, 1.0_dp, oV2, nV)
    endif

    do v = 1, nvec
       S(1,1:nC,v) = S(1,1:nC,v) + oC1(1:nC,v)
       S(2,1:nC,v) = S(2,1:nC,v) + oC2(1:nC,v)
       S(3:nvirb,hO1,v) = S(3:nvirb,hO1,v) + oV1(1:nV,v)
       S(3:nvirb,hO2,v) = S(3:nvirb,hO2,v) + oV2(1:nV,v)
    enddo

    deallocate(tC1, tC2, oC1, oC2, oV1, oV2)

  end subroutine pairing_terms

!######################################################################
! diagonal: exact diagonal of A for the given multiplicity (packed);
! redundant slots are set to a large value
!######################################################################
  subroutine diagonal(mult, d)

    integer(is), intent(in) :: mult
    real(dp), intent(out)   :: d(nvirb,ncol)
    real(dp)                :: s, kc, ko
    integer(is)             :: i, a, m, hO1, hO2

    if (.not. ints_loaded) call mrsf_error('integrals not loaded')

    s  = merge(1.0_dp, -1.0_dp, mult == 1)
    kc = s * spc(1)
    ko = s * spc(2)
    hO1 = nC + 1
    hO2 = nC + 2

    d(:,1:nocca) = diag0
    do i = 1, nC
       d(1,i) = d(1,i) + kc * Gp(i,i,2,2)
       d(2,i) = d(2,i) + kc * Gp(i,i,1,1)
    enddo
    do a = 1, nV
       d(2+a,hO1) = d(2+a,hO1) + ko * Mp(a,a,2,2)
       d(2+a,hO2) = d(2+a,hO2) + ko * Mp(a,a,1,1)
    enddo

    ! folded OO slot
    d(1,hO1) = 0.5_dp * (diag0(1,hO1) + diag0(2,hO2)) + s * chf * K12

    ! redundant slots
    d(2,hO2) = 1.0e20_dp
    if (mult == 3) then
       d(1,hO2) = 1.0e20_dp
       d(2,hO1) = 1.0e20_dp
    endif

    ! C -> V sets
    if (nset > 0) call cv_diagonal(mult, d)

    ! frozen-core slots
    if (nfc > 0) then
       do i = 1, nC
          if (frozen_hole(i)) then
             d(:,i) = 1.0e20_dp
             do m = 1, nset
                d(:,nocca+(m-1)*nC+i) = 1.0e20_dp
             enddo
          endif
       enddo
    endif

  end subroutine diagonal

end module mrsf_sigma_mod
