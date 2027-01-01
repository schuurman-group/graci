!**********************************************************************
! mrsf_etensor: explicit exchange tensor E_ij(a,b) = (ij|ab) for the
! active hole pairs i <= j (hole set H minus the frozen core), a,b in P,
! pre-contracted once from the DF blocks, E_ij = sum_Q B^Q_ij B^Q_ab.
! Every E_ij is a symmetric (nvirb x nvirb) matrix; two pairs share one
! square plane (pair 2k-1 in the lower triangle, pair 2k in the strict
! upper triangle, all diagonals in Ediag): the layout of the DF planes
! with the pair index in place of Q. The exchange term of the sigma
! vector, sigma(a,i) -= c sum_{j,b} (ij|ab) X(b,j), becomes one dsymm
! per (pair, column block) on the vectors in their (nvirb,ncol,nvec)
! layout: 2 nocca_act nvirb^2 ncol flops per vector instead of
! 2 naux nvirb^2 ncol for the DF sweep, and no T buffer.
!**********************************************************************
module mrsf_etensor

  use mrsf_constants
  use mrsf_global
  use mrsf_io

  implicit none

  logical                  :: etensor_ready = .false.
  integer(is)              :: etensor_nfc = -1
  integer(is)              :: npair_e = 0, nplane_e = 0
  integer(is), allocatable :: pair_i(:), pair_j(:)   ! local hole indices of pair p (i before j in active order)
  integer(is), allocatable :: pair_of(:,:)           ! (nocca,nocca) pair index of two active holes (0: none)
  real(dp), allocatable    :: Eplane(:,:,:)          ! (nvirb,nvirb,nplane_e)
  real(dp), allocatable    :: Ediag(:,:)             ! (nvirb,npair_e)
  real(dp)                 :: etensor_gb = 0.0_dp
  real(dp)                 :: time_ebuild = 0.0_dp, time_etens = 0.0_dp, flop_etens = 0.0_dp
  integer(is)              :: netens_vecs = 0

contains

!######################################################################
! etensor_bytes: memory of the tensor for the current active hole set
!######################################################################
  function etensor_bytes() result(bytes)

    real(dp)    :: bytes
    integer(is) :: n, np

    n  = nocca_act
    np = n*(n+1)/2
    bytes = 8.0_dp * (real((np+1)/2,dp) * real(nvirb,dp)**2 + real(nvirb,dp)*real(np,dp))

  end function etensor_bytes

!######################################################################
! etensor_free
!######################################################################
  subroutine etensor_free()

    if (allocated(pair_i)) deallocate(pair_i, pair_j)
    if (allocated(pair_of)) deallocate(pair_of)
    if (allocated(Eplane)) deallocate(Eplane)
    if (allocated(Ediag)) deallocate(Ediag)
    etensor_ready = .false.
    etensor_nfc   = -1
    npair_e  = 0
    nplane_e = 0
    etensor_gb = 0.0_dp

  end subroutine etensor_free

!######################################################################
! etensor_build: E from the loaded DF blocks (planes, Boo, Dall), both
! symmetries used: packed lower triangles (a >= b) of the planes times
! the hole-pair columns (i <= j) of B^Q_HH, in batches of pairs with
! the Q loop inside (flops ~ nocca_act^2 naux nvirb^2 / 2)
!######################################################################
  subroutine etensor_build()

    integer(is), parameter :: nqs_max = 64
    integer(is)            :: n, ii, jj, p, pp, k, a, b, npab, npb, nb, pb0, pb1
    integer(is)            :: blk, Q0, nQl, qs0, nqs, Ql
    integer(is), allocatable :: off(:)
    real(dp), allocatable  :: Etmp(:,:), Apk(:,:), Bho(:,:)
    real(dp)               :: t0

    if (.not. ints_loaded) call mrsf_error('etensor_build: integrals not loaded')
    t0 = wall_time()
    call etensor_free()

    ! active hole pairs i <= j (active order: active core, O1, O2)
    n = nocca_act
    npair_e  = n*(n+1)/2
    nplane_e = (npair_e + 1)/2
    allocate(pair_i(npair_e), pair_j(npair_e), pair_of(nocca,nocca))
    pair_of = 0
    p = 0
    do jj = 1, n
       do ii = 1, jj
          p = p + 1
          pair_i(p) = hact(ii)
          pair_j(p) = hact(jj)
          pair_of(hact(ii),hact(jj)) = p
          pair_of(hact(jj),hact(ii)) = p
       enddo
    enddo

    allocate(Eplane(nvirb,nvirb,nplane_e), source=0.0_dp)
    allocate(Ediag(nvirb,npair_e), source=0.0_dp)

    ! packed lower-triangle column offsets (column-major, a >= b)
    npab = nvirb*(nvirb+1)/2
    allocate(off(nvirb))
    off(1) = 0
    do b = 2, nvirb
       off(b) = off(b-1) + nvirb - b + 2
    enddo

    ! pair batches: Etmp at most ~0.5 GB
    npb = max(1_is, min(npair_e, int(6.0e7_dp/real(npab,dp), is)))
    allocate(Etmp(npab,npb), Apk(npab,nqs_max), Bho(nqs_max,npb))

    do pb0 = 1, npair_e, npb
       pb1 = min(pb0 + npb - 1, npair_e)
       nb  = pb1 - pb0 + 1
       Etmp(:,1:nb) = 0.0_dp
       do blk = 1, nblk
          Q0  = (blk-1)*nQ
          nQl = min(nQ, naux - Q0)
          do qs0 = 1, nQl, nqs_max
             nqs = min(nqs_max, nQl - qs0 + 1)
             call expand_block(blk, qs0, nqs, off, npab, Apk)
             do pp = 1, nb
                p = pb0 + pp - 1
                if (store_sp) then
                   do Ql = 1, nqs
                      Bho(Ql,pp) = real(Boo_sp(qs0+Ql-1,pair_i(p),pair_j(p),blk), dp)
                   enddo
                else
                   do Ql = 1, nqs
                      Bho(Ql,pp) = Boo(qs0+Ql-1,pair_i(p),pair_j(p),blk)
                   enddo
                endif
             enddo
             call dgemm('N','N', npab, nb, nqs, 1.0_dp, Apk, npab, Bho, nqs_max, &
                  1.0_dp, Etmp, npab)
          enddo
       enddo
       ! scatter the batch into the planes
       do pp = 1, nb
          p = pb0 + pp - 1
          k = (p+1)/2
          do b = 1, nvirb
             Ediag(b,p) = Etmp(off(b)+1,pp)
          enddo
          if (mod(p,2_is) == 1) then
             do b = 1, nvirb
                Eplane(b:nvirb,b,k) = Etmp(off(b)+1:off(b)+nvirb-b+1,pp)
             enddo
          else
             do b = 1, nvirb
                do a = b+1, nvirb
                   Eplane(b,a,k) = Etmp(off(b)+a-b+1,pp)
                enddo
             enddo
          endif
       enddo
    enddo
    deallocate(Etmp, Apk, Bho, off)

    etensor_ready = .true.
    etensor_nfc   = nfc
    etensor_gb    = etensor_bytes()/1.0e9_dp
    time_ebuild   = time_ebuild + wall_time() - t0
    if (verbose) write(6,'(2x,a,i0,a,f8.3,a,f8.2,a)') 'exchange tensor (ij|ab) built for ', &
         npair_e, ' active hole pairs: ', etensor_gb, ' GB, ', wall_time() - t0, ' s'

  end subroutine etensor_build

!######################################################################
! expand_block: packed lower triangles (a >= b, column-major) of the
! planes B^Q for Q = Q0+qs0 .. Q0+qs0+nqs-1 of block blk into A
!######################################################################
  subroutine expand_block(blk, qs0, nqs, off, npab, Apk)

    integer(is), intent(in) :: blk, qs0, nqs, npab
    integer(is), intent(in) :: off(nvirb)
    real(dp), intent(out)   :: Apk(npab,nqs)
    integer(is)             :: Q0, Ql, Q, k, a, b
    real(dp), allocatable   :: pl(:,:)

    Q0 = (blk-1)*nQ
    allocate(pl(nvirb,nvirb))
    if (vv_full) then
       do Ql = 1, nqs
          Q = Q0 + qs0 + Ql - 1
          if (store_sp) then
             pl = real(Bvv_sp(:,:,Q), dp)
          else
             pl = Bvv(:,:,Q)
          endif
          do b = 1, nvirb
             Apk(off(b)+1:off(b)+nvirb-b+1,Ql) = pl(b:nvirb,b)
          enddo
       enddo
    else
       ! paired planes: Q = 2k-1 lower, Q+1 strict upper; qs0 is odd
       do Ql = 1, nqs, 2
          Q = Q0 + qs0 + Ql - 1
          k = (Q+1)/2
          if (store_sp) then
             pl = real(Bvv_sp(:,:,k), dp)
          else
             pl = Bvv(:,:,k)
          endif
          do b = 1, nvirb
             Apk(off(b)+1:off(b)+nvirb-b+1,Ql) = pl(b:nvirb,b)
          enddo
          if (Ql+1 <= nqs .and. Q+1 <= naux) then
             do b = 1, nvirb
                Apk(off(b)+1,Ql+1) = Dall(Q+1,Pmap(b))
                do a = b+1, nvirb
                   Apk(off(b)+a-b+1,Ql+1) = pl(b,a)
                enddo
             enddo
          else if (Ql+1 <= nqs) then
             Apk(:,Ql+1) = 0.0_dp
          endif
       enddo
    endif
    deallocate(pl)

  end subroutine expand_block

!######################################################################
! etensor_contract: S(:,i,v) += scale sum_j E_ij Xt(:,j,v) over the
! active holes (exchange term of the sigma vectors: scale = -c)
!######################################################################
  subroutine etensor_contract(nvec, scale, Xt, S)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: scale
    real(dp), intent(in)    :: Xt(nvirb,nocca,nvec)
    real(dp), intent(inout) :: S(nvirb,nocca,nvec)

    integer(is)           :: k, p1, p2
    real(dp), allocatable :: dd(:)
    real(dp)              :: t0

    if (.not. etensor_ready) call mrsf_error('etensor_contract: tensor not built')
    t0 = wall_time()
    allocate(dd(nvirb))

    do k = 1, nplane_e
       p1 = 2*k - 1
       call pair_apply(nvec, scale, Eplane(1,1,k), 'L', p1, .false., dd, Xt, S)
       p2 = 2*k
       if (p2 <= npair_e) then
          dd = Ediag(:,p2) - Ediag(:,p1)
          call pair_apply(nvec, scale, Eplane(1,1,k), 'U', p2, .true., dd, Xt, S)
       endif
    enddo

    deallocate(dd)
    time_etens  = time_etens + wall_time() - t0
    netens_vecs = netens_vecs + nvec

  end subroutine etensor_contract

!######################################################################
! pair_apply: S(:,i) += scale E_ij X(:,j), S(:,j) += scale E_ij X(:,i)
! for the pair p = (i,j) stored in plane (uplo)
!######################################################################
  subroutine pair_apply(nvec, scale, plane, uplo, p, upper, dd, X, S)

    integer(is), intent(in)      :: nvec, p
    real(dp), intent(in)         :: scale, plane(nvirb,nvirb)
    character(len=1), intent(in) :: uplo
    logical, intent(in)          :: upper
    real(dp), intent(in)         :: dd(nvirb)
    real(dp), intent(in)         :: X(nvirb,nocca,nvec)
    real(dp), intent(inout)      :: S(nvirb,nocca,nvec)
    integer(is)                  :: i, j, ld

    i  = pair_i(p)
    j  = pair_j(p)
    ld = nvirb*nocca
    call dsymm('L', uplo, nvirb, nvec, scale, plane, nvirb, X(1,j,1), ld, 1.0_dp, S(1,i,1), ld)
    if (upper) call diag_update(nvec, scale, dd, X(1,j,1), ld, S(1,i,1), ld)
    flop_etens = flop_etens + 2.0_dp*real(nvirb,dp)**2*real(nvec,dp)
    if (i == j) return
    call dsymm('L', uplo, nvirb, nvec, scale, plane, nvirb, X(1,i,1), ld, 1.0_dp, S(1,j,1), ld)
    if (upper) call diag_update(nvec, scale, dd, X(1,i,1), ld, S(1,j,1), ld)
    flop_etens = flop_etens + 2.0_dp*real(nvirb,dp)**2*real(nvec,dp)

  end subroutine pair_apply

!######################################################################
! diag_update: Sc(:,v) += alpha dd(:) Xc(:,v), columns with leading
! dimensions ldx (input) and lds (output)
!######################################################################
  subroutine diag_update(nvec, alpha, dd, Xc, ldx, Sc, lds)

    integer(is), intent(in) :: nvec, ldx, lds
    real(dp), intent(in)    :: alpha, dd(nvirb)
    real(dp), intent(in)    :: Xc(ldx,*)
    real(dp), intent(inout) :: Sc(lds,*)
    integer(is)             :: v

    do v = 1, nvec
       Sc(1:nvirb,v) = Sc(1:nvirb,v) + alpha * dd(1:nvirb) * Xc(1:nvirb,v)
    enddo

  end subroutine diag_update

!######################################################################
! etensor_kx: S(:,i,v) += scale sum_j E_ij Z(:,j,v) on (nvirb,nocca,
! nvec) arrays (Z-vector operator and stability check; full hole set)
!######################################################################
  subroutine etensor_kx(nvec, scale, Z, S)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: scale
    real(dp), intent(in)    :: Z(nvirb,nocca,nvec)
    real(dp), intent(inout) :: S(nvirb,nocca,nvec)

    if (.not. etensor_ready) call mrsf_error('etensor_kx: tensor not built')
    if (etensor_nfc /= 0) call mrsf_error('etensor_kx: the tensor must cover the full hole set')
    call etensor_contract(nvec, scale, Z, S)

  end subroutine etensor_kx

end module mrsf_etensor
