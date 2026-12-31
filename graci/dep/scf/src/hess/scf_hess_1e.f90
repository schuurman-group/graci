!**********************************************************************
! scf_hess_1e: one-electron terms of the nuclear Hessian with second
! derivatives of the integrals, contracted as they are made, for the
! density D and the energy-weighted density W (both symmetric), and the
! second derivatives of the nuclear repulsion.
!
! Derivatives with respect to the centres of an integral (i|O|j) or
! (i|1/r_C|j) are second derivatives of the nuclear coordinates with a
! positive sign. Translational invariance removes one centre:
!   overlap, kinetic   d_j = -d_i:         only (grad grad i|O|j)
!   attraction         d_C = -(d_i + d_j): (grad grad i|1/r_C|j),
!                      (grad i|1/r_C|grad j) and (grad grad j|1/r_C|i)
! and terms with all centres on one atom vanish. If two of three
! centres are on one atom only the derivative of the third is needed.
! The terms run over unordered shell pairs (factor 2 for i /= j).
!
! Petite list (nsym > 1): weights of the unordered atom pairs and of
! the triples (C; {A, B}) from libsym; the result is a weighted sum over
! the representatives, to be projected onto the group by the caller
! (hess_project).
!**********************************************************************
module scf_hess_1e

  use scf_constants
  use scf_io
  use scf_cint
  use scf_sym, only: sym_triple_weights, sym_pair_weights, sym_abort
  use iso_c_binding
  !$ use omp_lib

  implicit none

  external :: dgemv
  private  :: dgemv

contains

!######################################################################
! hess_add2: second derivatives t (symmetric) of a term that depends on
! the vector between the atoms a and b
!######################################################################
  pure subroutine hess_add2(natm, H, a, b, t)

    integer(is), intent(in) :: natm, a, b
    real(dp), intent(inout) :: H(3,natm,3,natm)
    real(dp), intent(in)    :: t(3,3)

    H(:,a,:,a) = H(:,a,:,a) + t
    H(:,b,:,b) = H(:,b,:,b) + t
    H(:,a,:,b) = H(:,a,:,b) - t
    H(:,b,:,a) = H(:,b,:,a) - transpose(t)

  end subroutine hess_add2

!######################################################################
! hess_add3: second derivatives of a term of three atoms a, b, c:
! taa, tbb (symmetric), tab(x,y) = d_ax d_by; those with respect to c
! follow from translational invariance
!######################################################################
  pure subroutine hess_add3(natm, H, a, b, c, taa, tab, tbb)

    integer(is), intent(in) :: natm, a, b, c
    real(dp), intent(inout) :: H(3,natm,3,natm)
    real(dp), intent(in)    :: taa(3,3), tab(3,3), tbb(3,3)
    real(dp) :: tba(3,3), tac(3,3), tbc(3,3)

    tba = transpose(tab)
    tac = -(taa + tab)
    tbc = -(tbb + tba)
    H(:,a,:,a) = H(:,a,:,a) + taa
    H(:,b,:,b) = H(:,b,:,b) + tbb
    H(:,a,:,b) = H(:,a,:,b) + tab
    H(:,b,:,a) = H(:,b,:,a) + tba
    H(:,a,:,c) = H(:,a,:,c) + tac
    H(:,c,:,a) = H(:,c,:,a) + transpose(tac)
    H(:,b,:,c) = H(:,b,:,c) + tbc
    H(:,c,:,b) = H(:,c,:,b) + transpose(tbc)
    H(:,c,:,c) = H(:,c,:,c) + taa + tbb + tab + tba

  end subroutine hess_add3

!######################################################################
! hess_1e: hk, hv, ho (3,natm,3,natm) = kinetic, nuclear attraction and
! overlap terms (the last with -W)
!######################################################################
  subroutine hess_1e(nao, D, W, natm, zc, hk, hv, ho, nsym, simg)

    integer(is), intent(in) :: nao, natm, nsym, simg(natm,nsym)
    real(dp), intent(in)    :: D(nao,nao), W(nao,nao), zc(natm)
    real(dp), intent(out)   :: hk(3,natm,3,natm), hv(3,natm,3,natm), ho(3,natm,3,natm)

    real(dp), allocatable         :: lk(:,:,:,:), lv(:,:,:,:), lo(:,:,:,:), env(:), g(:)
    real(dp), allocatable, target :: buf(:), cache(:)
    integer(is), allocatable      :: atl(:), wp(:,:), wt3(:,:,:)
    integer(is) :: i, j, ai, aj, c, pc, ie, di, dj, a, b
    real(dp)    :: tii(3,3), tij(3,3), tjj(3,3), f, fw

    hk = 0.0_dp; hv = 0.0_dp; ho = 0.0_dp

    ! weights of the atom pairs {a, b} and triples (c; {a, b})
    allocate(atl(natm), wp(natm,natm), wt3(natm,natm,natm))
    wp = 1
    wt3 = 1
    if (nsym > 1) then
       do c = 1, natm
          atl(c) = c
       enddo
       do a = 1, natm
          call sym_pair_weights(natm, nsym, simg, a, natm, atl, wp(1,a), ie)
          if (ie /= 0) call sym_abort('sym_pair_weights', ie)
          do c = 1, natm
             call sym_triple_weights(natm, nsym, simg, 0_is, c, a, natm, atl, wt3(1,a,c), ie)
             if (ie /= 0) call sym_abort('sym_triple_weights', ie)
          enddo
       enddo
    endif

    !$omp parallel private(lk, lv, lo, env, g, buf, cache, i, j, ai, aj, c, pc, di, dj, tii, tij, tjj, f, fw)
    call blas_sequential()
    allocate(lk(3,natm,3,natm), lv(3,natm,3,natm), lo(3,natm,3,natm), env(cn_env), g(shmax_ao*shmax_ao), &
         buf(9*shmax_ao*shmax_ao), cache(ncache1))
    lk = 0.0_dp; lv = 0.0_dp; lo = 0.0_dp
    env = cenv
    !$omp do schedule(dynamic)
    do i = cn_ao, 1, -1
       di = shn(i); ai = sha(i)
       do j = 1, i
          dj = shn(j); aj = sha(j)
          f = 2.0_dp
          if (i == j) f = 1.0_dp
          if (ai /= aj .and. wp(aj,ai) /= 0) then
             fw = f*real(wp(aj,ai),dp)
             call term(f1e_kin2, i, j, D, fw, env, g, buf, cache, tii)
             call hess_add2(natm, lk, ai, aj, tii)
             call term(f1e_ovl2, i, j, W, -fw, env, g, buf, cache, tii)
             call hess_add2(natm, lo, ai, aj, tii)
          endif
          do c = 1, natm
             if (zc(c) == 0.0_dp .or. wt3(aj,ai,c) == 0) cycle
             if (ai == aj .and. ai == c) cycle
             fw = -zc(c)*f*real(wt3(aj,ai,c),dp)
             pc = catm(2,c)
             env(rinv_orig+1:rinv_orig+3) = cenv(pc+1:pc+3)
             if (aj == c) then
                call term(f1e_rinv_ii, i, j, D, fw, env, g, buf, cache, tii)
                call hess_add2(natm, lv, ai, c, tii)
             else if (ai == c) then
                call term(f1e_rinv_ii, j, i, D, fw, env, g, buf, cache, tjj)
                call hess_add2(natm, lv, aj, c, tjj)
             else
                call term(f1e_rinv_ii, i, j, D, fw, env, g, buf, cache, tii)
                call term(f1e_rinv_ij, i, j, D, fw, env, g, buf, cache, tij)
                if (i == j) then
                   tjj = tii
                else
                   call term(f1e_rinv_ii, j, i, D, fw, env, g, buf, cache, tjj)
                endif
                if (ai == aj) then
                   tii = tii + tjj + tij + transpose(tij)
                   call hess_add2(natm, lv, ai, c, tii)
                else
                   call hess_add3(natm, lv, ai, aj, c, tii, tij, tjj)
                endif
             endif
          enddo
       enddo
    enddo
    !$omp end do
    !$omp critical (hess1e_sum)
    hk = hk + lk
    hv = hv + lv
    ho = ho + lo
    !$omp end critical (hess1e_sum)
    deallocate(lk, lv, lo, env, g, buf, cache)
    call blas_restore()
    !$omp end parallel
    deallocate(atl, wp, wt3)

  contains

    ! t(x,y) = fac sum_mn (integral of component xy of the shells p, q)
    ! P(m,n); the work arrays of the thread are arguments (an internal
    ! procedure does not see the private copies of its host)
    subroutine term(fn, p, q, P1, fac, env1, g1, buf1, cache1, t)
      procedure(cint_fn)      :: fn
      integer(is), intent(in) :: p, q
      real(dp), intent(in)    :: P1(nao,nao), fac
      real(dp), intent(inout) :: env1(*), g1(*)
      real(dp), intent(inout), target :: buf1(*), cache1(*)
      real(dp), intent(out)   :: t(3,3)
      integer(c_int) :: dims(2), shls(2), nz
      integer(is)    :: dp1, dq1, m, n
      real(dp)       :: v(9)

      t = 0.0_dp
      dp1 = shn(p); dq1 = shn(q)
      dims(1) = dp1; dims(2) = dq1
      shls(1) = p - 1; shls(2) = q - 1
      nz = fn(c_loc(buf1), dims, shls, catm, cn_atm, cbas, cn_bas, env1, c_null_ptr, c_loc(cache1))
      if (nz == 0) return
      do n = 1, dq1
         do m = 1, dp1
            g1((n-1)*dp1+m) = P1(sho(p)+m, sho(q)+n)
         enddo
      enddo
      call dgemv('T', dp1*dq1, 9, fac, buf1, dp1*dq1, g1, 1, 0.0_dp, v, 1)
      do m = 1, 3
         do n = 1, 3
            t(m,n) = v(3*(m-1)+n)
         enddo
      enddo
    end subroutine term

  end subroutine hess_1e

!######################################################################
! hess_nuc: second derivatives of the nuclear repulsion energy
!######################################################################
  subroutine hess_nuc(natm, zc, H)

    integer(is), intent(in) :: natm
    real(dp), intent(in)    :: zc(natm)
    real(dp), intent(out)   :: H(3,natm,3,natm)

    integer(is) :: a, b, x, y
    real(dp)    :: r(3), d, t(3,3)

    H = 0.0_dp
    do a = 2, natm
       do b = 1, a-1
          r = cenv(catm(2,a)+1:catm(2,a)+3) - cenv(catm(2,b)+1:catm(2,b)+3)
          d = sqrt(sum(r*r))
          do y = 1, 3
             do x = 1, 3
                t(x,y) = 3.0_dp*r(x)*r(y)/d**5
             enddo
             t(y,y) = t(y,y) - 1.0_dp/d**3
          enddo
          call hess_add2(natm, H, a, b, zc(a)*zc(b)*t)
       enddo
    enddo

  end subroutine hess_nuc

!######################################################################
! hess_project: H <- sum_R R H R^T / nop over the operations of the
! group (sign changes ops(3,nop) and images aimg(natm,nop) of the
! atoms): from a sum over symmetry-unique terms to the complete one
!######################################################################
  subroutine hess_project(natm, nop, ops, aimg, H)

    integer(is), intent(in) :: natm, nop, ops(3,nop), aimg(natm,nop)
    real(dp), intent(inout) :: H(3,natm,3,natm)

    real(dp), allocatable :: P(:,:,:,:)
    integer(is) :: k, a, b, x, y

    if (nop < 2) return
    allocate(P(3,natm,3,natm))
    P = 0.0_dp
    do k = 1, nop
       do b = 1, natm
          do y = 1, 3
             do a = 1, natm
                do x = 1, 3
                   P(x,aimg(a,k),y,aimg(b,k)) = P(x,aimg(a,k),y,aimg(b,k)) + &
                        real(ops(x,k)*ops(y,k),dp)*H(x,a,y,b)
                enddo
             enddo
          enddo
       enddo
    enddo
    H = P/real(nop,dp)
    deallocate(P)

  end subroutine hess_project

end module scf_hess_1e
