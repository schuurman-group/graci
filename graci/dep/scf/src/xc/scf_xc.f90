!**********************************************************************
! scf_xc: exchange-correlation functionals through libxc's C API (the
! libxc build shipped with PySCF, so the parameters are PySCF's). The
! functional is the list of (libxc id, family, coefficient) that PySCF's
! parse_xc returns; the components are evaluated and summed with their
! coefficients (as pyscf.dft.libxc.eval_xc does), without density
! thresholds or external parameters of our own. Outputs are PySCF's
! potential weights per grid point:
!   polarised:   w_s(1) = 1/2 w vrho_s,
!                w_s(1+c) = w (2 vsigma_ss d_c rho_s + vsigma_ab d_c rho_s')
!   unpolarised: w(1) = 1/2 w vrho, w(1+c) = 2 w vsigma d_c rho
! (the 1/2 on the density weight goes with the V = T + T^T assembly).
! Evaluations with the shared, initialised functionals are made from
! several OpenMP threads, as PySCF's libxc interface does.
!
! Second derivatives (xc_second) are kept per point in the table fx(np,
! xc_nfx()) and applied to first-order densities by xc_kernel: potential
! variables u_s(1) = d(vrho_s), u_s(1+c) = d(2 vsigma_ss d_c rho_s +
! vsigma_ab d_c rho_s'), without weights and without the factor 1/2.
!**********************************************************************
module scf_xc

  use scf_constants
  use iso_c_binding

  implicit none

  integer(is)                 :: nfunc = 0, xc_fam = 0, xc_nspin = 0   ! xc_fam: 0 none, 1 LDA, 2 GGA
  integer(c_int), allocatable :: fid(:), ffam(:)
  real(dp), allocatable       :: fcoef(:)
  type(c_ptr), allocatable    :: fptr(:)

  interface
     function xc_func_alloc() bind(c, name='xc_func_alloc') result(p)
       import :: c_ptr
       type(c_ptr) :: p
     end function xc_func_alloc
     function xc_func_init(p, id, nspin) bind(c, name='xc_func_init') result(ierr)
       import :: c_ptr, c_int
       type(c_ptr), value    :: p
       integer(c_int), value :: id, nspin
       integer(c_int)        :: ierr
     end function xc_func_init
     subroutine xc_func_end(p) bind(c, name='xc_func_end')
       import :: c_ptr
       type(c_ptr), value :: p
     end subroutine xc_func_end
     subroutine xc_func_free(p) bind(c, name='xc_func_free')
       import :: c_ptr
       type(c_ptr), value :: p
     end subroutine xc_func_free
     subroutine xc_lda_exc_vxc(p, np, rho, zk, vrho) bind(c, name='xc_lda_exc_vxc')
       import :: c_ptr, c_size_t, c_double
       type(c_ptr), value       :: p
       integer(c_size_t), value :: np
       real(c_double)           :: rho(*), zk(*), vrho(*)
     end subroutine xc_lda_exc_vxc
     subroutine xc_gga_exc_vxc(p, np, rho, sigma, zk, vrho, vsigma) bind(c, name='xc_gga_exc_vxc')
       import :: c_ptr, c_size_t, c_double
       type(c_ptr), value       :: p
       integer(c_size_t), value :: np
       real(c_double)           :: rho(*), sigma(*), zk(*), vrho(*), vsigma(*)
     end subroutine xc_gga_exc_vxc
     subroutine xc_lda_fxc(p, np, rho, v2rho2) bind(c, name='xc_lda_fxc')
       import :: c_ptr, c_size_t, c_double
       type(c_ptr), value       :: p
       integer(c_size_t), value :: np
       real(c_double)           :: rho(*), v2rho2(*)
     end subroutine xc_lda_fxc
     subroutine xc_gga_fxc(p, np, rho, sigma, v2rho2, v2rhosigma, v2sigma2) bind(c, name='xc_gga_fxc')
       import :: c_ptr, c_size_t, c_double
       type(c_ptr), value       :: p
       integer(c_size_t), value :: np
       real(c_double)           :: rho(*), sigma(*), v2rho2(*), v2rhosigma(*), v2sigma2(*)
     end subroutine xc_gga_fxc
     subroutine xc_gga_vxc(p, np, rho, sigma, vrho, vsigma) bind(c, name='xc_gga_vxc')
       import :: c_ptr, c_size_t, c_double
       type(c_ptr), value       :: p
       integer(c_size_t), value :: np
       real(c_double)           :: rho(*), sigma(*), vrho(*), vsigma(*)
     end subroutine xc_gga_vxc
  end interface

contains

!######################################################################
! xc_setup: (re)initialise the functional components for nspin (1 or 2);
! fam(i): 1 LDA, 2 GGA; ierr 1: unsupported family, 2: libxc init error
!######################################################################
  subroutine xc_setup(nf, ids, fam, coefs, nspin, ierr)

    integer(is), intent(in)  :: nf, ids(nf), fam(nf), nspin
    real(dp), intent(in)     :: coefs(nf)
    integer(is), intent(out) :: ierr
    integer(is)              :: i

    ierr = 0
    call xc_release()
    nfunc = nf
    xc_fam = 0
    if (nf == 0) return
    allocate(fid(nf), ffam(nf), fcoef(nf), fptr(nf))
    do i = 1, nf
       if (fam(i) /= 1 .and. fam(i) /= 2) then
          ierr = 1
          return
       endif
       fid(i) = int(ids(i), c_int)
       ffam(i) = int(fam(i), c_int)
       fcoef(i) = coefs(i)
       xc_fam = max(xc_fam, fam(i))
       fptr(i) = xc_func_alloc()
       if (xc_func_init(fptr(i), fid(i), int(nspin, c_int)) /= 0) then
          ierr = 2
          return
       endif
    enddo
    xc_nspin = nspin

  end subroutine xc_setup

  subroutine xc_release()
    integer(is) :: i
    if (allocated(fptr)) then
       do i = 1, size(fptr)
          if (c_associated(fptr(i))) then
             call xc_func_end(fptr(i))
             call xc_func_free(fptr(i))
          endif
       enddo
       deallocate(fptr, fid, ffam, fcoef)
    endif
    nfunc = 0
    xc_fam = 0
    xc_nspin = 0
  end subroutine xc_release

!######################################################################
! xc_eval_pol: spin-polarised evaluation on np points. ra, rb (np,4):
! density and its x, y, z derivatives per spin (only column 1 for LDA);
! w: weights; wa, wb (np,4) potential weights; exc += sum w (ra+rb) exc;
! eq (optional): the energy density (ra+rb) exc per point, unweighted
!######################################################################
  subroutine xc_eval_pol(np, ra, rb, w, wa, wb, exc, eq)

    integer(is), intent(in) :: np
    real(dp), intent(in)    :: ra(np,4), rb(np,4), w(np)
    real(dp), intent(out)   :: wa(np,4), wb(np,4)
    real(dp), intent(inout) :: exc
    real(dp), intent(out), optional :: eq(np)

    real(dp), allocatable :: rho(:,:), sig(:,:), zk(:), vr(:,:), vs(:,:), zt(:), vrt(:,:), vst(:,:)
    integer(is) :: i, g, c
    integer(c_size_t) :: n

    n = int(np, c_size_t)
    allocate(rho(2,np), sig(3,np), zk(np), vr(2,np), vs(3,np), zt(np), vrt(2,np), vst(3,np))
    do g = 1, np
       rho(1,g) = ra(g,1)
       rho(2,g) = rb(g,1)
    enddo
    if (xc_fam == 2) then
       do g = 1, np
          sig(1,g) = ra(g,2)*ra(g,2) + ra(g,3)*ra(g,3) + ra(g,4)*ra(g,4)
          sig(2,g) = ra(g,2)*rb(g,2) + ra(g,3)*rb(g,3) + ra(g,4)*rb(g,4)
          sig(3,g) = rb(g,2)*rb(g,2) + rb(g,3)*rb(g,3) + rb(g,4)*rb(g,4)
       enddo
    endif
    zk = 0.0_dp; vr = 0.0_dp; vs = 0.0_dp
    do i = 1, nfunc
       if (ffam(i) == 2) then
          call xc_gga_exc_vxc(fptr(i), n, rho, sig, zt, vrt, vst)
          vs = vs + fcoef(i)*vst
       else
          call xc_lda_exc_vxc(fptr(i), n, rho, zt, vrt)
       endif
       zk = zk + fcoef(i)*zt
       vr = vr + fcoef(i)*vrt
    enddo
    do g = 1, np
       exc = exc + w(g)*(rho(1,g) + rho(2,g))*zk(g)
       wa(g,1) = 0.5_dp*w(g)*vr(1,g)
       wb(g,1) = 0.5_dp*w(g)*vr(2,g)
    enddo
    if (present(eq)) then
       do g = 1, np
          eq(g) = (rho(1,g) + rho(2,g))*zk(g)
       enddo
    endif
    if (xc_fam == 2) then
       do c = 2, 4
          do g = 1, np
             wa(g,c) = w(g)*(2.0_dp*vs(1,g)*ra(g,c) + vs(2,g)*rb(g,c))
             wb(g,c) = w(g)*(2.0_dp*vs(3,g)*rb(g,c) + vs(2,g)*ra(g,c))
          enddo
       enddo
    else
       wa(:,2:4) = 0.0_dp
       wb(:,2:4) = 0.0_dp
    endif
    deallocate(rho, sig, zk, vr, vs, zt, vrt, vst)

  end subroutine xc_eval_pol

!######################################################################
! xc_eval_unpol: closed-shell evaluation; r (np,4) total density and its
! derivatives; wv (np,4) potential weights; exc += sum w r exc; eq
! (optional): the energy density r exc per point, unweighted
!######################################################################
  subroutine xc_eval_unpol(np, r, w, wv, exc, eq)

    integer(is), intent(in) :: np
    real(dp), intent(in)    :: r(np,4), w(np)
    real(dp), intent(out)   :: wv(np,4)
    real(dp), intent(inout) :: exc
    real(dp), intent(out), optional :: eq(np)

    real(dp), allocatable :: rho(:), sig(:), zk(:), vr(:), vs(:), zt(:), vrt(:), vst(:)
    integer(is) :: i, g, c
    integer(c_size_t) :: n

    n = int(np, c_size_t)
    allocate(rho(np), sig(np), zk(np), vr(np), vs(np), zt(np), vrt(np), vst(np))
    do g = 1, np
       rho(g) = r(g,1)
    enddo
    if (xc_fam == 2) then
       do g = 1, np
          sig(g) = r(g,2)*r(g,2) + r(g,3)*r(g,3) + r(g,4)*r(g,4)
       enddo
    endif
    zk = 0.0_dp; vr = 0.0_dp; vs = 0.0_dp
    do i = 1, nfunc
       if (ffam(i) == 2) then
          call xc_gga_exc_vxc(fptr(i), n, rho, sig, zt, vrt, vst)
          vs = vs + fcoef(i)*vst
       else
          call xc_lda_exc_vxc(fptr(i), n, rho, zt, vrt)
       endif
       zk = zk + fcoef(i)*zt
       vr = vr + fcoef(i)*vrt
    enddo
    do g = 1, np
       exc = exc + w(g)*rho(g)*zk(g)
       wv(g,1) = 0.5_dp*w(g)*vr(g)
    enddo
    if (present(eq)) then
       do g = 1, np
          eq(g) = rho(g)*zk(g)
       enddo
    endif
    if (xc_fam == 2) then
       do c = 2, 4
          do g = 1, np
             wv(g,c) = 2.0_dp*w(g)*vs(g)*r(g,c)
          enddo
       enddo
    else
       wv(:,2:4) = 0.0_dp
    endif
    deallocate(rho, sig, zk, vr, vs, zt, vrt, vst)

  end subroutine xc_eval_unpol

!######################################################################
! xc_nfx: columns of the table of second derivatives
!   unpolarised: vsigma, v2rho2, v2rhosigma, v2sigma2
!   polarised:   vsigma (aa, ab, bb), v2rho2 (aa, ab, bb), v2rhosigma
!                (a aa, a ab, a bb, b aa, b ab, b bb), v2sigma2 (aa aa,
!                aa ab, aa bb, ab ab, ab bb, bb bb)
!   (LDA: the columns of v2rho2 only)
!######################################################################
  pure integer(is) function xc_nfx()
    if (xc_nspin == 2) then
       xc_nfx = 18
       if (xc_fam == 1) xc_nfx = 3
    else
       xc_nfx = 4
       if (xc_fam == 1) xc_nfx = 1
    endif
  end function xc_nfx

!######################################################################
! xc_second: table fx(np,xc_nfx()) for the densities ra, rb (np,4) (rb is
! not referenced for the unpolarised functional, ra: total density)
!######################################################################
  subroutine xc_second(np, ra, rb, fx)

    integer(is), intent(in) :: np
    real(dp), intent(in)    :: ra(np,4), rb(np,4)
    real(dp), intent(out)   :: fx(np,*)

    real(dp)          :: rho(2*np), sig(3*np), vr(2*np), vs(3*np), t1(3*np), t2(6*np), t3(6*np)
    integer(is)       :: i, g, n1, n2, n3, ncol
    integer(c_size_t) :: n

    n = int(np, c_size_t)
    ncol = xc_nfx()
    fx(:,1:ncol) = 0.0_dp
    if (xc_nspin == 2) then
       n1 = 3; n2 = 6; n3 = 6
       do g = 1, np
          rho(2*g-1) = ra(g,1)
          rho(2*g)   = rb(g,1)
       enddo
       if (xc_fam == 2) then
          do g = 1, np
             sig(3*g-2) = ra(g,2)*ra(g,2) + ra(g,3)*ra(g,3) + ra(g,4)*ra(g,4)
             sig(3*g-1) = ra(g,2)*rb(g,2) + ra(g,3)*rb(g,3) + ra(g,4)*rb(g,4)
             sig(3*g)   = rb(g,2)*rb(g,2) + rb(g,3)*rb(g,3) + rb(g,4)*rb(g,4)
          enddo
       endif
    else
       n1 = 1; n2 = 1; n3 = 1
       do g = 1, np
          rho(g) = ra(g,1)
       enddo
       if (xc_fam == 2) then
          do g = 1, np
             sig(g) = ra(g,2)*ra(g,2) + ra(g,3)*ra(g,3) + ra(g,4)*ra(g,4)
          enddo
       endif
    endif
    do i = 1, nfunc
       if (ffam(i) == 2) then
          call xc_gga_vxc(fptr(i), n, rho, sig, vr, vs)
          call xc_gga_fxc(fptr(i), n, rho, sig, t1, t2, t3)
          call add(n1, vs, 0_is)
          call add(n1, t1, n1)
          call add(n2, t2, 2*n1)
          call add(n3, t3, 2*n1+n2)
       else
          call xc_lda_fxc(fptr(i), n, rho, t1)
          if (xc_fam == 2) then
             call add(n1, t1, n1)
          else
             call add(n1, t1, 0_is)
          endif
       endif
    enddo

  contains

    subroutine add(m, t, off)
      integer(is), intent(in) :: m, off
      real(dp), intent(in)    :: t(m,np)
      integer(is) :: k, q
      do k = 1, m
         do q = 1, np
            fx(q,off+k) = fx(q,off+k) + fcoef(i)*t(k,q)
         enddo
      enddo
    end subroutine add

  end subroutine xc_second

!######################################################################
! xc_kernel: first-order potential variables ua, ub (np,nc), nc = 1 (LDA)
! or 4, of the first-order densities da, db (np,nc) at the densities ra,
! rb; for the unpolarised functional rb, db, ub are not referenced and
! ra, da are total densities
!######################################################################
  pure subroutine xc_kernel(np, nc, fx, ra, rb, da, db, ua, ub)

    integer(is), intent(in) :: np, nc
    real(dp), intent(in)    :: fx(np,*), ra(np,4), rb(np,4), da(np,nc), db(np,nc)
    real(dp), intent(inout) :: ua(np,nc), ub(np,nc)

    integer(is) :: g, c
    real(dp)    :: s1(np), s2(np), s3(np), p1(np), p2(np), p3(np)

    if (xc_nspin == 2) then
       if (nc == 1) then
          do g = 1, np
             ua(g,1) = fx(g,1)*da(g,1) + fx(g,2)*db(g,1)
             ub(g,1) = fx(g,2)*da(g,1) + fx(g,3)*db(g,1)
          enddo
          return
       endif
       ! first-order sigma, then the first-order vrho and vsigma
       do g = 1, np
          s1(g) = 2.0_dp*(ra(g,2)*da(g,2) + ra(g,3)*da(g,3) + ra(g,4)*da(g,4))
          s2(g) = ra(g,2)*db(g,2) + ra(g,3)*db(g,3) + ra(g,4)*db(g,4) &
               + rb(g,2)*da(g,2) + rb(g,3)*da(g,3) + rb(g,4)*da(g,4)
          s3(g) = 2.0_dp*(rb(g,2)*db(g,2) + rb(g,3)*db(g,3) + rb(g,4)*db(g,4))
       enddo
       do g = 1, np
          ua(g,1) = fx(g,4)*da(g,1) + fx(g,5)*db(g,1) + fx(g,7)*s1(g) + fx(g,8)*s2(g) + fx(g,9)*s3(g)
          ub(g,1) = fx(g,5)*da(g,1) + fx(g,6)*db(g,1) + fx(g,10)*s1(g) + fx(g,11)*s2(g) + fx(g,12)*s3(g)
          p1(g) = fx(g,7)*da(g,1) + fx(g,10)*db(g,1) + fx(g,13)*s1(g) + fx(g,14)*s2(g) + fx(g,15)*s3(g)
          p2(g) = fx(g,8)*da(g,1) + fx(g,11)*db(g,1) + fx(g,14)*s1(g) + fx(g,16)*s2(g) + fx(g,17)*s3(g)
          p3(g) = fx(g,9)*da(g,1) + fx(g,12)*db(g,1) + fx(g,15)*s1(g) + fx(g,17)*s2(g) + fx(g,18)*s3(g)
       enddo
       do c = 2, 4
          do g = 1, np
             ua(g,c) = 2.0_dp*(p1(g)*ra(g,c) + fx(g,1)*da(g,c)) + p2(g)*rb(g,c) + fx(g,2)*db(g,c)
             ub(g,c) = 2.0_dp*(p3(g)*rb(g,c) + fx(g,3)*db(g,c)) + p2(g)*ra(g,c) + fx(g,2)*da(g,c)
          enddo
       enddo
    else
       if (nc == 1) then
          do g = 1, np
             ua(g,1) = fx(g,1)*da(g,1)
          enddo
          return
       endif
       do g = 1, np
          s1(g) = 2.0_dp*(ra(g,2)*da(g,2) + ra(g,3)*da(g,3) + ra(g,4)*da(g,4))
          ua(g,1) = fx(g,2)*da(g,1) + fx(g,3)*s1(g)
          p1(g) = 2.0_dp*(fx(g,3)*da(g,1) + fx(g,4)*s1(g))
       enddo
       do c = 2, 4
          do g = 1, np
             ua(g,c) = p1(g)*ra(g,c) + 2.0_dp*fx(g,1)*da(g,c)
          enddo
       enddo
    endif

  end subroutine xc_kernel

end module scf_xc
