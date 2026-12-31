!**********************************************************************
! scf_grad_1e: one-electron parts of nuclear gradients and the nuclear
! repulsion gradient, from libcint shell-pair integrals contracted as
! they are made (no natm x nao^2 arrays). For densities D and
! energy-weighted densities W (symmetric):
!   kinetic      v = sum (grad m|T|n) D_mn over an unordered shell pair
!                on different atoms: g(A_m) -= 2v, g(A_n) += 2v
!   overlap      v = sum (grad m|n) W_mn:  g(A_m) += 2v, g(A_n) -= 2v
!   attraction   v = sum (grad m|1/r_C|n) D_mn over ordered shell pairs
!                and nuclei C not on the atom of m:
!                g(A_m) += 2 Z_C v, g(C) -= 2 Z_C v
! (the same-atom terms cancel by translational invariance). OpenMP over
! the first shell; each thread has its own copy of env for the origin
! of 1/r_C.
!
! Petite list (grad_1e with the images of the atoms under a group of
! operations, for D and W totally symmetric under it): the kinetic and
! overlap terms run over the representatives of the unordered atom
! pairs, the attraction terms over those of the ordered atom triples
! (atom of m; atom of n, C), each with the size of its orbit as weight
! (libsym). The results are weighted sums over the representatives,
! to be projected by the caller onto the totally symmetric vectors.
!**********************************************************************
module scf_grad_1e

  use scf_constants
  use scf_io
  use scf_cint
  use scf_sym, only: sym_lead_atoms, sym_triple_weights, sym_pair_weights, sym_abort
  use iso_c_binding
  !$ use omp_lib

  implicit none

  real(dp), external :: ddot
  private :: ddot

contains

!######################################################################
! grad_1e: gk, gv, go (3,natm,nvec) = kinetic, nuclear attraction and
! overlap parts for nvec pairs D(nao,nao,v), W(nao,nao,v); zc: nuclear
! charges
! nsym, simg(natm,nsym) (optional): petite list for the operations with
! the atom images simg (a table that libsym's sym_check_images accepts)
!######################################################################
  subroutine grad_1e(nvec, nao, D, W, natm, zc, gk, gv, go, nsym, simg)

    integer(is), intent(in) :: nvec, nao, natm
    real(dp), intent(in)    :: D(nao,nao,nvec), W(nao,nao,nvec), zc(natm)
    real(dp), intent(out)   :: gk(3,natm,nvec), gv(3,natm,nvec), go(3,natm,nvec)
    integer(is), intent(in), optional :: nsym, simg(natm,*)

    real(dp), allocatable         :: lk(:,:,:), lv(:,:,:), lo(:,:,:), env(:)
    real(dp), allocatable, target :: buf(:), cache(:)
    integer(is), allocatable      :: sg(:,:), lead(:), atl(:), wp(:), wv(:)
    integer(is)    :: i, j, di, dj, io, jo, ai, aj, c, v, x, b, n, pc, ns, ie, ajw
    integer(c_int) :: dims(2), shls(2), nz
    real(dp)       :: val, wt
    logical        :: petite

    gk = 0.0_dp; gv = 0.0_dp; go = 0.0_dp

    ! petite list: images of the atoms, atoms that lead representatives
    petite = .false.
    ns = 1
    if (present(nsym) .and. present(simg)) then
       if (nsym > 1) then
          petite = .true.
          ns = nsym
          allocate(sg(natm,ns), lead(natm), atl(natm))
          sg = simg(:,1:ns)
          do c = 1, natm
             atl(c) = c
          enddo
          call sym_lead_atoms(natm, ns, sg, lead, ie)
          if (ie /= 0) call sym_abort('sym_lead_atoms', ie)
       endif
    endif

    !$omp parallel private(lk, lv, lo, env, buf, cache, i, j, di, dj, io, jo, ai, aj, c, v, x, b, n, pc, &
    !$omp&                 dims, shls, nz, val, wp, wv, wt, ie, ajw)
    call blas_sequential()
    allocate(lk(3,natm,nvec), lv(3,natm,nvec), lo(3,natm,nvec), env(cn_env), buf(3*shmax_ao*shmax_ao), &
         cache(ncache1), wp(natm), wv(natm))
    lk = 0.0_dp; lv = 0.0_dp; lo = 0.0_dp
    env = cenv
    !$omp do schedule(dynamic)
    do i = 1, cn_ao
       di = shn(i); io = sho(i); ai = sha(i)
       shls(1) = i - 1
       dims(1) = di
       ! weights of the atom pairs {ai, .}
       if (petite) then
          call sym_pair_weights(natm, ns, sg, ai, natm, atl, wp, ie)
          if (ie /= 0) call sym_abort('sym_pair_weights', ie)
       endif
       ajw = 0
       do j = 1, cn_ao
          dj = shn(j); jo = sho(j); aj = sha(j)
          shls(2) = j - 1
          dims(2) = dj
          n = di*dj
          wt = 1.0_dp
          if (petite) wt = real(wp(aj),dp)
          if (j < i .and. aj /= ai .and. wt /= 0.0_dp) then
             nz = f1e_kin(c_loc(buf), dims, shls, catm, cn_atm, cbas, cn_bas, env, c_null_ptr, c_loc(cache))
             if (nz /= 0) then
                do v = 1, nvec
                   do x = 1, 3
                      val = 0.0_dp
                      do b = 1, dj
                         val = val + ddot(di, buf((x-1)*n+(b-1)*di+1), 1, D(io+1,jo+b,v), 1)
                      enddo
                      val = wt*val
                      lk(x,ai,v) = lk(x,ai,v) - 2.0_dp*val
                      lk(x,aj,v) = lk(x,aj,v) + 2.0_dp*val
                   enddo
                enddo
             endif
             nz = f1e_ovl(c_loc(buf), dims, shls, catm, cn_atm, cbas, cn_bas, env, c_null_ptr, c_loc(cache))
             if (nz /= 0) then
                do v = 1, nvec
                   do x = 1, 3
                      val = 0.0_dp
                      do b = 1, dj
                         val = val + ddot(di, buf((x-1)*n+(b-1)*di+1), 1, W(io+1,jo+b,v), 1)
                      enddo
                      val = wt*val
                      lo(x,ai,v) = lo(x,ai,v) + 2.0_dp*val
                      lo(x,aj,v) = lo(x,aj,v) - 2.0_dp*val
                   enddo
                enddo
             endif
          endif
          ! weights of the atom triples (ai; aj, .), made when aj changes
          if (petite) then
             if (lead(ai) == 0) cycle
             if (aj /= ajw) then
                call sym_triple_weights(natm, ns, sg, 1_is, ai, aj, natm, atl, wv, ie)
                if (ie /= 0) call sym_abort('sym_triple_weights', ie)
                ajw = aj
             endif
          endif
          do c = 1, natm
             if (c == ai .or. zc(c) == 0.0_dp) cycle
             wt = 1.0_dp
             if (petite) then
                if (wv(c) == 0) cycle
                wt = real(wv(c),dp)
             endif
             pc = catm(2,c)
             env(rinv_orig+1:rinv_orig+3) = cenv(pc+1:pc+3)
             nz = f1e_rinv(c_loc(buf), dims, shls, catm, cn_atm, cbas, cn_bas, env, c_null_ptr, c_loc(cache))
             if (nz == 0) cycle
             do v = 1, nvec
                do x = 1, 3
                   val = 0.0_dp
                   do b = 1, dj
                      val = val + ddot(di, buf((x-1)*n+(b-1)*di+1), 1, D(io+1,jo+b,v), 1)
                   enddo
                   val = 2.0_dp*wt*zc(c)*val
                   lv(x,ai,v) = lv(x,ai,v) + val
                   lv(x,c,v)  = lv(x,c,v) - val
                enddo
             enddo
          enddo
       enddo
    enddo
    !$omp end do
    !$omp critical (grad1e_sum)
    gk = gk + lk
    gv = gv + lv
    go = go + lo
    !$omp end critical (grad1e_sum)
    deallocate(lk, lv, lo, env, buf, cache, wp, wv)
    call blas_restore()
    !$omp end parallel
    if (petite) deallocate(sg, lead, atl)

  end subroutine grad_1e

!######################################################################
! grad_nuc: gradient of the nuclear repulsion energy (coordinates of
! the first natm atoms of the libcint arrays)
!######################################################################
  subroutine grad_nuc(natm, zc, g)

    integer(is), intent(in) :: natm
    real(dp), intent(in)    :: zc(natm)
    real(dp), intent(out)   :: g(3,natm)

    integer(is) :: a, b, pa, pb
    real(dp)    :: r(3), d

    g = 0.0_dp
    do a = 1, natm
       pa = catm(2,a)
       do b = 1, natm
          if (b == a) cycle
          pb = catm(2,b)
          r = cenv(pa+1:pa+3) - cenv(pb+1:pb+3)
          d = sqrt(sum(r*r))
          g(:,a) = g(:,a) - zc(a)*zc(b)*r/d**3
       enddo
    enddo

  end subroutine grad_nuc

end module scf_grad_1e
