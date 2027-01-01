!**********************************************************************
! mrsf_xcgrid: exchange-correlation grid contractions of the MRSF
! gradient. PySCF supplies, once, the quadrature weights, the libxc
! functional derivatives and the AO values on the grid (optionally
! cached here); the kernel action on factor-pair densities and the XC
! probe (gradient) terms are evaluated here without forming any
! nao x nao matrix.
!
! Grid data (PySCF conventions): ncomp = 1 (LDA: AO values) or 4 (GGA:
! value, d/dx, d/dy, d/dz); ndc = ncomp density components (rho, drho);
!   fxc(g, y, t, x, s) = d2 f / d rho_{s,x} d rho_{t,y}   (PySCF fxc[s,x,t,y,g])
!   vxc(g, x, s)       = d f / d rho_{s,x}                (PySCF vxc[s,x,g])
! AO blocks arrive in PySCF's native buffer layout, ao(g, mu, c) with
! the grid point fastest (zero copy); all elementwise work runs on
! unit-stride grid vectors and all contractions are dgemm calls.
!
! Symmetric AO densities are given as factor pairs D = L R^T + R L^T with
! hole-width factors L, R (nao x k); R may be the hole MO block C_H, whose
! grid values are cached (psiH). The kernel potential of a density,
!   V^t_{mu nu} = sum_g [ wv0 phi_mu phi_nu + sum_c wv_c (d_c phi_mu phi_nu + phi_mu d_c phi_nu) ],
!   wv(g, y, t) = w(g) sum_{s,x} rho1(g, x, s) fxc(g, y, t, x, s),
! is projected onto the HP and HH blocks through the (nocca x nao)
! matrices M = sum_g [ psi_H^T aow + (C_H^T aow^T) phi ],
! aow = wv0/2 phi + sum_c wv_c d_c phi, so that V_HP = M C_P, V_HH = M C_H.
!
! Storage: cached AO values block-contiguous in the flat array aoc, block
! ib starting at aoff(ib)+1 with layout (nb, nao, ncomp); psiH likewise
! (nb, nocca, ncomp) at poff(ib)+1. A kernel evaluation is bracketed by
! xc_begin / [xc_cached | xc_block per block] / xc_end, so that the AO
! values can also be streamed in from PySCF when the cache does not fit
! the memory budget; the probe terms (xc_probe_*) always stream the AO
! values with the derivatives they need.
!
! Point-group symmetry: the grid can be the symmetry-unique points (one
! per orbit) with the weights times the sizes of the orbits. A sum over
! it is the skeleton of the full sum: right for totally symmetric
! densities after projection of the result. After xc_set_symmetry the
! linear operator xc_zvec takes care of that itself: every vector is split into its irrep parts (product of the irreps of
! particle and hole), each part is one vector of the pass over the grid,
! and the elements of the same irrep are kept in its result. All other
! entries return skeleton sums: the caller (mrsf_xc.py) makes the passes
! over sign-flipped densities and the projections.
!**********************************************************************
module mrsf_xcgrid

  use iso_c_binding, only: c_int
  use mrsf_constants
  use mrsf_global
  use mrsf_io
!$ use omp_lib

  implicit none

#ifdef USE_MKL
  interface
     function mkl_threads_local(nt) bind(c, name='MKL_Set_Num_Threads_Local') result(prev)
       import :: c_int
       integer(c_int), value :: nt
       integer(c_int)        :: prev
     end function mkl_threads_local
  end interface
#endif

  integer, parameter       :: i8 = selected_int_kind(18)
  integer(is)              :: ngrid = 0, nblocks = 0, ncomp = 0, ndc = 0, nao_g = 0
  integer(is), allocatable :: gbeg(:), gend(:)
  integer(i8), allocatable :: aoff(:), poff(:)
  real(dp), allocatable    :: aoc(:)               ! cached AO values (see above)
  real(dp), allocatable    :: psiH(:)              ! hole MOs on the grid
  real(dp), allocatable    :: wgt(:)               ! (ngrid)
  real(dp), allocatable    :: fxcw(:,:,:,:,:)      ! (ndc,2,ndc,2,ngrid): w * fxc at (y,t,x,s,g)
  real(dp), allocatable    :: vxc(:,:,:)           ! (ngrid, ndc, 2)
  real(dp), allocatable    :: CHg(:,:), CPg(:,:)   ! (nao, nocca), (nao, nvirb)
  logical                  :: xc_ready = .false., ao_cached = .false.
  logical                  :: ref_ready = .false.     ! reference-density kernel installed
  ! quadratic-form probe: densities P = B S B^T, B = [C_H | Bexp]
  logical                  :: probe_q = .false.
  integer(is)              :: nexp_q = 0, maxnb_q = 0, nst_q = 0
  real(dp), allocatable    :: Bexp_q(:,:), Sq(:,:,:,:), Bq(:,:,:,:), Wq(:,:,:,:)
  integer(is), allocatable :: nbq(:,:), idxq(:,:,:)
  ! evaluation in progress
  integer(is)              :: kcur = 0, nvcur = 0
  real(dp), allocatable    :: Lcur(:,:,:,:), Rcur(:,:,:,:)   ! (nao, k, 2, nvec)
  integer(is), allocatable :: rch(:,:)                        ! (2, nvec): 1 -> R = C_H
  real(dp), allocatable    :: Macc(:,:,:,:)                   ! (nocca, nao, 2, nvec)
  real(dp), allocatable    :: tacc(:,:,:)                     ! (nao, 3, nst+1)
  real(dp)                 :: tstart = 0.0_dp
  ! second-derivative AO component of d_x d_c (1-based PySCF order:
  ! xx xy xz yy yz zz = 5..10)
  integer(is), parameter   :: d2idx(3,3) = reshape((/5,6,7, 6,8,9, 7,9,10/), (/3,3/))
  ! symmetry-unique points: irreps (0-based ids, product = exclusive or) of
  ! the hole and particle MOs; parts of a vector below part_tol times its
  ! largest element are rounding errors and are left out
  logical                  :: sym_on = .false.
  integer(is), allocatable :: irrHg(:), irrPg(:)
  real(dp), parameter      :: part_tol = 1.0e-12_dp
  ! timings
  real(dp)                 :: time_xc = 0.0_dp, time_probe = 0.0_dp
  integer(is)              :: nxc_calls = 0, nxc_vecs = 0, nprobe_calls = 0
  real(dp)                 :: tpart(6) = 0.0_dp   ! kernel: psi, rho, wv, aow, projection, misc
  real(dp)                 :: tzv(5) = 0.0_dp     ! Z-vector kernel (xc_zvec): psi, rho, wv, aow, projection

contains

!######################################################################
! xc_init_grid: grid dimensions and blocks, weights, MO blocks and the
! AO cache (no kernel: the reference kernel is installed separately by
! xc_set_ref_kernel)
!######################################################################
  subroutine xc_init_grid(nao1, ngrid1, ncomp1, nv1, nblocks1, gbeg1, gend1, wgt1, CH1, CP1, cache_ao)

    integer(is), intent(in) :: nao1, ngrid1, ncomp1, nv1, nblocks1
    integer(is), intent(in) :: gbeg1(nblocks1), gend1(nblocks1)
    real(dp), intent(in)    :: wgt1(ngrid1)
    real(dp), intent(in)    :: CH1(nao1,nocca), CP1(nao1,nvirb)
    logical, intent(in)     :: cache_ao

    integer(is) :: ib

    call xc_free()
    nao_g = nao1; ngrid = ngrid1; ncomp = ncomp1; ndc = nv1; nblocks = nblocks1
    if (ndc /= ncomp) call mrsf_error('xc_init_grid: nv must equal ncomp')
    allocate(gbeg(nblocks), gend(nblocks), aoff(nblocks), poff(nblocks))
    gbeg = gbeg1; gend = gend1
    do ib = 1, nblocks
       aoff(ib) = int(ncomp,i8)*int(nao_g,i8)*int(gbeg(ib)-1,i8)
       poff(ib) = int(ncomp,i8)*int(nocca,i8)*int(gbeg(ib)-1,i8)
    enddo
    allocate(wgt(ngrid)); wgt = wgt1
    allocate(CHg(nao_g,nocca), CPg(nao_g,nvirb))
    CHg = CH1; CPg = CP1
    ao_cached = cache_ao
    if (ao_cached) then
       allocate(aoc(int(ncomp,i8)*int(nao_g,i8)*int(ngrid,i8)))
       allocate(psiH(int(ncomp,i8)*int(nocca,i8)*int(ngrid,i8)))
    endif
    xc_ready = .true.

  end subroutine xc_init_grid

!######################################################################
! xc_set_symmetry: the grid of xc_init_grid is the set of the symmetry-
! unique points (weights times orbit sizes); irreps of the hole and
! particle MOs
!######################################################################
  subroutine xc_set_symmetry(irrH1, irrP1)

    integer(is), intent(in) :: irrH1(nocca), irrP1(nvirb)

    if (.not. xc_ready) call mrsf_error('xc_set_symmetry: grid not initialised')
    if (min(minval(irrH1), minval(irrP1)) < 0 .or. max(maxval(irrH1), maxval(irrP1)) > 7) &
         call mrsf_error('xc_set_symmetry: irrep out of range')
    if (allocated(irrHg)) deallocate(irrHg, irrPg)
    allocate(irrHg(nocca), irrPg(nvirb))
    irrHg = irrH1; irrPg = irrP1
    sym_on = .true.

  end subroutine xc_set_symmetry

!######################################################################
! find_parts: the irrep parts of nvec vectors from the largest elements
! zmax(irrep, vector): vector pv and irrep pg of every part
!######################################################################
  subroutine find_parts(nvec, zmax, npart, pv, pg)

    integer(is), intent(in)               :: nvec
    real(dp), intent(in)                  :: zmax(0:7,nvec)
    integer(is), intent(out)              :: npart
    integer(is), allocatable, intent(out) :: pv(:), pg(:)

    integer(is) :: v, g

    allocate(pv(8*nvec), pg(8*nvec))
    npart = 0
    do v = 1, nvec
       do g = 0, 7
          if (zmax(g,v) > part_tol*maxval(zmax(:,v))) then
             npart = npart + 1
             pv(npart) = v; pg(npart) = g
          endif
       enddo
    enddo

  end subroutine find_parts

!######################################################################
! xc_set_ref_kernel: potentials and weighted kernel of the reference
! (spin-resolved, PySCF layout vxc(g,x,s), fxc(g,y,t,x,s))
!######################################################################
  subroutine xc_set_ref_kernel(ngrid1, nv1, vxc1, fxc1)

    integer(is), intent(in) :: ngrid1, nv1
    real(dp), intent(in)    :: vxc1(ngrid1,nv1,2), fxc1(ngrid1,nv1,2,nv1,2)

    integer(is) :: g, s, x, t, y

    if (.not. xc_ready) call mrsf_error('xc_set_ref_kernel: grid not initialised')
    if (ngrid1 /= ngrid .or. nv1 /= ndc) call mrsf_error('xc_set_ref_kernel: dimension mismatch')
    if (allocated(vxc)) deallocate(vxc)
    if (allocated(fxcw)) deallocate(fxcw)
    allocate(vxc(ngrid,ndc,2)); vxc = vxc1
    allocate(fxcw(ndc,2,ndc,2,ngrid))
    !$omp parallel do private(s,x,t,y)
    do g = 1, ngrid
       do s = 1, 2
          do x = 1, ndc
             do t = 1, 2
                do y = 1, ndc
                   fxcw(y,t,x,s,g) = wgt(g)*fxc1(g,y,t,x,s)
                enddo
             enddo
          enddo
       enddo
    enddo
    !$omp end parallel do
    ref_ready = .true.

  end subroutine xc_set_ref_kernel

!######################################################################
! xc_add_block: cache the AO values of block ib, ao(nb, nao, ncomp), and
! the hole MOs on its points
!######################################################################
  subroutine xc_add_block(ib, ao)

    integer(is), intent(in) :: ib
    real(dp), intent(in)    :: ao(*)

    integer(is) :: nb

    if (.not. ao_cached) return
    if (ib < 1 .or. ib > nblocks) call mrsf_error('xc_add_block: block index out of range')
    nb = gend(ib) - gbeg(ib) + 1
    call add_block(nb, ao, aoc(aoff(ib)+1), psiH(poff(ib)+1))

  end subroutine xc_add_block

  subroutine add_block(nb, ao, aob, psib)

    integer(is), intent(in) :: nb
    real(dp), intent(in)    :: ao(nb,nao_g,ncomp)
    real(dp), intent(out)   :: aob(nb,nao_g,ncomp), psib(nb,nocca,ncomp)

    integer(is) :: c, mu

    !$omp parallel do private(mu)
    do c = 1, ncomp
       do mu = 1, nao_g
          aob(:,mu,c) = ao(:,mu,c)
       enddo
    enddo
    !$omp end parallel do
    do c = 1, ncomp
       call dgemm('N','N', nb, nocca, nao_g, 1.0_dp, ao(1,1,c), nb, CHg, nao_g, 0.0_dp, psib(1,1,c), nb)
    enddo

  end subroutine add_block

!######################################################################
! xc_free / xc_cleanup
!######################################################################
  subroutine xc_free()

    call xc_cleanup()
    if (allocated(gbeg)) deallocate(gbeg, gend, aoff, poff)
    if (allocated(wgt)) deallocate(wgt)
    if (allocated(fxcw)) deallocate(fxcw)
    if (allocated(vxc)) deallocate(vxc)
    if (allocated(aoc)) deallocate(aoc)
    if (allocated(psiH)) deallocate(psiH)
    if (allocated(CHg)) deallocate(CHg, CPg)
    if (allocated(irrHg)) deallocate(irrHg, irrPg)
    sym_on = .false.
    xc_ready = .false.; ao_cached = .false.; ref_ready = .false.

  end subroutine xc_free

  subroutine xc_cleanup()

    if (allocated(Lcur)) deallocate(Lcur, Rcur, rch)
    if (allocated(Macc)) deallocate(Macc)
    if (allocated(tacc)) deallocate(tacc)
    if (allocated(Bexp_q)) deallocate(Bexp_q, nbq, idxq, Sq, Bq, Wq)
    kcur = 0; nvcur = 0; probe_q = .false.

  end subroutine xc_cleanup

!######################################################################
! set_factors: store the factor pairs of an evaluation, Lfac/Rfac(nao,
! k, 2, nvec); the R factors flagged by rch1(s,v) = 1 are replaced by C_H
!######################################################################
  subroutine set_factors(nvec, k, Lfac, Rfac, rch1)

    integer(is), intent(in) :: nvec, k, rch1(2,nvec)
    real(dp), intent(in)    :: Lfac(nao_g,k,2,nvec), Rfac(nao_g,k,2,nvec)

    integer(is) :: v, s

    if (.not. xc_ready) call mrsf_error('set_factors: grid not initialised')
    if (.not. ref_ready) call mrsf_error('set_factors: reference kernel not installed')
    if (any(rch1 == 1) .and. k /= nocca) call mrsf_error('set_factors: R = C_H requires k = nocca')
    call xc_cleanup()
    tstart = wall_time()
    kcur = k; nvcur = nvec
    allocate(Lcur(nao_g,k,2,nvec), Rcur(nao_g,k,2,nvec), rch(2,nvec))
    Lcur = Lfac; Rcur = Rfac; rch = rch1
    do v = 1, nvec
       do s = 1, 2
          if (rch(s,v) == 1) Rcur(:,:,s,v) = CHg
       enddo
    enddo

  end subroutine set_factors

!######################################################################
! xc_begin: start a kernel evaluation for nvec factor-pair densities
!######################################################################
  subroutine xc_begin(nvec, k, Lfac, Rfac, rch1)

    integer(is), intent(in) :: nvec, k, rch1(2,nvec)
    real(dp), intent(in)    :: Lfac(nao_g,k,2,nvec), Rfac(nao_g,k,2,nvec)

    call set_factors(nvec, k, Lfac, Rfac, rch1)
    allocate(Macc(nocca,nao_g,2,nvec))
    Macc = 0.0_dp

  end subroutine xc_begin

!######################################################################
! xc_cached: all blocks from the cache
!######################################################################
  subroutine xc_cached()

    integer(is) :: ib, nb

    if (.not. ao_cached) call mrsf_error('xc_cached: AO values are not cached')
    if (.not. allocated(Macc)) call mrsf_error('xc_cached: no kernel evaluation in progress')
    call cached_parallel()

  end subroutine xc_cached

!######################################################################
! cached_parallel: all cached blocks, OpenMP over blocks with sequential
! MKL inside; per-thread flat work buffers (mapped onto explicit-shape
! dummies of kernel_block_thread with the block's own nb) and per-thread
! accumulators reduced into Macc once at the end
!######################################################################
  subroutine cached_parallel()

    integer(is)           :: ib, nb, nbmax, nk, nthr
    integer(c_int)        :: prev
    logical               :: par
    real(dp)              :: tl(5)
    real(dp), allocatable :: psiL(:), psiR(:), rho1(:), wv(:), Bst(:), Ast(:), Mth(:,:,:,:)

    nk = kcur*2*nvcur
    nbmax = 0
    do ib = 1, nblocks
       nbmax = max(nbmax, gend(ib) - gbeg(ib) + 1)
    enddo
    nthr = 1
    !$ nthr = omp_get_max_threads()
    par = (nthr > 1) .and. (nblocks >= nthr)
    tl  = 0.0_dp

    !$omp parallel if(par) default(shared) private(ib, nb, prev, psiL, psiR, rho1, wv, Bst, Ast, Mth) &
    !$omp reduction(+:tl)
#ifdef USE_MKL
    if (par) prev = mkl_threads_local(1_c_int)
#endif
    allocate(psiL(nbmax*nk*ncomp), psiR(max(nbmax*kcur*ncomp,1_is)), rho1(nbmax*ndc*2), &
         wv(nbmax*ndc*2), Bst(2*nbmax*nao_g*2), Ast(nocca*2*nbmax*2), Mth(nocca,nao_g,2,nvcur))
    Mth = 0.0_dp
    !$omp do schedule(dynamic)
    do ib = 1, nblocks
       nb = gend(ib) - gbeg(ib) + 1
       call kernel_block_thread(nb, gbeg(ib), aoc(aoff(ib)+1), psiH(poff(ib)+1), psiL, psiR, &
            rho1, wv, Bst, Ast, Mth, tl)
    enddo
    !$omp end do
    !$omp critical
    Macc = Macc + Mth
    !$omp end critical
    deallocate(psiL, psiR, rho1, wv, Bst, Ast, Mth)
#ifdef USE_MKL
    if (par) prev = mkl_threads_local(0_c_int)
#endif
    !$omp end parallel
    tpart(1:5) = tpart(1:5) + tl(1:5)

  end subroutine cached_parallel

!######################################################################
! xc_zvec: XC kernel part of the Z-vector operator (cached AO values),
! VHP(nocca, nvirb, 2, nvec) = HP blocks of the kernel potentials of the
! trial densities of the weighted rotation matrices Zab(nvirb, nocca, 2,
! nvec) (= w^s z on the particle x hole blocks). Spin-shared factor
! columns: Z^a has no C->O block and Z^b no O->V block, so with
! L^a = C_P Z^a (all nocca columns) the beta factor is
!   L^b(:, C) = L^a(:, C) + C_O Z^b(O, C),  L^b(:, O) = 0,
! and on a grid block psi_{L^b} = psi_{L^a}(C columns) + psi_O Z^b(O, C)
! with the cached SOMO values: one AO dgemm with nocca*nvec columns
! instead of 2*nocca*nvec; the beta density and projection run over the
! nC core rows only (the beta rows of the open shells are not used by
! the operator and are returned as zero).
! On the symmetry-unique points the irrep parts of the vectors are the
! vectors of the pass (zvec_pass).
!######################################################################
  subroutine xc_zvec(nvec, Zab, VHP)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: Zab(nvirb,nocca,2,nvec)
    real(dp), intent(out)   :: VHP(nocca,nvirb,2,nvec)

    integer(is)              :: v, s, i, a, g, p, npart
    integer(is), allocatable :: pv(:), pg(:)
    real(dp)                 :: zmax(0:7,nvec)
    real(dp), allocatable    :: Zp(:,:,:,:), Vp(:,:,:,:)

    if (.not. sym_on) then
       call zvec_pass(nvec, Zab, VHP)
       return
    endif
    zmax = 0.0_dp
    do v = 1, nvec
       do s = 1, 2
          do i = 1, nocca
             do a = 1, nvirb
                g = ieor(irrPg(a), irrHg(i))
                zmax(g,v) = max(zmax(g,v), abs(Zab(a,i,s,v)))
             enddo
          enddo
       enddo
    enddo
    call find_parts(nvec, zmax, npart, pv, pg)
    VHP = 0.0_dp
    if (npart == 0) return
    allocate(Zp(nvirb,nocca,2,npart), Vp(nocca,nvirb,2,npart))
    do p = 1, npart
       do s = 1, 2
          do i = 1, nocca
             do a = 1, nvirb
                Zp(a,i,s,p) = merge(Zab(a,i,s,pv(p)), 0.0_dp, ieor(irrPg(a), irrHg(i)) == pg(p))
             enddo
          enddo
       enddo
    enddo
    call zvec_pass(npart, Zp, Vp)
    do p = 1, npart
       do s = 1, 2
          do a = 1, nvirb
             do i = 1, nocca
                if (ieor(irrPg(a), irrHg(i)) == pg(p)) VHP(i,a,s,pv(p)) = Vp(i,a,s,p)
             enddo
          enddo
       enddo
    enddo
    deallocate(Zp, Vp)

  end subroutine xc_zvec

!######################################################################
! zvec_pass: xc_zvec for vectors that need no splitting
!######################################################################
  subroutine zvec_pass(nvec, Zab, VHP)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: Zab(nvirb,nocca,2,nvec)
    real(dp), intent(out)   :: VHP(nocca,nvirb,2,nvec)

    integer(is)           :: ib, nb, nbmax, nthr, v
    integer(c_int)        :: prev
    logical               :: par
    real(dp)              :: tl(5), t0
    real(dp), allocatable :: La(:,:,:), Zo(:,:,:), Mz(:,:,:,:)
    real(dp), allocatable :: psiLa(:), psiLb(:), rho1(:), wv(:), Bst(:), Ast(:), Mth(:,:,:,:)

    if (.not. xc_ready) call mrsf_error('xc_zvec: grid not initialised')
    if (.not. ref_ready) call mrsf_error('xc_zvec: reference kernel not installed')
    if (.not. ao_cached) call mrsf_error('xc_zvec: AO values are not cached')
    t0 = wall_time()
    allocate(La(nao_g,nocca,nvec), Zo(2,nC,nvec), Mz(nocca,nao_g,2,nvec))
    do v = 1, nvec
       call dgemm('N','N', nao_g, nocca, nvirb, 1.0_dp, CPg, nao_g, Zab(1,1,1,v), nvirb, 0.0_dp, &
            La(1,1,v), nao_g)
       Zo(1:2,1:nC,v) = Zab(1:2,1:nC,2,v)
    enddo
    Mz = 0.0_dp
    nbmax = 0
    do ib = 1, nblocks
       nbmax = max(nbmax, gend(ib) - gbeg(ib) + 1)
    enddo
    nthr = 1
    !$ nthr = omp_get_max_threads()
    par = (nthr > 1) .and. (nblocks >= nthr)
    tl  = 0.0_dp

    !$omp parallel if(par) default(shared) private(ib, nb, prev, psiLa, psiLb, rho1, wv, Bst, Ast, Mth) &
    !$omp reduction(+:tl)
#ifdef USE_MKL
    if (par) prev = mkl_threads_local(1_c_int)
#endif
    allocate(psiLa(nbmax*nocca*nvec*ncomp), psiLb(nbmax*nC*ncomp), rho1(nbmax*ndc*2), &
         wv(nbmax*ndc*2), Bst(2*nbmax*nao_g*2), Ast(nocca*2*nbmax*2), Mth(nocca,nao_g,2,nvec))
    Mth = 0.0_dp
    !$omp do schedule(dynamic)
    do ib = 1, nblocks
       nb = gend(ib) - gbeg(ib) + 1
       call zvec_block_thread(nb, gbeg(ib), nvec, aoc(aoff(ib)+1), psiH(poff(ib)+1), La, Zo, &
            psiLa, psiLb, rho1, wv, Bst, Ast, Mth, tl)
    enddo
    !$omp end do
    !$omp critical
    Mz = Mz + Mth
    !$omp end critical
    deallocate(psiLa, psiLb, rho1, wv, Bst, Ast, Mth)
#ifdef USE_MKL
    if (par) prev = mkl_threads_local(0_c_int)
#endif
    !$omp end parallel
    tzv(1:5) = tzv(1:5) + tl(1:5)

    ! projections onto the particle MOs
    VHP = 0.0_dp
    do v = 1, nvec
       call dgemm('N','N', nocca, nvirb, nao_g, 1.0_dp, Mz(1,1,1,v), nocca, CPg, nao_g, 0.0_dp, &
            VHP(1,1,1,v), nocca)
       call dgemm('N','N', nC, nvirb, nao_g, 1.0_dp, Mz(1,1,2,v), nocca, CPg, nao_g, 0.0_dp, &
            VHP(1,1,2,v), nocca)
    enddo
    deallocate(La, Zo, Mz)
    time_xc = time_xc + wall_time() - t0
    nxc_calls = nxc_calls + 1
    nxc_vecs = nxc_vecs + nvec

  end subroutine zvec_pass

!######################################################################
! zvec_block_thread: one cached grid block of xc_zvec for all vectors,
! run by one thread with sequential BLAS (see kernel_block_thread for the
! stacked projection operands). tl: factor values, densities,
! potentials, weighted products, projections (thread seconds)
!######################################################################
  subroutine zvec_block_thread(nb, g0, nvec, ao, psiHb, La, Zo, psiLa, psiLb, rho1, wv, Bst, Ast, Mth, tl)

    integer(is), intent(in) :: nb, g0, nvec
    real(dp), intent(in)    :: ao(nb,nao_g,ncomp), psiHb(nb,nocca,ncomp)
    real(dp), intent(in)    :: La(nao_g,nocca*nvec), Zo(2,nC,nvec)
    real(dp), intent(inout) :: psiLa(nb,nocca*nvec,ncomp), psiLb(nb,nC,ncomp)
    real(dp), intent(inout) :: rho1(nb,ndc,2), wv(nb,ndc,2)
    real(dp), intent(inout) :: Bst(2*nb,nao_g,2), Ast(nocca,2*nb,2)
    real(dp), intent(inout) :: Mth(nocca,nao_g,2,nvec), tl(5)

    integer(is) :: v, s, t, c, g, gg, x, y, mu, i, j0, k
    real(dp)    :: acc, t1

    ! block-constant halves of the stacked operands
    do t = 1, 2
       do g = 1, nb
          Ast(1:nocca,g,t) = psiHb(g,1:nocca,1)
       enddo
       do mu = 1, nao_g
          Bst(nb+1:2*nb,mu,t) = ao(1:nb,mu,1)
       enddo
    enddo

    ! alpha factor values for all vectors
    t1 = wall_time()
    do c = 1, ncomp
       call dgemm('N','N', nb, nocca*nvec, nao_g, 1.0_dp, ao(1,1,c), nb, La, nao_g, 0.0_dp, &
            psiLa(1,1,c), nb)
    enddo
    tl(1) = tl(1) + wall_time() - t1

    do v = 1, nvec
       j0 = nocca*(v-1)
       ! beta factor values: alpha core columns + SOMO values x Z^b(O, C)
       t1 = wall_time()
       do c = 1, ncomp
          do k = 1, nC
             psiLb(1:nb,k,c) = psiLa(1:nb,j0+k,c)
          enddo
          call dgemm('N','N', nb, nC, 2, 1.0_dp, psiHb(1,nC+1,c), nb, Zo(1,1,v), 2, 1.0_dp, &
               psiLb(1,1,c), nb)
       enddo
       tl(1) = tl(1) + wall_time() - t1
       ! trial densities
       t1 = wall_time()
       call block_rho(nb, nocca, psiLa(1,j0+1,1), nb*nocca*nvec, psiHb, nb*nocca, rho1(1,1,1))
       call block_rho(nb, nC, psiLb, nb*nC, psiHb, nb*nocca, rho1(1,1,2))
       tl(2) = tl(2) + wall_time() - t1
       ! weighted kernel potentials wv(g,y,t) = w sum_{s,x} rho1(g,x,s) fxc(g,y,t,x,s)
       t1 = wall_time()
       do g = 1, nb
          gg = g0 + g - 1
          do t = 1, 2
             do y = 1, ndc
                acc = 0.0_dp
                do s = 1, 2
                   do x = 1, ndc
                      acc = acc + rho1(g,x,s)*fxcw(y,t,x,s,gg)
                   enddo
                enddo
                wv(g,y,t) = acc
             enddo
          enddo
       enddo
       tl(3) = tl(3) + wall_time() - t1
       ! aow_t (first half of Bst) and the weighted hole-MO products aowH_t
       t1 = wall_time()
       do t = 1, 2
          do mu = 1, nao_g
             Bst(1:nb,mu,t) = 0.5_dp*wv(1:nb,1,t)*ao(1:nb,mu,1)
             do c = 2, ncomp
                Bst(1:nb,mu,t) = Bst(1:nb,mu,t) + wv(1:nb,c,t)*ao(1:nb,mu,c)
             enddo
          enddo
          do g = 1, nb
             do i = 1, nocca
                acc = 0.5_dp*wv(g,1,t)*psiHb(g,i,1)
                do c = 2, ncomp
                   acc = acc + wv(g,c,t)*psiHb(g,i,c)
                enddo
                Ast(i,nb+g,t) = acc
             enddo
          enddo
       enddo
       tl(4) = tl(4) + wall_time() - t1
       ! projections: alpha over all hole rows, beta over the core rows
       t1 = wall_time()
       call dgemm('N','N', nocca, nao_g, 2*nb, 1.0_dp, Ast(1,1,1), nocca, Bst(1,1,1), 2*nb, &
            1.0_dp, Mth(1,1,1,v), nocca)
       call dgemm('N','N', nC, nao_g, 2*nb, 1.0_dp, Ast(1,1,2), nocca, Bst(1,1,2), 2*nb, &
            1.0_dp, Mth(1,1,2,v), nocca)
       tl(5) = tl(5) + wall_time() - t1
    enddo

  end subroutine zvec_block_thread

!######################################################################
! xc_block: one streamed block, ao(nb, nao, ncomp)
!######################################################################
  subroutine xc_block(ib, ao)

    integer(is), intent(in) :: ib
    real(dp), intent(in)    :: ao(*)

    integer(is) :: nb, c
    real(dp), allocatable :: psiHw(:,:,:)

    if (ib < 1 .or. ib > nblocks) call mrsf_error('xc_block: block index out of range')
    if (.not. allocated(Macc)) call mrsf_error('xc_block: no kernel evaluation in progress')
    nb = gend(ib) - gbeg(ib) + 1
    allocate(psiHw(nb,nocca,ncomp))
    do c = 1, ncomp
       call dgemm('N','N', nb, nocca, nao_g, 1.0_dp, ao(1+nb*nao_g*(c-1)), nb, CHg, nao_g, &
            0.0_dp, psiHw(1,1,c), nb)
    enddo
    call kernel_block(ib, nb, ao, psiHw)
    deallocate(psiHw)

  end subroutine xc_block

!######################################################################
! xc_end: project the accumulated matrices onto the HP / HH blocks
!######################################################################
  subroutine xc_end(want_hp, want_hh, VHP, VHH)

    logical, intent(in)   :: want_hp, want_hh
    real(dp), intent(out) :: VHP(nocca,nvirb,2,nvcur), VHH(nocca,nocca,2,nvcur)

    integer(is) :: v, t

    if (.not. allocated(Macc)) call mrsf_error('xc_end: no kernel evaluation in progress')
    do v = 1, nvcur
       do t = 1, 2
          if (want_hp) call dgemm('N','N', nocca, nvirb, nao_g, 1.0_dp, Macc(1,1,t,v), nocca, &
               CPg, nao_g, 0.0_dp, VHP(1,1,t,v), nocca)
          if (want_hh) call dgemm('N','N', nocca, nocca, nao_g, 1.0_dp, Macc(1,1,t,v), nocca, &
               CHg, nao_g, 0.0_dp, VHH(1,1,t,v), nocca)
       enddo
    enddo
    time_xc = time_xc + wall_time() - tstart
    nxc_calls = nxc_calls + 1
    nxc_vecs = nxc_vecs + nvcur
    call xc_cleanup()

  end subroutine xc_end

!######################################################################
! kernel_block: densities, kernel potentials and projections of one
! grid block, ao(nb, nao, ncomp), psiHb(nb, nocca, ncomp)
!######################################################################
  subroutine kernel_block(ib, nb, ao, psiHb)

    integer(is), intent(in) :: ib, nb
    real(dp), intent(in)    :: ao(nb,nao_g,ncomp), psiHb(nb,nocca,ncomp)

    integer(is) :: g0, nk, v, s, t, c, g, gg, x, y, mu, jc
    real(dp), allocatable :: psiL(:,:,:), psiR(:,:,:), rho1(:,:,:), wv(:,:,:), aow(:,:,:), aowCH(:,:)
    real(dp) :: acc, t0, t1

    g0 = gbeg(ib)
    nk = kcur*2*nvcur
    t0 = wall_time()

    ! MO-factor values on the block for all densities at once
    allocate(psiL(nb,nk,ncomp))
    do c = 1, ncomp
       call dgemm('N','N', nb, nk, nao_g, 1.0_dp, ao(1,1,c), nb, Lcur, nao_g, 0.0_dp, psiL(1,1,c), nb)
    enddo
    if (any(rch == 0)) allocate(psiR(nb,kcur,ncomp))
    allocate(rho1(nb,ndc,2), wv(nb,ndc,2), aow(nb,nao_g,2), aowCH(nocca,nb))
    t1 = wall_time(); tpart(1) = tpart(1) + t1 - t0; t0 = t1

    do v = 1, nvcur
       ! trial densities of both spins
       do s = 1, 2
          jc = kcur*(s-1) + 2*kcur*(v-1) + 1
          if (rch(s,v) == 1) then
             call block_rho(nb, kcur, psiL(1,jc,1), nb*nk, psiHb, nb*nocca, rho1(1,1,s))
          else
             do c = 1, ncomp
                call dgemm('N','N', nb, kcur, nao_g, 1.0_dp, ao(1,1,c), nb, Rcur(1,1,s,v), nao_g, &
                     0.0_dp, psiR(1,1,c), nb)
             enddo
             call block_rho(nb, kcur, psiL(1,jc,1), nb*nk, psiR, nb*kcur, rho1(1,1,s))
          endif
       enddo
       t1 = wall_time(); tpart(2) = tpart(2) + t1 - t0; t0 = t1
       ! weighted kernel potentials wv(g,y,t) = w sum_{s,x} rho1(g,x,s) fxc(g,y,t,x,s)
       !$omp parallel do private(gg,t,y,s,x,acc)
       do g = 1, nb
          gg = g0 + g - 1
          do t = 1, 2
             do y = 1, ndc
                acc = 0.0_dp
                do s = 1, 2
                   do x = 1, ndc
                      acc = acc + rho1(g,x,s)*fxcw(y,t,x,s,gg)
                   enddo
                enddo
                wv(g,y,t) = acc
             enddo
          enddo
       enddo
       !$omp end parallel do
       t1 = wall_time(); tpart(3) = tpart(3) + t1 - t0; t0 = t1
       ! aow(:,mu,t) = wv0/2 phi + sum_c wv_c d_c phi
       !$omp parallel do private(t,c)
       do mu = 1, nao_g
          do t = 1, 2
             aow(:,mu,t) = 0.5_dp*wv(:,1,t)*ao(:,mu,1)
             do c = 2, ncomp
                aow(:,mu,t) = aow(:,mu,t) + wv(:,c,t)*ao(:,mu,c)
             enddo
          enddo
       enddo
       !$omp end parallel do
       t1 = wall_time(); tpart(4) = tpart(4) + t1 - t0; t0 = t1
       ! M += psiH^T aow + (C_H^T aow^T) phi
       do t = 1, 2
          call dgemm('T','N', nocca, nao_g, nb, 1.0_dp, psiHb, nb, aow(1,1,t), nb, &
               1.0_dp, Macc(1,1,t,v), nocca)
          call dgemm('T','T', nocca, nb, nao_g, 1.0_dp, CHg, nao_g, aow(1,1,t), nb, &
               0.0_dp, aowCH, nocca)
          call dgemm('N','N', nocca, nao_g, nb, 1.0_dp, aowCH, nocca, ao(1,1,1), nb, &
               1.0_dp, Macc(1,1,t,v), nocca)
       enddo
       t1 = wall_time(); tpart(5) = tpart(5) + t1 - t0; t0 = t1
    enddo

    deallocate(psiL, rho1, wv, aow, aowCH)
    if (allocated(psiR)) deallocate(psiR)
    tpart(6) = tpart(6) + wall_time() - t0

  end subroutine kernel_block

!######################################################################
! kernel_block_thread: one grid block for all nvcur densities, run by
! one thread with sequential BLAS: psiL = ao L for all densities (one
! dgemm per component), then per vector and spin the trial density, the
! kernel potential, aow (first half of Bst) and the weighted hole-MO
! products aowH from the cached psiH (second half of Ast), and ONE
! projection dgemm per spin, M(i,nu,t) += [psi_H^T | aowH_t] [aow_t ; phi].
! tl(1:5): factor values, densities, potentials, weighted products,
! projections (thread seconds)
!######################################################################
  subroutine kernel_block_thread(nb, g0, ao, psiHb, psiL, psiR, rho1, wv, Bst, Ast, Mth, tl)

    integer(is), intent(in) :: nb, g0
    real(dp), intent(in)    :: ao(nb,nao_g,ncomp), psiHb(nb,nocca,ncomp)
    real(dp), intent(inout) :: psiL(nb,kcur*2*nvcur,ncomp), psiR(nb,kcur,ncomp)
    real(dp), intent(inout) :: rho1(nb,ndc,2), wv(nb,ndc,2)
    real(dp), intent(inout) :: Bst(2*nb,nao_g,2), Ast(nocca,2*nb,2)
    real(dp), intent(inout) :: Mth(nocca,nao_g,2,nvcur), tl(5)

    integer(is) :: nk, v, s, t, c, g, gg, x, y, mu, jc, i
    real(dp)    :: acc, t1

    nk = kcur*2*nvcur

    ! block-constant halves of the stacked operands
    do t = 1, 2
       do g = 1, nb
          Ast(1:nocca,g,t) = psiHb(g,1:nocca,1)
       enddo
       do mu = 1, nao_g
          Bst(nb+1:2*nb,mu,t) = ao(1:nb,mu,1)
       enddo
    enddo

    ! MO-factor values on the block for all densities at once
    t1 = wall_time()
    do c = 1, ncomp
       call dgemm('N','N', nb, nk, nao_g, 1.0_dp, ao(1,1,c), nb, Lcur, nao_g, 0.0_dp, psiL(1,1,c), nb)
    enddo
    tl(1) = tl(1) + wall_time() - t1

    do v = 1, nvcur
       ! trial densities of both spins
       t1 = wall_time()
       do s = 1, 2
          jc = kcur*(s-1) + 2*kcur*(v-1) + 1
          if (rch(s,v) == 1) then
             call block_rho(nb, kcur, psiL(1,jc,1), nb*nk, psiHb, nb*nocca, rho1(1,1,s))
          else
             do c = 1, ncomp
                call dgemm('N','N', nb, kcur, nao_g, 1.0_dp, ao(1,1,c), nb, Rcur(1,1,s,v), nao_g, &
                     0.0_dp, psiR(1,1,c), nb)
             enddo
             call block_rho(nb, kcur, psiL(1,jc,1), nb*nk, psiR, nb*kcur, rho1(1,1,s))
          endif
       enddo
       tl(2) = tl(2) + wall_time() - t1
       ! weighted kernel potentials wv(g,y,t) = w sum_{s,x} rho1(g,x,s) fxc(g,y,t,x,s)
       t1 = wall_time()
       do g = 1, nb
          gg = g0 + g - 1
          do t = 1, 2
             do y = 1, ndc
                acc = 0.0_dp
                do s = 1, 2
                   do x = 1, ndc
                      acc = acc + rho1(g,x,s)*fxcw(y,t,x,s,gg)
                   enddo
                enddo
                wv(g,y,t) = acc
             enddo
          enddo
       enddo
       tl(3) = tl(3) + wall_time() - t1
       ! aow_t (first half of Bst) and the weighted hole-MO products aowH_t
       ! (second half of Ast) from the cached psiH components
       t1 = wall_time()
       do t = 1, 2
          do mu = 1, nao_g
             Bst(1:nb,mu,t) = 0.5_dp*wv(1:nb,1,t)*ao(1:nb,mu,1)
             do c = 2, ncomp
                Bst(1:nb,mu,t) = Bst(1:nb,mu,t) + wv(1:nb,c,t)*ao(1:nb,mu,c)
             enddo
          enddo
          do g = 1, nb
             do i = 1, nocca
                acc = 0.5_dp*wv(g,1,t)*psiHb(g,i,1)
                do c = 2, ncomp
                   acc = acc + wv(g,c,t)*psiHb(g,i,c)
                enddo
                Ast(i,nb+g,t) = acc
             enddo
          enddo
       enddo
       tl(4) = tl(4) + wall_time() - t1
       ! projections, one dgemm per spin with K = 2 nb
       t1 = wall_time()
       do t = 1, 2
          call dgemm('N','N', nocca, nao_g, 2*nb, 1.0_dp, Ast(1,1,t), nocca, Bst(1,1,t), 2*nb, &
               1.0_dp, Mth(1,1,t,v), nocca)
       enddo
       tl(5) = tl(5) + wall_time() - t1
    enddo

  end subroutine kernel_block_thread

!######################################################################
! block_rho: rho(g, x) of the density L R^T + R L^T from the factor
! values psiL(g, kk, c), psiR(g, kk, c) on the block (grid point fastest,
! component stride csL / csR)
!######################################################################
  subroutine block_rho(nb, k, psiL, csL, psiR, csR, rho)

    integer(is), intent(in) :: nb, k, csL, csR
    real(dp), intent(in)    :: psiL(*), psiR(*)
    real(dp), intent(out)   :: rho(nb,ndc)

    integer(is) :: kk, c, oL, oR, oLc, oRc

    rho = 0.0_dp
    do kk = 1, k
       oL = nb*(kk-1); oR = nb*(kk-1)
       rho(:,1) = rho(:,1) + 2.0_dp*psiL(oL+1:oL+nb)*psiR(oR+1:oR+nb)
       do c = 2, ndc
          oLc = oL + csL*(c-1); oRc = oR + csR*(c-1)
          rho(:,c) = rho(:,c) + 2.0_dp*(psiL(oLc+1:oLc+nb)*psiR(oR+1:oR+nb) &
               + psiL(oL+1:oL+nb)*psiR(oRc+1:oRc+nb))
       enddo
    enddo

  end subroutine block_rho

!######################################################################
! XC probe term of the gradient and the reference XC gradient on the
! fixed grid. For a weighted potential wv(g, 0:3) and a symmetric AO
! density X, PySCF's AO-derivative matrices (rks_grad._gga_grad_sum_)
! contracted with X give the per-AO vectors
!   t_x(mu) = sum_g [ d_x phi_mu A_mu + aow2_x,mu Phi_mu ],
!   Phi_mu = sum_nu X_mu,nu phi_nu,  A_mu = sum_nu X_mu,nu aow_nu,
!   aow = wv0/2 phi + sum_c wv_c d_c phi,  aow2_x = wv0/2 d_x phi + sum_c wv_c d_x d_c phi,
! and dE/dR_{A,x} = -2 sum_{mu in A} t_x(mu). Output entry 1: the
! reference term (vxc, D^s); entry v+1: the state term (vxc, P^s_v) +
! (f_xc[P_v], D^s); both summed over the spins s. The state densities
! are quadratic forms (xc_probe_begin_q); the AO values with second
! derivatives (GGA, 10 components) or first derivatives (LDA, 4) are
! streamed in superblocks (xc_probe_super).
!######################################################################
  subroutine copy_block(n, src, dst)
    integer(is), intent(in) :: n
    real(dp), intent(in)    :: src(n)
    real(dp), intent(out)   :: dst(n)
    dst = src
  end subroutine copy_block

!######################################################################
! xc_probe_end: return the accumulated per-AO vectors
!######################################################################
  subroutine xc_probe_end(t)

    real(dp), intent(out) :: t(nao_g,3,nvcur+1)

    if (.not. allocated(tacc)) call mrsf_error('xc_probe_end: no probe evaluation in progress')
    t = tacc
    time_probe = time_probe + wall_time() - tstart
    nprobe_calls = nprobe_calls + 1
    call xc_cleanup()

  end subroutine xc_probe_end

!######################################################################
! xc_timings: print the kernel sub-step timers (diagnostics)
!######################################################################
  subroutine xc_timings()

    write(6,'(/,2x,a)') 'XC grid kernel timings (s)'
    write(6,'(2x,a,f10.3)') 'factor values (dgemm)  : ', tpart(1)
    write(6,'(2x,a,f10.3)') 'densities              : ', tpart(2)
    write(6,'(2x,a,f10.3)') 'kernel potentials      : ', tpart(3)
    write(6,'(2x,a,f10.3)') 'weighted AO products   : ', tpart(4)
    write(6,'(2x,a,f10.3)') 'projections (dgemm)    : ', tpart(5)
    write(6,'(2x,a,f10.3)') 'other                  : ', tpart(6)
    write(6,'(2x,a,f10.3,a,i0,a)') 'kernel total           : ', time_xc, ' (', nxc_calls, ' calls)'
    write(6,'(2x,a,f10.3,a,i0,a)') 'probe total            : ', time_probe, ' (', nprobe_calls, ' calls)'
    flush(6)

  end subroutine xc_timings


!######################################################################
! xc_probe_begin_q: every probe density is P = B S B^T in the basis
! B = [C_H (hole MOs, cached on the grid) | Bexp (explicit AO columns)]:
! per state the alpha and beta relaxed densities (kinds 1, 2), with
! nb(kind,state) columns of B, idx their numbers and S the coefficients.
! Per term: rho = sum_ab psi_a S_ab psi_b, Phi = psi_B W^T, A = (aow B) W^T,
! W = B S; the kernel terms (f[P], D) use the reference densities.
!######################################################################
  subroutine xc_probe_begin_q(nst, nexp, Bexp, maxnb, nb, idx, S)

    integer(is), intent(in) :: nst, nexp, maxnb
    real(dp), intent(in)    :: Bexp(nao_g,max(nexp,1))
    integer(is), intent(in) :: nb(2,nst), idx(maxnb,2,nst)
    real(dp), intent(in)    :: S(maxnb,maxnb,2,nst)

    integer(is) :: v, t, a, j, nbt

    if (.not. xc_ready) call mrsf_error('xc_probe_begin_q: grid not initialised')
    if (.not. ref_ready) call mrsf_error('xc_probe_begin_q: reference kernel not installed')
    if (.not. ao_cached) call mrsf_error('xc_probe_begin_q: the AO values must be cached (raise mem_budget)')
    call xc_cleanup()
    nst_q = nst; nexp_q = nexp; maxnb_q = maxnb
    nvcur = nst; kcur = 0
    allocate(Bexp_q(nao_g,max(nexp,1)), nbq(2,nst), idxq(maxnb,2,nst), Sq(maxnb,maxnb,2,nst))
    allocate(Bq(nao_g,maxnb,2,nst), Wq(nao_g,maxnb,2,nst))
    Bexp_q = Bexp; nbq = nb; idxq = idx; Sq = S
    Bq = 0.0_dp; Wq = 0.0_dp
    do v = 1, nst
       do t = 1, 2
          nbt = nb(t,v)
          if (nbt > maxnb) call mrsf_error('xc_probe_begin_q: term too long')
          do a = 1, nbt
             j = idx(a,t,v)
             if (j < 1 .or. j > nocca + nexp) call mrsf_error('xc_probe_begin_q: bad basis index')
             if (j <= nocca) then
                Bq(:,a,t,v) = CHg(:,j)
             else
                Bq(:,a,t,v) = Bexp(:,j-nocca)
             endif
          enddo
          if (nbt > 0) call dgemm('N','N', nao_g, nbt, nbt, 1.0_dp, Bq(1,1,t,v), nao_g, S(1,1,t,v), maxnb, &
               0.0_dp, Wq(1,1,t,v), nao_g)
       enddo
    enddo
    allocate(tacc(nao_g,3,nst+1)); tacc = 0.0_dp
    probe_q = .true.
    tstart = wall_time()

  end subroutine xc_probe_begin_q

!######################################################################
! xc_probe_super: the AO values (nc2 components) of the ng points of the
! cache blocks ib0 .. ib0+nsub-1, processed in parallel over the blocks
!######################################################################
  subroutine xc_probe_super(ib0, nsub, ng, nc2, ao)

    integer(is), intent(in) :: ib0, nsub, ng, nc2
    real(dp), intent(in)    :: ao(ng,nao_g,nc2)

    integer(is)           :: ib, nb, nbmax, nthr, off, nst
    integer(c_int)        :: prev
    logical               :: par
    real(dp), allocatable :: aob(:), psiHb(:), psiE(:), psiB(:), Tq(:), rho(:), wv(:), aowR(:), aow2R(:), &
                             aow1(:), aow21(:), PhiD(:), Phi(:), Amat(:), tmp(:), tth(:,:,:)

    if (.not. probe_q) call mrsf_error('xc_probe_super: no quadratic-form probe in progress')
    if (ib0 < 1 .or. ib0 + nsub - 1 > nblocks) call mrsf_error('xc_probe_super: block range out of range')
    if (gend(ib0+nsub-1) - gbeg(ib0) + 1 /= ng) call mrsf_error('xc_probe_super: point count mismatch')
    if ((ncomp == 1 .and. nc2 < 4) .or. (ncomp == 4 .and. nc2 < 10)) &
         call mrsf_error('xc_probe_super: AO derivative components missing')
    nst = nst_q
    nbmax = 0
    do ib = ib0, ib0+nsub-1
       nbmax = max(nbmax, gend(ib) - gbeg(ib) + 1)
    enddo
    nthr = 1
    !$ nthr = omp_get_max_threads()
    par = (nthr > 1) .and. (nsub > 1)

    !$omp parallel if(par) default(shared) private(ib, nb, off, prev, aob, psiHb, psiE, psiB, Tq, rho, wv, &
    !$omp aowR, aow2R, aow1, aow21, PhiD, Phi, Amat, tmp, tth)
#ifdef USE_MKL
    if (par) prev = mkl_threads_local(1_c_int)
#endif
    allocate(aob(nbmax*nao_g*nc2), psiHb(nbmax*nocca*ncomp), psiE(nbmax*max(nexp_q,1)*ncomp), &
         psiB(nbmax*maxnb_q*ncomp), Tq(nbmax*maxnb_q), rho(nbmax*ndc*2), wv(nbmax*ndc*2), &
         aowR(nbmax*nao_g*2), aow2R(nbmax*nao_g*3*2), aow1(nbmax*nao_g*2), aow21(nbmax*nao_g*3*2), &
         PhiD(nbmax*nao_g*2), Phi(nbmax*nao_g), Amat(nbmax*nao_g), tmp(nbmax*max(maxnb_q,nocca)), &
         tth(nao_g,3,nst+1))
    tth = 0.0_dp
    !$omp do schedule(dynamic)
    do ib = ib0, ib0+nsub-1
       nb  = gend(ib) - gbeg(ib) + 1
       off = gbeg(ib) - gbeg(ib0)
       call copy_sub(ng, nb, off, nao_g*nc2, ao, aob)
       call copy_block(nb*nocca*ncomp, psiH(poff(ib)+1), psiHb)
       call probe_q_block(nb, gbeg(ib), nc2, aob, psiHb, psiE, psiB, Tq, rho, wv, aowR, aow2R, aow1, aow21, &
            PhiD, Phi, Amat, tmp, tth)
    enddo
    !$omp end do
    !$omp critical
    tacc = tacc + tth
    !$omp end critical
    deallocate(aob, psiHb, psiE, psiB, Tq, rho, wv, aowR, aow2R, aow1, aow21, PhiD, Phi, Amat, tmp, tth)
#ifdef USE_MKL
    if (par) prev = mkl_threads_local(0_c_int)
#endif
    !$omp end parallel

  end subroutine xc_probe_super

  subroutine copy_sub(ng, nb, off, ncol, ao, aob)
    integer(is), intent(in) :: ng, nb, off, ncol
    real(dp), intent(in)    :: ao(ng,ncol)
    real(dp), intent(out)   :: aob(nb,ncol)
    integer(is) :: j
    do j = 1, ncol
       aob(:,j) = ao(off+1:off+nb,j)
    enddo
  end subroutine copy_sub

  subroutine probe_q_block(nb, g0, nc2, ao, psiHb, psiE, psiB, Tq, rho, wv, aowR, aow2R, aow1, aow21, &
       PhiD, Phi, Amat, tmp, tth)

    integer(is), intent(in) :: nb, g0, nc2
    real(dp), intent(in)    :: ao(nb,nao_g,nc2), psiHb(nb,nocca,ncomp)
    real(dp), intent(inout) :: psiE(nb,max(nexp_q,1),ncomp), psiB(nb,maxnb_q,ncomp), Tq(nb,maxnb_q)
    real(dp), intent(inout) :: rho(nb,ndc,2), wv(nb,ndc,2), aowR(nb,nao_g,2), aow2R(nb,nao_g,3,2)
    real(dp), intent(inout) :: aow1(nb,nao_g,2), aow21(nb,nao_g,3,2), PhiD(nb,nao_g,2), Phi(nb,nao_g)
    real(dp), intent(inout) :: Amat(nb,nao_g), tmp(nb,max(maxnb_q,nocca))
    real(dp), intent(inout) :: tth(nao_g,3,nst_q+1)

    integer(is) :: v, s, t, c, g, gg, x, y, nocc(2), nbt
    real(dp)    :: acc

    nocc(1) = nocca; nocc(2) = nocca - 2

    ! reference potentials, their AO products and the reference densities
    do s = 1, 2
       do c = 1, ndc
          wv(:,c,s) = wgt(g0:g0+nb-1)*vxc(g0:g0+nb-1,c,s)
       enddo
    enddo
    call make_aow_s(nb, nc2, ao, wv, aowR, aow2R)
    do s = 1, 2
       call dgemm('N','T', nb, nao_g, nocc(s), 1.0_dp, psiHb, nb, CHg, nao_g, 0.0_dp, PhiD(1,1,s), nb)
       call dgemm('N','N', nb, nocc(s), nao_g, 1.0_dp, aowR(1,1,s), nb, CHg, nao_g, 0.0_dp, tmp, nb)
       call dgemm('N','T', nb, nao_g, nocc(s), 1.0_dp, tmp, nb, CHg, nao_g, 0.0_dp, Amat, nb)
       call probe_reduce_s(nb, nc2, ao, Amat, aow2R(1,1,1,s), PhiD(1,1,s), tth(1,1,1))
    enddo
    if (nst_q == 0) return

    ! explicit basis columns on the block
    if (nexp_q > 0) then
       do c = 1, ncomp
          call dgemm('N','N', nb, nexp_q, nao_g, 1.0_dp, ao(1,1,c), nb, Bexp_q, nao_g, 0.0_dp, psiE(1,1,c), nb)
       enddo
    endif
    do v = 1, nst_q
       ! (vxc^s, P^s_v) and the densities of P^s_v
       do s = 1, 2
          nbt = nbq(s,v)
          call term_density(nb, nbt, idxq(1,s,v), Sq(1,1,s,v), psiHb, psiE, psiB, Tq, rho(1,1,s))
          call term_phi_a(nb, nbt, psiB, Bq(1,1,s,v), Wq(1,1,s,v), aowR(1,1,s), tmp, Phi, Amat)
          call probe_reduce_s(nb, nc2, ao, Amat, aow2R(1,1,1,s), Phi, tth(1,1,v+1))
       enddo
       ! (f_xc[P_v], D^t): weighted kernel potential of P_v
       do g = 1, nb
          gg = g0 + g - 1
          do t = 1, 2
             do y = 1, ndc
                acc = 0.0_dp
                do s = 1, 2
                   do x = 1, ndc
                      acc = acc + rho(g,x,s)*fxcw(y,t,x,s,gg)
                   enddo
                enddo
                wv(g,y,t) = acc
             enddo
          enddo
       enddo
       call make_aow_s(nb, nc2, ao, wv, aow1, aow21)
       do t = 1, 2
          call dgemm('N','N', nb, nocc(t), nao_g, 1.0_dp, aow1(1,1,t), nb, CHg, nao_g, 0.0_dp, tmp, nb)
          call dgemm('N','T', nb, nao_g, nocc(t), 1.0_dp, tmp, nb, CHg, nao_g, 0.0_dp, Amat, nb)
          call probe_reduce_s(nb, nc2, ao, Amat, aow21(1,1,1,t), PhiD(1,1,t), tth(1,1,v+1))
       enddo
    enddo

  end subroutine probe_q_block

  ! psi_B (values + gradients) of a term and its density rho = psi_B S psi_B^T
  subroutine term_density(nb, nbt, idx, S, psiHb, psiE, psiB, Tq, rho)

    integer(is), intent(in) :: nb, nbt, idx(maxnb_q)
    real(dp), intent(in)    :: S(maxnb_q,maxnb_q), psiHb(nb,nocca,ncomp), psiE(nb,max(nexp_q,1),ncomp)
    real(dp), intent(inout) :: psiB(nb,maxnb_q,ncomp), Tq(nb,maxnb_q)
    real(dp), intent(out)   :: rho(nb,ndc)

    call qf_density(nb, nbt, maxnb_q, nexp_q, idx, S, psiHb, psiE, psiB, Tq, rho)

  end subroutine term_density

  ! Phi = psi_B W^T and A = (aow B) W^T of a term
  subroutine term_phi_a(nb, nbt, psiB, B, W, aow, tmp, Phi, Amat)

    integer(is), intent(in) :: nb, nbt
    real(dp), intent(in)    :: psiB(nb,maxnb_q,ncomp), B(nao_g,maxnb_q), W(nao_g,maxnb_q), aow(nb,nao_g)
    real(dp), intent(inout) :: tmp(nb,max(maxnb_q,nocca))
    real(dp), intent(out)   :: Phi(nb,nao_g), Amat(nb,nao_g)

    if (nbt == 0) then
       Phi = 0.0_dp; Amat = 0.0_dp
       return
    endif
    call dgemm('N','T', nb, nao_g, nbt, 1.0_dp, psiB, nb, W, nao_g, 0.0_dp, Phi, nb)
    call dgemm('N','N', nb, nbt, nao_g, 1.0_dp, aow, nb, B, nao_g, 0.0_dp, tmp, nb)
    call dgemm('N','T', nb, nao_g, nbt, 1.0_dp, tmp, nb, W, nao_g, 0.0_dp, Amat, nb)

  end subroutine term_phi_a

  ! aow = wv0/2 phi + sum_c wv_c d_c phi and aow2_x = wv0/2 d_x phi + sum_c
  ! wv_c d_x d_c phi, both spins (called inside the parallel region of
  ! xc_probe_super, as probe_reduce_s)
  subroutine make_aow_s(nb, nc2, ao, wv, aow, aow2)

    integer(is), intent(in) :: nb, nc2
    real(dp), intent(in)    :: ao(nb,nao_g,nc2), wv(nb,ndc,2)
    real(dp), intent(out)   :: aow(nb,nao_g,2), aow2(nb,nao_g,3,2)

    integer(is) :: mu, s, c, x

    do mu = 1, nao_g
       do s = 1, 2
          aow(:,mu,s) = 0.5_dp*wv(:,1,s)*ao(:,mu,1)
          do c = 2, ncomp
             aow(:,mu,s) = aow(:,mu,s) + wv(:,c,s)*ao(:,mu,c)
          enddo
          do x = 1, 3
             aow2(:,mu,x,s) = 0.5_dp*wv(:,1,s)*ao(:,mu,1+x)
             if (ncomp > 1) then
                do c = 1, 3
                   aow2(:,mu,x,s) = aow2(:,mu,x,s) + wv(:,c+1,s)*ao(:,mu,d2idx(x,c))
                enddo
             endif
          enddo
       enddo
    enddo

  end subroutine make_aow_s

  subroutine probe_reduce_s(nb, nc2, ao, Amat, aow2, Phi, t)

    integer(is), intent(in)  :: nb, nc2
    real(dp), intent(in)     :: ao(nb,nao_g,nc2), Amat(nb,nao_g), aow2(nb,nao_g,3), Phi(nb,nao_g)
    real(dp), intent(inout)  :: t(nao_g,3)

    integer(is) :: mu, x

    do mu = 1, nao_g
       do x = 1, 3
          t(mu,x) = t(mu,x) + dot_product(ao(:,mu,1+x), Amat(:,mu)) + dot_product(aow2(:,mu,x), Phi(:,mu))
       enddo
    enddo

  end subroutine probe_reduce_s

  ! psi_B (values + gradients) of a quadratic-form term and its density
  ! rho = sum_ab psi_a S_ab psi_b (value and gradient components)
  subroutine qf_density(nb, nbt, maxnb, nexp, idx, S, psiHb, psiE, psiB, Tq, rho)

    integer(is), intent(in) :: nb, nbt, maxnb, nexp, idx(maxnb)
    real(dp), intent(in)    :: S(maxnb,maxnb), psiHb(nb,nocca,ncomp), psiE(nb,max(nexp,1),ncomp)
    real(dp), intent(inout) :: psiB(nb,maxnb,ncomp), Tq(nb,maxnb)
    real(dp), intent(out)   :: rho(nb,ndc)

    integer(is) :: a, c, j

    do c = 1, ncomp
       do a = 1, nbt
          j = idx(a)
          if (j <= nocca) then
             psiB(:,a,c) = psiHb(:,j,c)
          else
             psiB(:,a,c) = psiE(:,j-nocca,c)
          endif
       enddo
    enddo
    rho = 0.0_dp
    if (nbt == 0) return
    call dgemm('N','N', nb, nbt, nbt, 1.0_dp, psiB, nb, S, maxnb, 0.0_dp, Tq, nb)
    do a = 1, nbt
       rho(:,1) = rho(:,1) + Tq(:,a)*psiB(:,a,1)
       do c = 2, ndc
          rho(:,c) = rho(:,c) + 2.0_dp*Tq(:,a)*psiB(:,a,c)
       enddo
    enddo

  end subroutine qf_density

end module mrsf_xcgrid
