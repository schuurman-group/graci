!**********************************************************************
! mrsf_interface: C-bound entry points of the MRSF-TDDFT library
!**********************************************************************
module mrsf_interface

  use iso_c_binding
  use mrsf_constants
  use mrsf_global
  use mrsf_io
  use mrsf_space
  use mrsf_integrals
  use mrsf_sigma_mod
  use mrsf_xcgrid, only: time_xc, nxc_calls, nxc_vecs, time_probe, nprobe_calls
  use mrsf_davidson
  use mrsf_etensor
  use mrsf_density_mod
  use mrsf_gradient, only: grad_free
  use mrsf_overlap, only: time_ovl, novl_calls
  use mrsf_sblocks, only: sb_ready
  use mrsf_sexch, only: sx_tensor
  use mrsf_cvsets, only: mset
  use mrsf_cv

  implicit none

contains

!######################################################################
! mrsf_set_frozen_core: number of doubly occupied MOs (the lowest by
! orbital energy) excluded from the response space (must precede
! mrsf_initialise)
!######################################################################
  subroutine mrsf_set_frozen_core(nfc1) bind(c, name='mrsf_set_frozen_core')

    integer(is), intent(in) :: nfc1

    nfc_req = nfc1

  end subroutine mrsf_set_frozen_core

!######################################################################
! mrsf_set_variant: 0 MRSF-TDDFT, 1 CV-MRSF-TDDFT (must precede
! mrsf_initialise)
!######################################################################
  subroutine mrsf_set_variant(ivar1) bind(c, name='mrsf_set_variant')

    integer(is), intent(in) :: ivar1

    if (ivar1 /= 0 .and. ivar1 /= 1) call mrsf_error('mrsf_set_variant: 0 or 1 expected')
    nset = merge(4_is, 0_is, ivar1 == 1)

  end subroutine mrsf_set_variant

!######################################################################
! mrsf_cv_tables: the coupling tables of the CV-MRSF sets for one
! manifold (see mrsf_cv); nk1 = 4 or 5 sets
!######################################################################
  subroutine mrsf_cv_tables(mult1, nk1, theta1, ta1, tb1, to1, fp1, wco1, wov1, vj1, vk1, ck1) &
       bind(c, name='mrsf_cv_tables')

    integer(is), intent(in)  :: mult1
    integer(is), intent(out) :: nk1
    real(dp), intent(out)    :: theta1(mset), ta1(2,2,mset), tb1(2,2,mset), to1(2,2,3,mset), fp1(3,mset)
    real(dp), intent(out)    :: wco1(3,2,2,mset), wov1(3,2,2,mset)
    real(dp), intent(out)    :: vj1(3,mset,mset), vk1(2,2,mset,mset), ck1(2,2,mset,mset)

    call cv_tables(mult1)
    ! the small terms have to be made again for the other manifold
    if (mult1 /= cv_mult) cv_ready = .false.
    nk1 = nk
    theta1 = 0.0_dp
    theta1(mt0:mt1) = 1.0_dp
    ta1 = ta; tb1 = tb; to1 = to; fp1 = tfp
    wco1 = wco; wov1 = wov
    vj1 = tvj; vk1 = tvk; ck1 = tck

  end subroutine mrsf_cv_tables

!######################################################################
! mrsf_set_exchange: 0 auto (explicit tensor when it fits mem_budget),
! 1 explicit (ij|ab) tensor, 2 DF plane sweep (before mrsf_int_initialise)
!######################################################################
  subroutine mrsf_set_exchange(mode1) bind(c, name='mrsf_set_exchange')

    integer(is), intent(in) :: mode1

    exchange_mode = mode1

  end subroutine mrsf_set_exchange

!######################################################################
! mrsf_initialise
!######################################################################
  subroutine mrsf_initialise(nmo1, nel1, imult1, mosym1, occ1, moen1, fa1, fb1, &
       chf1, spc1, escf1, ipg1, label1, verbose1) bind(c, name='mrsf_initialise')

    integer(is), intent(in)            :: nmo1, nel1, imult1, ipg1
    integer(ib), intent(in)            :: mosym1(nmo1)
    real(dp), intent(in)               :: occ1(nmo1), moen1(nmo1)
    real(dp), intent(in)               :: fa1(nmo1,nmo1), fb1(nmo1,nmo1)
    real(dp), intent(in)               :: chf1, spc1(3), escf1
    character(kind=c_char), intent(in) :: label1(*)
    logical(c_bool), intent(in)        :: verbose1
    integer(is)                        :: a, b, i, j

    ! release the orbital data of a previous initialisation; the
    ! integrals are kept and reused if their key matches
    call free_orbital_data()

    nmo       = nmo1
    nel       = nel1
    imult_ref = imult1
    ipg       = ipg1
    chf       = chf1
    spc       = spc1
    escf      = escf1
    verbose   = logical(verbose1)
    call c2fstr(label1, label)

    if (imult_ref /= 3) call mrsf_error('the reference must be a triplet')

    allocate(occ(nmo), moen(nmo), mosym(nmo))
    occ   = occ1
    moen  = moen1
    mosym = int(mosym1, is)

    call setup_space()

    ! Fock matrix blocks
    allocate(FaHH(nocca,nocca), FbPP(nvirb,nvirb))
    do j = 1, nocca
       do i = 1, nocca
          FaHH(i,j) = fa1(Hmap(i),Hmap(j))
       enddo
    enddo
    do b = 1, nvirb
       do a = 1, nvirb
          FbPP(a,b) = fb1(Pmap(a),Pmap(b))
       enddo
    enddo
    if (nset > 0) then
       ! the invariance needs the exchange fraction of the functional in
       ! all exchange-type terms
       if (maxval(abs(spc - chf)) > 1.0e-10_dp) &
            call mrsf_error('CV-MRSF-TDDFT: the spin-pair couplings must equal the exchange fraction')
       allocate(FbarMO(nmo,nmo), FbetaVC(nV,nC))
       FbarMO = 0.5_dp*(fa1 + fb1)
       do i = 1, nC
          do a = 1, nV
             FbetaVC(a,i) = fb1(Pmap(2+a),Hmap(i))
          enddo
       enddo
    endif
    cv_ready = .false.

    ! the work buffer is laid out for the current column count
    if (allocated(Twork)) deallocate(Twork)
    nvmax = 0

    init_done = .true.

    if (verbose) then
       write(6,'(/,2x,a)') 'MRSF-TDDFT library initialised'
       write(6,'(2x,a,i0,a,i0,a,i0,a,i0)') 'nmo = ', nmo, ', nC = ', nC, &
            ', nV = ', nV, ', xdim = ', xdim_tot
       write(6,'(2x,a,i0,a,i0)') 'SOMOs (MO indices): ', iO1, ', ', iO2
       write(6,'(2x,a,f8.4)') 'HF exchange fraction: ', chf
       if (nfc > 0) write(6,'(2x,a,i0,a,i0,a)') 'frozen core: ', nfc, &
            ' doubly occupied MOs excluded (', nocca_act, ' active holes)'
    endif

  end subroutine mrsf_initialise

!######################################################################
! mrsf_int_initialise
!######################################################################
  subroutine mrsf_int_initialise(method1, prec1, erifile1, vvstore1, membudget1, stamp1) &
       bind(c, name='mrsf_int_initialise')

    character(kind=c_char), intent(in) :: method1(*), prec1(*), erifile1(*), vvstore1(*), stamp1(*)
    real(dp), intent(in)               :: membudget1
    character(len=255)                 :: method, prec, erifile, vvstore, stamp

    call c2fstr(method1, method)
    call c2fstr(prec1, prec)
    call c2fstr(erifile1, erifile)
    call c2fstr(vvstore1, vvstore)
    call c2fstr(stamp1, stamp)

    if (trim(method) /= 'df') call mrsf_error('only density-fitted integrals are supported')
    mem_budget = membudget1 * 1.0e9_dp

    call load_df_file(erifile, prec, vvstore, mem_budget, stamp)

  end subroutine mrsf_int_initialise

!######################################################################
! mrsf_int_load_mem: ingestion of the packed DF tensor from memory
! (double precision): B1 is the (naux, npair) C-ordered NumPy array of
! graci.core.ao2mo seen as the F-contiguous (npair, naux) matrix; the
! file name and the stamp (hash of geometry and MOs) form the reuse key
! as for the file path
!######################################################################
  subroutine mrsf_int_load_mem(prec1, erifile1, vvstore1, membudget1, stamp1, naux1, npair1, B1) &
       bind(c, name='mrsf_int_load_mem')

    character(kind=c_char), intent(in) :: prec1(*), erifile1(*), vvstore1(*), stamp1(*)
    real(dp), intent(in)               :: membudget1
    integer(is), intent(in)            :: naux1, npair1
    real(dp), intent(in)               :: B1(npair1, naux1)
    character(len=255)                 :: prec, erifile, vvstore, stamp

    call c2fstr(prec1, prec)
    call c2fstr(erifile1, erifile)
    call c2fstr(vvstore1, vvstore)
    call c2fstr(stamp1, stamp)
    mem_budget = membudget1 * 1.0e9_dp

    call load_df_mem(erifile, prec, vvstore, mem_budget, stamp, naux1, npair1, B1)

  end subroutine mrsf_int_load_mem

!######################################################################
! mrsf_int_load_blocks: integrals in symmetry blocks from memory (the MO
! tensor of scf_df_mo in libscf; see sb_load), always double precision.
!   nir1 irreps, irr1(nmo) their numbers 0, 1, ... for the orbitals;
!   per irrep nm1 orbitals, np1 stored pairs, nq1 auxiliary functions;
!   off1(g,h,G): start of the block (g,h) in a column of the array of G
! mrsf_int_reuse_blocks: iok = 1 if the loaded blocks belong to this file
! name, stamp and orbital classes (nothing has to be loaded)
! mrsf_int_blocked: iok = 1 if the loaded integrals are in this form
!######################################################################
  subroutine mrsf_int_load_blocks(erifile1, membudget1, stamp1, nmo1, nir1, irr1, nm1, np1, nq1, off1, M1) &
       bind(c, name='mrsf_int_load_blocks')

    character(kind=c_char), intent(in) :: erifile1(*), stamp1(*)
    real(dp), intent(in)               :: membudget1
    integer(is), intent(in)            :: nmo1, nir1, irr1(nmo1), nm1(8), np1(8), nq1(8), off1(8,8,8)
    real(dp), intent(in)               :: M1(*)
    character(len=255)                 :: erifile, stamp

    if (nmo1 /= nmo) call mrsf_error('mrsf_int_load_blocks: inconsistent nmo')
    if (nir1 < 1 .or. nir1 > 8 .or. minval(irr1) < 0 .or. maxval(irr1) >= nir1) &
         call mrsf_error('mrsf_int_load_blocks: bad irreps')
    call c2fstr(erifile1, erifile)
    call c2fstr(stamp1, stamp)
    mem_budget = membudget1 * 1.0e9_dp
    call grad_free()
    call load_blocks(erifile, stamp, mem_budget, nir1, irr1+1, nm1, np1, nq1, off1, M1)

  end subroutine mrsf_int_load_blocks

  subroutine mrsf_int_reuse_blocks(erifile1, membudget1, stamp1, iok) bind(c, name='mrsf_int_reuse_blocks')

    character(kind=c_char), intent(in) :: erifile1(*), stamp1(*)
    real(dp), intent(in)               :: membudget1
    integer(is), intent(out)           :: iok
    character(len=255)                 :: erifile, stamp

    call c2fstr(erifile1, erifile)
    call c2fstr(stamp1, stamp)
    mem_budget = membudget1 * 1.0e9_dp
    iok = merge(1_is, 0_is, blocks_reuse(erifile, stamp, mem_budget))

  end subroutine mrsf_int_reuse_blocks

  subroutine mrsf_int_blocked(iok) bind(c, name='mrsf_int_blocked')

    integer(is), intent(out) :: iok

    iok = merge(1_is, 0_is, sb_ready)

  end subroutine mrsf_int_blocked

!######################################################################
! mrsf_get_dims: xdim1 is the full vector length (xdim_tot)
!######################################################################
  subroutine mrsf_get_dims(nocca1, nvirb1, xdim1, naux1) bind(c, name='mrsf_get_dims')

    integer(is), intent(out) :: nocca1, nvirb1, xdim1, naux1

    nocca1 = nocca
    nvirb1 = nvirb
    xdim1  = xdim_tot
    naux1  = naux

  end subroutine mrsf_get_dims

!######################################################################
! mrsf_diag: Davidson diagonalisation for one (irrep, mult) block
!######################################################################
  subroutine mrsf_diag(irrep1, imult1, nroots1, nextra1, maxvec1, maxiter1, tol1, &
       nguess1, xdim1, ener1, xvec1, nvec1, niter1, iconv1) bind(c, name='mrsf_diag')

    integer(is), intent(in)    :: irrep1, imult1, nextra1, maxvec1, maxiter1, xdim1
    integer(is), intent(in)    :: nguess1
    integer(is), intent(inout) :: nroots1
    real(dp), intent(in)       :: tol1
    real(dp), intent(out)      :: ener1(*)
    real(dp), intent(inout)    :: xvec1(*)
    integer(is), intent(out)   :: nvec1, niter1, iconv1
    real(dp)                   :: t0

    if (xdim1 /= xdim_tot) call mrsf_error('mrsf_diag: inconsistent xdim')
    if (imult1 /= 1 .and. imult1 /= 3) call mrsf_error('mrsf_diag: mult must be 1 or 3')

    t0 = wall_time()
    call davidson_solve(imult1, irrep1, nroots1, nextra1, maxvec1, maxiter1, tol1, &
         max(nguess1, 0_is), ener1, xvec1, nvec1, niter1, iconv1)
    if (verbose) write(6,'(2x,a,f10.2,a,/)') 'Davidson time: ', wall_time()-t0, ' s'

  end subroutine mrsf_diag

!######################################################################
! mrsf_sigma: A x for a batch of compressed vectors (validation)
!######################################################################
  subroutine mrsf_sigma_c(imult1, irrep1, nvec1, xdim1, x1, ax1) bind(c, name='mrsf_sigma')

    integer(is), intent(in) :: imult1, irrep1, nvec1, xdim1
    real(dp), intent(in)    :: x1(xdim1,nvec1)
    real(dp), intent(out)   :: ax1(xdim1,nvec1)

    if (xdim1 /= xdim_tot) call mrsf_error('mrsf_sigma: inconsistent xdim')
    call sigma_batch(nvec1, imult1, irrep1, x1, ax1)

  end subroutine mrsf_sigma_c

!######################################################################
! mrsf_diagonal
!######################################################################
  subroutine mrsf_diagonal(imult1, xdim1, d1) bind(c, name='mrsf_diagonal')

    integer(is), intent(in) :: imult1, xdim1
    real(dp), intent(out)   :: d1(xdim1)

    if (xdim1 /= xdim_tot) call mrsf_error('mrsf_diagonal: inconsistent xdim')
    call diagonal(imult1, d1)

  end subroutine mrsf_diagonal

!######################################################################
! mrsf_density: state 1-RDMs (spin-summed, MO basis); ncol1 = columns
! of a vector (nocca for MRSF); arrays passed by address
!######################################################################
  subroutine mrsf_density_c(nmo1, occ1, imult1, ncol1, xdim1, nroots1, xvec1, dmat1) &
       bind(c, name='mrsf_density')

    integer(is), intent(in) :: nmo1, imult1, ncol1, xdim1, nroots1
    real(dp), intent(in)    :: occ1(nmo1), xvec1(xdim1,nroots1)
    real(dp), intent(out)   :: dmat1(nmo1,nmo1,nroots1)
    integer(is), allocatable :: ipairs(:,:)
    integer(is)              :: k

    allocate(ipairs(2,nroots1))
    do k = 1, nroots1
       ipairs(:,k) = k
    enddo
    call tdm_pairs(nmo1, occ1, imult1, ncol1, xdim1, nroots1, nroots1, nroots1, ipairs, &
         xvec1, xvec1, dmat1)
    deallocate(ipairs)

  end subroutine mrsf_density_c

!######################################################################
! mrsf_tdm: 1-TDMs <bra|E_pq|ket> for pairs of states
!######################################################################
  subroutine mrsf_tdm(nmo1, occ1, imult1, ncol1, xdim1, npairs1, nb1, nk1, ipairs1, xb1, xk1, &
       rho1) bind(c, name='mrsf_tdm')

    integer(is), intent(in) :: nmo1, imult1, ncol1, xdim1, npairs1, nb1, nk1
    real(dp), intent(in)    :: occ1(nmo1)
    integer(is), intent(in) :: ipairs1(2,npairs1)
    real(dp), intent(in)    :: xb1(xdim1,nb1), xk1(xdim1,nk1)
    real(dp), intent(out)   :: rho1(nmo1,nmo1,npairs1)

    call tdm_pairs(nmo1, occ1, imult1, ncol1, xdim1, npairs1, nb1, nk1, ipairs1, xb1, xk1, rho1)

  end subroutine mrsf_tdm

!######################################################################
! mrsf_finalise
!######################################################################
  subroutine mrsf_finalise() bind(c, name='mrsf_finalise')

    call mrsf_finalise_f()

  end subroutine mrsf_finalise

!######################################################################
! mrsf_report_timings: prints the accumulated timings of the current
! section (if verbose) and resets the counters, leaving the loaded
! integrals and orbital data in place
!######################################################################
  subroutine mrsf_report_timings() bind(c, name='mrsf_report_timings')

    call report_timings()

  end subroutine mrsf_report_timings

!######################################################################
! mrsf_reset_timings: resets the accumulated timings without printing
! them (the gradient pass reports its own stage timings, so its library
! calls must not show up in the report of the next section)
!######################################################################
  subroutine mrsf_reset_timings() bind(c, name='mrsf_reset_timings')

    call reset_timings()

  end subroutine mrsf_reset_timings

  subroutine free_orbital_data()

    if (allocated(occ)) deallocate(occ)
    if (allocated(moen)) deallocate(moen)
    if (allocated(mosym)) deallocate(mosym)
    if (allocated(Hmap)) deallocate(Hmap)
    if (allocated(Pmap)) deallocate(Pmap)
    if (allocated(Hinv)) deallocate(Hinv)
    if (allocated(Pinv)) deallocate(Pinv)
    if (allocated(slot_irrep)) deallocate(slot_irrep)
    if (allocated(FaHH)) deallocate(FaHH)
    if (allocated(FbPP)) deallocate(FbPP)
    if (allocated(FbarMO)) deallocate(FbarMO, FbetaVC)
    if (allocated(frozen_hole)) deallocate(frozen_hole)
    if (allocated(hact)) deallocate(hact)
    if (allocated(cact)) deallocate(cact)
    nfc = 0
    init_done = .false.

  end subroutine free_orbital_data

  subroutine mrsf_finalise_f()

    call report_timings()
    call grad_free()
    call free_ints()
    call cv_free()
    call free_orbital_data()
    nset = 0
    nfc_req = 0

  end subroutine mrsf_finalise_f

  subroutine report_timings()

    real(dp)         :: gflop
    character(len=6) :: tag

    if (verbose .and. (nsigma_calls > 0 .or. nxc_calls > 0 .or. novl_calls > 0)) then
       write(6,'(/,2x,a)') 'MRSF timings'
       if (nsigma_calls > 0) then
          write(6,'(2x,a,f10.2,a)') 'integral ingestion : ', time_load, ' s'
          write(6,'(2x,a,f10.2,a,i0,a,i0,a)') 'sigma vectors      : ', time_sigma, &
               ' s (', nsigma_calls, ' calls, ', nsigma_vecs, ' vectors)'
          write(6,'(2x,a,f10.2,a)') '  exchange term    : ', time_exch, ' s'
          if (time_exch > 0.0_dp .and. .not. sb_ready) then
             ! sweep: 2 naux nvirb^2 nocca + step 2: 2 naux nvirb nocca^2 per vector
             gflop = 2.0_dp * real(naux,dp) * real(nvirb,dp) * real(nocca,dp) &
                  * real(nvirb + nocca,dp) * real(nsigma_vecs,dp) / 1.0e9_dp
             write(6,'(2x,a,f10.1,a,f10.2,a)') '  exchange kernel  : ', gflop, &
                  ' GFLOP, ', gflop / time_exch, ' GFLOP/s'
          endif
          if (netens_vecs > 0) then
             tag = 'tensor'
             if (sb_ready .and. .not. sx_tensor) tag = 'sweep '
             write(6,'(2x,3a,f10.2,a,f10.2,a,i0,a,f10.1,a,f10.2,a)') '  exchange ', tag, '  : build ', &
                  time_ebuild, ' s, sigma ', time_etens, ' s (', netens_vecs, ' vectors, ', &
                  flop_etens/1.0e9_dp, ' GFLOP, ', flop_etens/1.0e9_dp/max(time_etens,1.0e-12_dp), ' GFLOP/s)'
          endif
       endif
       if (nxc_calls > 0) write(6,'(2x,a,f10.2,a,i0,a,i0,a)') &
            'xc kernel (grid)   : ', time_xc, ' s (', nxc_calls, ' calls, ', nxc_vecs, ' vectors)'
       if (nprobe_calls > 0) write(6,'(2x,a,f10.2,a,i0,a)') 'xc probe (grid)    : ', time_probe, &
            ' s (', nprobe_calls, ' calls)'
       if (novl_calls > 0) write(6,'(2x,a,f10.3,a,i0,a)') 'state overlaps     : ', time_ovl, &
            ' s (', novl_calls, ' calls)'
    endif

    call reset_timings()

  end subroutine report_timings

  subroutine reset_timings()

    time_load = 0.0_dp; time_sigma = 0.0_dp; time_exch = 0.0_dp
    nsigma_calls = 0; nsigma_vecs = 0
    time_ebuild = 0.0_dp; time_etens = 0.0_dp; flop_etens = 0.0_dp; netens_vecs = 0
    time_xc = 0.0_dp; nxc_calls = 0; nxc_vecs = 0; time_probe = 0.0_dp; nprobe_calls = 0
    time_ovl = 0.0_dp; novl_calls = 0

  end subroutine reset_timings

end module mrsf_interface
