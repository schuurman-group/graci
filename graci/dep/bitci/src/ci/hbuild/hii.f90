!**********************************************************************
! Calculation of the on-diagonal matrix elements of the MRCI
! Hamiltonian matrix
!**********************************************************************
module hii

  implicit none

contains

!######################################################################
! hmat_diagonal: computes the on-diagonal Hamiltonian matrix elements
!                and their spin-coupling averaged values, one class of
!                configurations (ref, 1I, 2I, 1E, 2E, 1I1E) after the
!                other
!######################################################################
  subroutine hmat_diagonal(hdiag,csfdim,averageii,confdim,cfg)
    
    use constants
    use bitglobal
    use conftype
    
    implicit none

    ! Total number of CSFs and configurations
    integer(is), intent(in) :: csfdim,confdim
    
    ! On-diagonal Hamiltonian matrix elements
    real(dp), intent(out)   :: hdiag(csfdim)

    ! On-diagonal Hamiltonian matrix elements
    ! averaged over spin couplings
    real(dp), intent(out)   :: averageii(confdim)

    ! MRCI configuration derived type
    type(mrcfg), intent(in) :: cfg
    
    ! Everything else
    integer(is)             :: n1,n2,ilast

!----------------------------------------------------------------------
! Initialisation
!----------------------------------------------------------------------
    hdiag=0.0d0
    averageii=0.0d0
    n1=cfg%n1h+1
    n2=cfg%n2h+1
    
!----------------------------------------------------------------------
! (1) Reference space configurations (given in the internal MO space)
!----------------------------------------------------------------------
    call diagonal_class(cfg%n_int_I,cfg%n0h,cfg%conf0h,cfg%sop0h,&
         cfg%csfs0h,cfg%m2c,0,csfdim,confdim,hdiag,averageii)
    
!----------------------------------------------------------------------
! (2) 1I configurations
!----------------------------------------------------------------------
    ilast=cfg%n0h
    if (cfg%n1I > 0) call diagonal_class(n_int,&
         cfg%off1I(n1)-cfg%off1I(1),cfg%conf1I,cfg%sop1I,cfg%csfs1I,&
         cfg%m2c,ilast,csfdim,confdim,hdiag,averageii)

!----------------------------------------------------------------------
! (3) 2I configurations
!----------------------------------------------------------------------
    ilast=ilast+cfg%n1I
    if (cfg%n2I > 0) call diagonal_class(n_int,&
         cfg%off2I(n2)-cfg%off2I(1),cfg%conf2I,cfg%sop2I,cfg%csfs2I,&
         cfg%m2c,ilast,csfdim,confdim,hdiag,averageii)

!----------------------------------------------------------------------
! (4) 1E configurations
!----------------------------------------------------------------------
    ilast=ilast+cfg%n2I
    if (cfg%n1E > 0) call diagonal_class(n_int,&
         cfg%off1E(n1)-cfg%off1E(1),cfg%conf1E,cfg%sop1E,cfg%csfs1E,&
         cfg%m2c,ilast,csfdim,confdim,hdiag,averageii)

!----------------------------------------------------------------------
! (5) 2E configurations
!----------------------------------------------------------------------
    ilast=ilast+cfg%n1E
    if (cfg%n2E > 0) call diagonal_class(n_int,&
         cfg%off2E(n2)-cfg%off2E(1),cfg%conf2E,cfg%sop2E,cfg%csfs2E,&
         cfg%m2c,ilast,csfdim,confdim,hdiag,averageii)

!----------------------------------------------------------------------
! (6) 1I1E configurations
!----------------------------------------------------------------------
    ilast=ilast+cfg%n2E
    if (cfg%n1I1E > 0) call diagonal_class(n_int,&
         cfg%off1I1E(n2)-cfg%off1I1E(1),cfg%conf1I1E,cfg%sop1I1E,&
         cfg%csfs1I1E,cfg%m2c,ilast,csfdim,confdim,hdiag,averageii)

    return
    
  end subroutine hmat_diagonal

!######################################################################
! diagonal_class: on-diagonal Hamiltonian matrix elements of the CSFs
!                 of one class of configurations. The configurations are
!                 independent of each other (threaded): each of them
!                 writes its own CSFs in hdiag and one element of
!                 averageii
!######################################################################
  subroutine diagonal_class(n,nconf,conf,sop,csfs,m2c,ilast,csfdim,&
       confdim,hdiag,averageii)

    use constants
    use bitglobal
    use mrciutils
    use hparam
    use hbuild_mrci
    use mrci_integrals
    use dftmrci
    
    implicit none

    ! Number of 64-bit integers per bit string, number of configurations
    integer(is), intent(in)    :: n,nconf

    ! Configurations, SOPs, first CSF of every configuration
    integer(ib), intent(in)    :: conf(n,2,nconf),sop(n,2,nconf)
    integer(is), intent(in)    :: csfs(nconf+1)

    ! MO index mapping array
    integer(is), intent(in)    :: m2c(nmo)
    
    ! Number of configurations in the classes before this one
    integer(is), intent(in)    :: ilast

    ! Dimensions
    integer(is), intent(in)    :: csfdim,confdim

    ! On-diagonal Hamiltonian matrix elements, and averaged over the spin
    ! couplings
    real(dp), intent(inout)    :: hdiag(csfdim),averageii(confdim)

    ! Working arrays
    integer(ib)                :: conf_full(n_int,2)
    integer(ib)                :: sop_full(n_int,2)
    real(dp), allocatable      :: harr(:)
    
    ! MO classes
    integer(is)                :: socc(nmo),docc(nmo),unocc(nmo)
    integer(is)                :: nopen,nsocc,ndocc,nunocc

    ! Difference configuration information
    integer(is)                :: ndiff
    integer(is)                :: Dw(nmo,2)

    ! Number of open shells preceding each MO
    integer(is)                :: nbefore(nmo)
    
    ! Everything else
    integer(is)                :: iconf,iomega,nsp
    real(dp)                   :: hsum

    !$omp parallel default(shared) &
    !$omp& private(iconf,conf_full,sop_full,harr,socc,docc,unocc,nopen,&
    !$omp& nsocc,ndocc,nunocc,ndiff,Dw,nbefore,iomega,nsp,hsum)
    allocate(harr(maxval(ncsfs(0:nomax))))

    !$omp do schedule(dynamic,32)
    do iconf=1,nconf

       ! Number of open shells and of CSFs
       nopen=sop_nopen(sop(:,:,iconf),n)
       nsp=ncsfs(nopen)

       ! Configuration and SOP in the full MO space
       conf_full=0_ib
       sop_full=0_ib
       conf_full(1:n,:)=conf(:,:,iconf)
       sop_full(1:n,:)=sop(:,:,iconf)

       ! Get all the configuration information needed to evaluate
       ! the on-diagonal Hamiltonian matrix element
       call package_confinfo(sop_full,conf_full,unocc,socc,docc,nunocc,&
            nsocc,ndocc,Dw,ndiff,nbefore)

       ! On-diagonal Hamiltonian matrix elements for all CSFs generated
       ! by the current configuration
       call hii_mrci(harr(1:nsp),nsp,sop_full,nopen,socc,nsocc,&
            docc,ndocc,unocc,nunocc,nbefore,Dw,ndiff,m2c)

       ! Apply any DFT/MRCI corrections to the on-diagonal
       ! matrix elements
       if (ldftmrci) call hii_dftmrci(harr(1:nsp),nsp,Dw,ndiff,&
            nopen,m2c,sop_full,socc,nsocc,nbefore)

       ! Fill in the hdiag and averageii arrays
       hsum=0.0d0
       do iomega=1,csfs(iconf+1)-csfs(iconf)
          hdiag(csfs(iconf)+iomega-1)=harr(iomega)
          hsum=hsum+harr(iomega)
       enddo
       averageii(ilast+iconf)=hsum/nsp
       
    enddo
    !$omp end do

    deallocate(harr)
    !$omp end parallel

    return
    
  end subroutine diagonal_class
  
!######################################################################
  
end module hii
