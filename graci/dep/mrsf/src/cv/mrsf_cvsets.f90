!**********************************************************************
! mrsf_cvsets: the C -> V sets of CV-MRSF-TDDFT as used by the sigma
! vectors, the densities and the overlaps
!
! The SOMO states of the sets y_m(a,i):
!   G = O1 -> O2 slot, D = O2 -> O1 slot, S = [O1O1 - O2O2]/sqrt2,
!   T = the triplet pair; U = T with i -> a triplet (triplets only, the
!   C -> V part of the MRSF slots)
!
! For the overlaps a state is written as Psi = (phi + p F phi)/sqrt2, F
! the exchange of the alpha and beta strings, p = +1 (singlets) or -1:
!   phi = sum A(a,i) |i)|a) + sum_xy D_xy(b,j) |j->b,x)|y)
! with the strings |i) = a_i |C O1 O2>, |a) = a+_a |C>, |y) = |a = O_y)
! and |j->b,x) = a+_b a_j |x). D_xy are the sets by the SOMO left in each
! string; rotations of the SOMOs act on x and y.
!**********************************************************************
module mrsf_cvsets

  use mrsf_constants

  implicit none

  integer(is), parameter :: sG = 1, sD = 2, sS = 3, sT = 4, sU = 5, mset = 5
  ! the sets of an amplitude vector (G, D, S, T)
  integer(is), parameter :: nset_cv = 4
  real(dp), parameter, private :: h2 = sqrt(0.5_dp)

contains

!######################################################################
! cv_embedding: couplings of the sets with the C -> O slots (ta), the
! O -> V slots (tb) and the pair slots OO, G, D (tfp) through a one-
! electron operator f:
!   <O_s <- i|f|y_m(b,i)> = ta(x,s,m) f(b,O_x)
!   <a <- O_s|f|y_m(a,j)> = -tb(x,s,m) f(j,O_x)
!   <pair k|f|y_m(b,j)>   = tfp(k,m) f(b,j)
!######################################################################
  pure subroutine cv_embedding(mult, ta, tb, tfp)

    integer(is), intent(in) :: mult
    real(dp), intent(out)   :: ta(2,2,mset), tb(2,2,mset), tfp(3,mset)
    real(dp), parameter     :: s32 = sqrt(1.5_dp)
    real(dp), parameter     :: e(2,2) = reshape((/ 1.0_dp, 0.0_dp, 0.0_dp,  1.0_dp /), (/ 2, 2 /))
    real(dp), parameter     :: d(2,2) = reshape((/ 1.0_dp, 0.0_dp, 0.0_dp, -1.0_dp /), (/ 2, 2 /))
    real(dp)                :: f

    f = merge(1.0_dp, -1.0_dp, mult == 1)
    ta = 0.0_dp; tb = 0.0_dp; tfp = 0.0_dp
    ta(2,1,sG) = -1.0_dp
    tb(1,2,sG) = f
    ta(1,2,sD) = -1.0_dp
    tb(2,1,sD) = f
    ta(:,:,sS) = -h2*d
    tb(:,:,sS) = f*h2*d
    ta(:,:,sT) = merge(s32, -h2, mult == 1)*e
    tb(:,:,sT) = merge(s32,  h2, mult == 1)*e
    ta(:,:,sU) = e
    tb(:,:,sU) = e
    if (mult == 1) then
       tfp(2,sG) = sqrt2
       tfp(3,sD) = sqrt2
       tfp(1,sS) = sqrt2
    else
       tfp(1,sT) = sqrt2
    endif

  end subroutine cv_embedding

!######################################################################
! cv_patterns: D_xy(b,j), stored as D(b,j,x+2(y-1)), of the sets y; cA:
! the part of the set T that goes to the slots A(b,j) (singlets)
!######################################################################
  pure subroutine cv_patterns(mult, nvirb, nC, y, D, cA)

    integer(is), intent(in) :: mult, nvirb, nC
    real(dp), intent(in)    :: y(nvirb,nC,nset_cv)
    real(dp), intent(out)   :: D(nvirb-2,nC,4), cA
    real(dp)                :: k

    k  = merge(-sqrt(1.0_dp/3.0_dp), 1.0_dp, mult == 1)
    cA = merge( sqrt(2.0_dp/3.0_dp), 0.0_dp, mult == 1)
    D(:,:,1) = -y(3:nvirb,:,sG)
    D(:,:,2) = h2*(y(3:nvirb,:,sS) + k*y(3:nvirb,:,sT))
    D(:,:,3) = h2*(y(3:nvirb,:,sS) - k*y(3:nvirb,:,sT))
    D(:,:,4) = y(3:nvirb,:,sD)

  end subroutine cv_patterns

!######################################################################
! cv_rotate: the sets for rotated orbitals, C' = C Uc, V' = V Uv and
! O' = O Uo: y_m <- Uv^T y_m Uc; G, D, S form the symmetric matrix
! [-G, S/sqrt2; S/sqrt2, D] <- Uo^T [..] Uo, T is multiplied by det Uo
!######################################################################
  subroutine cv_rotate(nvirb, nC, Uc, Uo, Uv, y)

    integer(is), intent(in) :: nvirb, nC
    real(dp), intent(in)    :: Uc(nC,nC), Uo(2,2), Uv(nvirb-2,nvirb-2)
    real(dp), intent(inout) :: y(nvirb,nC,nset_cv)
    real(dp), allocatable   :: w(:,:), z(:,:,:)
    real(dp)                :: r(3,3), sq
    integer(is)             :: m, nV

    nV = nvirb - 2
    if (nC == 0 .or. nV == 0) return
    allocate(w(nV,nC), z(nV,nC,nset_cv))
    do m = 1, nset_cv
       call dgemm('T','N', nV, nC, nV, 1.0_dp, Uv, nV, y(3,1,m), nvirb, 0.0_dp, w, nV)
       call dgemm('N','N', nV, nC, nC, 1.0_dp, w, nV, Uc, nC, 0.0_dp, z(1,1,m), nV)
    enddo
    ! (G, D, S)' = r (G, D, S)
    sq = sqrt2
    r(1,:) = (/  Uo(1,1)**2, -Uo(2,1)**2, -sq*Uo(1,1)*Uo(2,1) /)
    r(2,:) = (/ -Uo(1,2)**2,  Uo(2,2)**2,  sq*Uo(1,2)*Uo(2,2) /)
    r(3,:) = (/ -sq*Uo(1,1)*Uo(1,2), sq*Uo(2,1)*Uo(2,2), Uo(1,1)*Uo(2,2) + Uo(2,1)*Uo(1,2) /)
    do m = 1, 3
       y(3:nvirb,:,m) = r(m,1)*z(:,:,1) + r(m,2)*z(:,:,2) + r(m,3)*z(:,:,3)
    enddo
    y(3:nvirb,:,sT) = (Uo(1,1)*Uo(2,2) - Uo(1,2)*Uo(2,1))*z(:,:,sT)
    deallocate(w, z)

  end subroutine cv_rotate

end module mrsf_cvsets
