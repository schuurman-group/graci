!**********************************************************************
! mrsf_ovlexact: exact overlaps <Psi_I|Psi'_J> between the states of two
! geometries (MRSF-TDDFT and CV-MRSF-TDDFT)
!
! States (see mrsf_cvsets), orbitals in the order C, O1, O2, V:
!   Psi = (phi + p F phi)/sqrt2, F: exchange of the alpha and beta strings
!   phi = sum A(a,i) |i)|a) + sum_xy D_xy(b,j) |j->b,x)|y)
!   |i) = a_i |H>, |H> = |C O1 O2>, |a) = a+_a a_2 a_1 |H>, |y) = |a = O_y),
!   |j->b,x) = s_x a+_b a_j a_xb |H>   (xb: the other SOMO, s_1 = -1, s_2 = 1)
!   <Psi|Psi'> = <phi|phi'> + p <phi|F phi'>
! A(a,i) are the expanded amplitudes, divided by sqrt2 in the O x O slots.
!
! With M = Cb^T Sao Ck all overlaps of two strings follow from the hole
! block M(H,H') by Wick's theorem, with <H|H'> = det M(H,H') and
!   W = M(H,H')^-1 (ket hole, bra hole),  Qt = M(V,H') W,  Pt = W M(H,V'),
!   St = M(V,V') - Qt M(H,V')
! e.g. (i|i') = det W(i',i),
!      (a|a') = det { |W_OO| St(a,a') + Qt(a,O) adj(W_OO) Pt(O,a') }.
! No other block of M is inverted: a core orbital of one geometry may be
! a SOMO of the other.
!
! Every overlap is a polynomial of degree two in each singular value s of
! M(H,H') (one factor from each spin). A value s < smin is replaced by
! three nodes of order one and the result interpolated, which is exact;
! singular hole blocks (the SOMOs of the two geometries span different
! spaces) need no other treatment. At most two holes per string on each
! side: with more than four vanishing singular values all overlaps
! vanish; the fifth and higher ones are only kept above sfloor.
!**********************************************************************
module mrsf_ovlexact

  use mrsf_constants
  use mrsf_cvsets
  use mrsf_density_mod, only: expand_one

  implicit none
  private

  public :: overlap_exact

  real(dp), parameter    :: smin = 0.05_dp
  real(dp), parameter    :: sfloor = 1.0e-4_dp
  integer(is), parameter :: maxsmall = 4
  real(dp), parameter    :: node(3) = (/ -1.0_dp, 0.5_dp, 1.0_dp /)

  ! the blocks for one set of singular values, seen from one side; the
  ! other side: the transposed quantities (see swap)
  type wick_t
     real(dp), allocatable :: W(:,:)           ! (ket hole, bra hole)
     real(dp), allocatable :: Qt(:,:)          ! (bra particle, bra hole)
     real(dp), allocatable :: Pt(:,:)          ! (ket hole, ket particle)
     real(dp), allocatable :: St(:,:)          ! (bra particle, ket particle)
  end type wick_t

  ! contractions of the matrices D(:,:,q,n), q = x + 2(y-1), of one side
  ! with the blocks (here for the ket side)
  type dside_t
     real(dp), allocatable :: s(:,:)           ! (q,n)      sum_jb Pt(j,b) D(b,j)
     real(dp), allocatable :: g(:,:,:,:)       ! (j,y,q,n)  sum_b Pt(O_y,b) D(b,j)
     real(dp), allocatable :: v(:,:,:,:)       ! (b,z,q,n)  sum_j D(b,j) W(j,O_z)
     real(dp), allocatable :: t(:,:,:,:)       ! (y,z,q,n)  sum_b Pt(O_y,b) v(b,z)
  end type dside_t

contains

!######################################################################
! overlap_exact: S(nb,nk); M(nmo,nmo): MO overlaps (bra, ket); hb/pb,
! hk/pk: hole [C,O1,O2] and particle [O1,O2,V] MOs; the vectors have
! nocca or nocca + 4 nC columns. ierr = 4: SVD failure
!######################################################################
  subroutine overlap_exact(nmo, nC, nocca, nvirb, hb, pb, hk, pk, mult, nb, nk, ncolb, ncolk, M, xb, xk, S, ierr)

    integer(is), intent(in)    :: nmo, nC, nocca, nvirb, mult, nb, nk, ncolb, ncolk
    integer(is), intent(in)    :: hb(nocca), pb(nvirb), hk(nocca), pk(nvirb)
    real(dp), intent(in)       :: M(nmo,nmo), xb(nvirb*ncolb,nb), xk(nvirb*ncolk,nk)
    real(dp), intent(out)      :: S(nb,nk)
    integer(is), intent(inout) :: ierr

    real(dp), allocatable :: Ab(:,:,:), Ak(:,:,:), Db(:,:,:,:), Dk(:,:,:,:)
    real(dp), allocatable :: H(:,:), MVH(:,:), MHV(:,:), MVV(:,:), U(:,:), VT(:,:), sv(:), sm(:), work(:)
    real(dp)              :: p, fac, sgn
    integer(is)           :: nV, a, i, j, l, k, n, ns, nn, lwork, info, isml(maxsmall), id(maxsmall)
    logical               :: cvb, cvk

    nV  = nvirb - 2
    p   = merge(1.0_dp, -1.0_dp, mult == 1)
    cvb = ncolb > nocca .and. nV > 0
    cvk = ncolk > nocca .and. nV > 0
    S   = 0.0_dp

    ! amplitudes
    allocate(Ab(nvirb,nocca,nb), Ak(nvirb,nocca,nk))
    allocate(Db(nV,nC,4,merge(nb,0_is,cvb)), Dk(nV,nC,4,merge(nk,0_is,cvk)))
    do n = 1, nb
       call slots(mult, nC, nocca, nvirb, ncolb, cvb, xb(1,n), Ab(1,1,n))
       if (cvb) call patterns(mult, nC, nocca, nvirb, xb(1,n), Ab(1,1,n), Db(1,1,1,n))
    enddo
    do n = 1, nk
       call slots(mult, nC, nocca, nvirb, ncolk, cvk, xk(1,n), Ak(1,1,n))
       if (cvk) call patterns(mult, nC, nocca, nvirb, xk(1,n), Ak(1,1,n), Dk(1,1,1,n))
    enddo

    ! blocks of M
    allocate(H(nocca,nocca), MVH(nV,nocca), MHV(nocca,nV), MVV(nV,nV))
    do j = 1, nocca
       do i = 1, nocca
          H(i,j) = M(hb(i),hk(j))
       enddo
       do a = 1, nV
          MVH(a,j) = M(pb(2+a),hk(j))
       enddo
    enddo
    do a = 1, nV
       do i = 1, nocca
          MHV(i,a) = M(hb(i),pk(2+a))
       enddo
       do i = 1, nV
          MVV(i,a) = M(pb(2+i),pk(2+a))
       enddo
    enddo

    ! singular values of the hole block, in descending order
    lwork = 10*nocca*nocca + 64*nocca
    allocate(U(nocca,nocca), VT(nocca,nocca), sv(nocca), sm(nocca), work(lwork))
    call dgesvd('A', 'A', nocca, nocca, H, nocca, sv, U, nocca, VT, nocca, work, lwork, info)
    if (info /= 0) then
       ierr = 4
       return
    endif
    ! det M(H,H') enters twice (both spins), so its sign does not matter. The
    ! sign of the states: strings of the reference in ascending MO order
    sgn = parity(nocca, hb)*parity(nC, hb)*parity(nocca, hk)*parity(nC, hk)
    ns = 0
    do i = nocca, 1, -1
       if (sv(i) >= smin .or. ns == maxsmall) exit
       ns = ns + 1
       isml(ns) = i
    enddo

    ! sum over the nodes
    nn = 3**ns
    do k = 0, nn-1
       sm  = max(sv, sfloor)
       fac = 1.0_dp
       l   = k
       do i = 1, ns
          id(i) = mod(l, 3_is) + 1
          l = l/3
          sm(isml(i)) = node(id(i))
          do j = 1, 3
             if (j /= id(i)) fac = fac*(sv(isml(i)) - node(j))/(node(id(i)) - node(j))
          enddo
       enddo
       call add_overlap(nC, nocca, nvirb, nb, nk, cvb, cvk, p, fac, U, sm, VT, MVH, MHV, MVV, Ab, Db, Ak, Dk, S)
    enddo
    S = sgn*S

  end subroutine overlap_exact

!######################################################################
! slots: A(a,i) without the C -> V sets
!######################################################################
  subroutine slots(mult, nC, nocca, nvirb, ncol1, cv, x, A)

    integer(is), intent(in) :: mult, nC, nocca, nvirb, ncol1
    logical, intent(in)     :: cv
    real(dp), intent(in)    :: x(nvirb,ncol1)
    real(dp), intent(out)   :: A(nvirb,nocca)

    call expand_one(nC, nvirb, nocca, mult, x, A)
    A(1:2,nC+1:nC+2) = isqrt2*A(1:2,nC+1:nC+2)
    ! singlets with sets: the C -> V slots are redundant
    if (cv .and. mult == 1) A(3:nvirb,1:nC) = 0.0_dp

  end subroutine slots

  subroutine patterns(mult, nC, nocca, nvirb, x, A, D)

    integer(is), intent(in) :: mult, nC, nocca, nvirb
    real(dp), intent(in)    :: x(nvirb,nocca+nset_cv*nC)
    real(dp), intent(inout) :: A(nvirb,nocca)
    real(dp), intent(out)   :: D(nvirb-2,nC,4)
    real(dp)                :: cA

    call cv_patterns(mult, nvirb, nC, x(1,nocca+1), D, cA)
    if (cA /= 0.0_dp) A(3:nvirb,1:nC) = A(3:nvirb,1:nC) + cA*x(3:nvirb,nocca+(sT-1)*nC+1:nocca+sT*nC)

  end subroutine patterns

!######################################################################
! add_overlap: S += fac <Psi|Psi'> (up to the sign of the reference) for
! the hole block U diag(sm) VT
!######################################################################
  subroutine add_overlap(nC, nocca, nvirb, nb, nk, cvb, cvk, p, fac, U, sm, VT, MVH, MHV, MVV, Ab, Db, Ak, Dk, S)

    integer(is), intent(in) :: nC, nocca, nvirb, nb, nk
    logical, intent(in)     :: cvb, cvk
    real(dp), intent(in)    :: p, fac, U(nocca,nocca), sm(nocca), VT(nocca,nocca)
    real(dp), intent(in)    :: MVH(nvirb-2,nocca), MHV(nocca,nvirb-2), MVV(nvirb-2,nvirb-2)
    real(dp), intent(in)    :: Ab(nvirb,nocca,nb), Ak(nvirb,nocca,nk)
    real(dp), intent(in), contiguous :: Db(:,:,:,:), Dk(:,:,:,:)
    real(dp), intent(inout) :: S(nb,nk)

    type(wick_t)          :: w, wt
    type(dside_t)         :: b, k
    real(dp), allocatable :: R(:,:), Rt(:,:), tmp(:,:)
    real(dp)              :: f
    integer(is)           :: nV, i

    nV = nvirb - 2
    allocate(w%W(nocca,nocca), w%Qt(nvirb,nocca), w%Pt(nocca,nvirb), w%St(nvirb,nvirb), tmp(nocca,nocca))
    allocate(R(nb,nk))

    ! W = V diag(1/s) U^T; the SOMOs are holes as well: unit rows in Qt and
    ! Pt, none in St
    do i = 1, nocca
       tmp(:,i) = U(:,i)/sm(i)
    enddo
    call dgemm('T','T', nocca, nocca, nocca, 1.0_dp, VT, nocca, tmp, nocca, 0.0_dp, w%W, nocca)
    w%Qt = 0.0_dp; w%Pt = 0.0_dp; w%St = 0.0_dp
    w%Qt(1,nC+1) = 1.0_dp; w%Qt(2,nC+2) = 1.0_dp
    w%Pt(nC+1,1) = 1.0_dp; w%Pt(nC+2,2) = 1.0_dp
    if (nV > 0) then
       call dgemm('N','N', nV, nocca, nocca, 1.0_dp, MVH, nV, w%W, nocca, 0.0_dp, w%Qt(3,1), nvirb)
       call dgemm('N','N', nocca, nV, nocca, 1.0_dp, w%W, nocca, MHV, nocca, 0.0_dp, w%Pt(1,3), nocca)
       w%St(3:nvirb,3:nvirb) = MVV
       call dgemm('N','N', nV, nV, nocca, -1.0_dp, w%Qt(3,1), nvirb, MHV, nocca, 1.0_dp, w%St(3,3), nvirb)
    endif

    call slot_slot(nC, nocca, nvirb, nb, nk, p, w, Ab, Ak, R)
    if (cvk) then
       call contract(nC, nV, nk, w, Dk, k)
       call slot_set(nC, nocca, nvirb, nb, nk, p, w, Ab, k, R)
    endif
    if (cvb) then
       ! the same with the sides exchanged
       call swap(w, wt)
       call contract(nC, nV, nb, wt, Db, b)
       allocate(Rt(nk,nb))
       Rt = 0.0_dp
       call slot_set(nC, nocca, nvirb, nk, nb, p, wt, Ak, b, Rt)
       R = R + transpose(Rt)
       if (cvk) call set_set(nC, nV, nb, nk, p, w, Db, b, Dk, k, R)
    endif

    f = fac*product(sm)**2
    S = S + f*R

  end subroutine add_overlap

  subroutine swap(w, wt)
    type(wick_t), intent(in)  :: w
    type(wick_t), intent(out) :: wt
    wt%W  = transpose(w%W)
    wt%Qt = transpose(w%Pt)
    wt%Pt = transpose(w%Qt)
    wt%St = transpose(w%St)
  end subroutine swap

!######################################################################
! slot_slot: the overlaps of the A parts
!   sum A(a,i) A'(a',i') { (i|i')(a|a') + p (i|a')(a|i') }
! (i|a') = W(1,i) Pt(2,a') - W(2,i) Pt(1,a'), (a|i') likewise with Qt: the
! second term needs only 2 x 2 matrices per state
!######################################################################
  subroutine slot_slot(nC, nocca, nvirb, nb, nk, p, w, Ab, Ak, R)

    integer(is), intent(in)  :: nC, nocca, nvirb, nb, nk
    real(dp), intent(in)     :: p, Ab(nvirb,nocca,nb), Ak(nvirb,nocca,nk)
    type(wick_t), intent(in) :: w
    real(dp), intent(out)    :: R(nb,nk)

    real(dp), allocatable :: Sb(:,:), Y(:,:,:), Z(:,:,:), QA(:,:), al(:,:,:), be(:,:,:)
    real(dp)              :: oo(2,2), adj(2,2)
    integer(is)           :: o1, n, m, nz

    o1 = nC + 1
    nz = nvirb*nocca
    allocate(Sb(nvirb,nvirb), Y(nvirb,nocca,nk), Z(nvirb,nocca,nb), QA(nvirb,2), al(2,2,nb), be(2,2,nk))

    ! (a|a')
    oo = w%W(o1:o1+1,o1:o1+1)
    adj = reshape((/ oo(2,2), -oo(2,1), -oo(1,2), oo(1,1) /), (/ 2, 2 /))
    Sb = (oo(1,1)*oo(2,2) - oo(1,2)*oo(2,1))*w%St
    call dgemm('N','N', nvirb, 2, 2, 1.0_dp, w%Qt(1,o1), nvirb, adj, 2, 0.0_dp, QA, nvirb)
    call dgemm('N','N', nvirb, nvirb, 2, 1.0_dp, QA, nvirb, w%Pt(o1,1), nocca, 1.0_dp, Sb, nvirb)

    call dgemm('N','N', nvirb, nocca*nk, nvirb, 1.0_dp, Sb, nvirb, Ak, nvirb, 0.0_dp, Y, nvirb)
    do n = 1, nb
       call dgemm('N','T', nvirb, nocca, nocca, 1.0_dp, Ab(1,1,n), nvirb, w%W, nocca, 0.0_dp, Z(1,1,n), nvirb)
       ! al(y,z) = sum W(O_y,i) A(a,i) Qt(a,O_z)
       call dgemm('T','N', 2, 2, nvirb, 1.0_dp, Z(1,o1,n), nvirb, w%Qt(1,o1), nvirb, 0.0_dp, al(1,1,n), 2)
    enddo
    call dgemm('T','N', nb, nk, nz, 1.0_dp, Z, nz, Y, nz, 0.0_dp, R, nb)
    do n = 1, nk
       ! be(y,z) = sum Pt(O_y,a') A'(a',i') W(i',O_z)
       call dgemm('N','N', nvirb, 2, nocca, 1.0_dp, Ak(1,1,n), nvirb, w%W(1,o1), nocca, 0.0_dp, QA, nvirb)
       call dgemm('N','N', 2, 2, nvirb, 1.0_dp, w%Pt(o1,1), nocca, QA, nvirb, 0.0_dp, be(1,1,n), 2)
    enddo
    do n = 1, nk
       do m = 1, nb
          R(m,n) = R(m,n) + p*(al(1,2,m)*be(2,1,n) - al(1,1,m)*be(2,2,n) - al(2,2,m)*be(1,1,n) + al(2,1,m)*be(1,2,n))
       enddo
    enddo

  end subroutine slot_slot

!######################################################################
! contract: the contractions of the D part of one side (type dside_t)
!######################################################################
  subroutine contract(nC, nV, n, w, D, c)

    integer(is), intent(in)    :: nC, nV, n
    type(wick_t), intent(in)   :: w
    real(dp), intent(in)       :: D(nV,nC,4,n)
    type(dside_t), intent(out) :: c
    real(dp), allocatable      :: Po(:,:), PtT(:,:)
    integer(is)                :: m, q, j

    allocate(c%s(4,n), c%g(nC,2,4,n), c%v(nV,2,4,n), c%t(2,2,4,n), Po(nV,2), PtT(nV,nC))
    Po  = transpose(w%Pt(nC+1:nC+2,3:nV+2))
    PtT = transpose(w%Pt(1:nC,3:nV+2))
    !$omp parallel do collapse(2) private(m, q, j) schedule(static)
    do m = 1, n
       do q = 1, 4
          c%s(q,m) = 0.0_dp
          do j = 1, nC
             c%s(q,m) = c%s(q,m) + dot_product(PtT(:,j), D(:,j,q,m))
          enddo
          call dgemm('T','N', nC, 2, nV, 1.0_dp, D(1,1,q,m), nV, Po, nV, 0.0_dp, c%g(1,1,q,m), nC)
          call dgemm('N','N', nV, 2, nC, 1.0_dp, D(1,1,q,m), nV, w%W(1,nC+1), nC+2, 0.0_dp, c%v(1,1,q,m), nV)
          call dgemm('T','N', 2, 2, nV, 1.0_dp, Po, nV, c%v(1,1,q,m), nV, 0.0_dp, c%t(1,1,q,m), 2)
       enddo
    enddo
    !$omp end parallel do

  end subroutine contract

!######################################################################
! slot_set: R += A part of the bra with the D part of the ket (c):
!   direct:    sum A(a,i) D_xy(b,j) (i|j->b,x)(a|y)
!   exchanged: p sum A(a,i) D_xy(b,j) (i|y)(a|j->b,x)
!######################################################################
  subroutine slot_set(nC, nocca, nvirb, nb, nk, p, w, A, c, R)

    integer(is), intent(in)   :: nC, nocca, nvirb, nb, nk
    real(dp), intent(in)      :: p, A(nvirb,nocca,nb)
    type(wick_t), intent(in)  :: w
    type(dside_t), intent(in) :: c
    real(dp), intent(inout)   :: R(nb,nk)

    real(dp), allocatable :: g1(:,:,:), g4(:,:,:), Sv(:,:,:,:), hA(:,:,:), AW(:,:,:)
    real(dp)              :: sg(2), h(nvirb)
    integer(is)           :: nV, o(2), x, y, xb, yb, q, n, m

    nV = nvirb - 2
    sg = (/ -1.0_dp, 1.0_dp /)
    o  = (/ nC+1, nC+2 /)
    allocate(g1(nocca,nk,2), g4(nvirb,nk,2), Sv(nvirb,2,4,nk), hA(nocca,nb,2), AW(nvirb,nb,2))
    call dgemm('N','N', nvirb, 8*nk, nV, 1.0_dp, w%St(1,3), nvirb, c%v, nV, 0.0_dp, Sv, nvirb)

    ! summed over the SOMO x of the excited string, for each y
    g1 = 0.0_dp; g4 = 0.0_dp
    do y = 1, 2
       do n = 1, nk
          do x = 1, 2
             xb = 3 - x
             q  = x + 2*(y-1)
             g1(:,n,y) = g1(:,n,y) + sg(x)*c%s(q,n)*w%W(o(xb),:)
             call dgemv('T', nC, nocca, -sg(x), w%W, nocca, c%g(1,xb,q,n), 1, 1.0_dp, g1(1,n,y), 1)
             g4(:,n,y) = g4(:,n,y) + sg(x)*( w%W(o(xb),o(1))*Sv(:,2,q,n) - w%W(o(xb),o(2))*Sv(:,1,q,n) &
                  + w%Qt(:,o(1))*(c%t(xb,2,q,n) - w%W(o(xb),o(2))*c%s(q,n)) &
                  + w%Qt(:,o(2))*(w%W(o(xb),o(1))*c%s(q,n) - c%t(xb,1,q,n)) )
          enddo
       enddo
    enddo

    do y = 1, 2
       yb = 3 - y
       h  = sg(y)*(w%Qt(:,o(2))*w%W(o(yb),o(1)) - w%Qt(:,o(1))*w%W(o(yb),o(2)))
       do m = 1, nb
          call dgemv('T', nvirb, nocca, 1.0_dp, A(1,1,m), nvirb, h, 1, 0.0_dp, hA(1,m,y), 1)
          call dgemv('N', nvirb, nocca, sg(y), A(1,1,m), nvirb, w%W(o(yb),1), nocca, 0.0_dp, AW(1,m,y), 1)
       enddo
    enddo
    call dgemm('T','N', nb, nk, nocca, 1.0_dp, hA(1,1,1), nocca, g1(1,1,1), nocca, 1.0_dp, R, nb)
    call dgemm('T','N', nb, nk, nocca, 1.0_dp, hA(1,1,2), nocca, g1(1,1,2), nocca, 1.0_dp, R, nb)
    call dgemm('T','N', nb, nk, nvirb, p, AW(1,1,1), nvirb, g4(1,1,1), nvirb, 1.0_dp, R, nb)
    call dgemm('T','N', nb, nk, nvirb, p, AW(1,1,2), nvirb, g4(1,1,2), nvirb, 1.0_dp, R, nb)

  end subroutine slot_set

!######################################################################
! set_set: R += the overlaps of the D parts, bra D_xx1, ket D_yy1:
!   sum D(b,j) D'(b',j') { (j->b,x|j'->b',y)(x1|y1) + p (j->b,x|y1)(x1|j'->b',y) }
!######################################################################
  subroutine set_set(nC, nV, nb, nk, p, w, Db, b, Dk, k, R)

    integer(is), intent(in)   :: nC, nV, nb, nk
    real(dp), intent(in)      :: p, Db(nV,nC,4,nb), Dk(nV,nC,4,nk)
    type(wick_t), intent(in)  :: w
    type(dside_t), intent(in) :: b, k
    real(dp), intent(inout)   :: R(nb,nk)

    real(dp), allocatable :: SD(:,:,:,:), SDW(:,:,:,:), Sv(:,:), gW(:,:)
    real(dp), allocatable :: core(:,:,:,:), uv(:,:,:,:,:,:), gg(:,:,:,:,:,:)
    real(dp)              :: oo(2,2), sg(2), ee, eu, ue, r1
    integer(is)           :: nocca, x, x1, y, y1, xb, x1b, yb, y1b, q, r2, m, n, nd

    nocca = nC + 2
    nd    = nV*nC
    sg    = (/ -1.0_dp, 1.0_dp /)
    oo    = w%W(nC+1:nC+2,nC+1:nC+2)
    allocate(SD(nV,nC,4,nb), SDW(nV,nC,4,nb), Sv(nV,8*nk), gW(nC,8*nk))
    allocate(core(4,nb,4,nk), uv(2,4,nb,2,4,nk), gg(2,4,nb,2,4,nk))

    ! sum D(b,j) St(b,b') W(j',j) D'(b',j')
    call dgemm('T','N', nV, nC*4*nb, nV, 1.0_dp, w%St(3,3), nV+2, Db, nV, 0.0_dp, SD, nV)
    !$omp parallel do collapse(2) private(m, q) schedule(static)
    do m = 1, nb
       do q = 1, 4
          call dgemm('N','T', nV, nC, nC, 1.0_dp, SD(1,1,q,m), nV, w%W, nocca, 0.0_dp, SDW(1,1,q,m), nV)
       enddo
    enddo
    !$omp end parallel do
    call dgemm('T','N', 4*nb, 4*nk, nd, 1.0_dp, SDW, nd, Dk, nd, 0.0_dp, core, 4*nb)
    ! uv(z,q,m; y,r,n): bra v(:,z) St ket v(:,y); gg: bra g(:,z) W^T ket g(:,y)
    call dgemm('N','N', nV, 8*nk, nV, 1.0_dp, w%St(3,3), nV+2, k%v, nV, 0.0_dp, Sv, nV)
    call dgemm('T','N', 8*nb, 8*nk, nV, 1.0_dp, b%v, nV, Sv, nV, 0.0_dp, uv, 8*nb)
    call dgemm('T','N', nC, 8*nk, nC, 1.0_dp, w%W, nocca, k%g, nC, 0.0_dp, gW, nC)
    call dgemm('T','N', 8*nb, 8*nk, nC, 1.0_dp, b%g, nC, gW, nC, 0.0_dp, gg, 8*nb)

    !$omp parallel do private(n, m, r1, y1, y1b, y, yb, r2, x1, x1b, x, xb, q, ee, eu, ue) schedule(static)
    do n = 1, nk
       do m = 1, nb
          r1 = 0.0_dp
          do y1 = 1, 2
             y1b = 3 - y1
             do y = 1, 2
                yb = 3 - y
                r2 = y + 2*(y1-1)
                do x1 = 1, 2
                   x1b = 3 - x1
                   do x = 1, 2
                      xb = 3 - x
                      q  = x + 2*(x1-1)
                      ee = oo(yb,xb)*(core(q,m,r2,n) + b%s(q,m)*k%s(r2,n)) - uv(yb,q,m,xb,r2,n) + gg(xb,q,m,yb,r2,n) &
                           - b%t(xb,yb,q,m)*k%s(r2,n) - b%s(q,m)*k%t(yb,xb,r2,n)
                      eu = b%s(q,m)*oo(y1b,xb) - b%t(xb,y1b,q,m)
                      ue = oo(yb,x1b)*k%s(r2,n) - k%t(yb,x1b,r2,n)
                      r1 = r1 + sg(x)*sg(x1)*sg(y)*sg(y1)*(oo(y1b,x1b)*ee + p*eu*ue)
                   enddo
                enddo
             enddo
          enddo
          R(m,n) = R(m,n) + r1
       enddo
    enddo
    !$omp end parallel do

  end subroutine set_set

!######################################################################
! parity: sign of the permutation that sorts a list of different integers
!######################################################################
  pure function parity(n, a) result(s)
    integer(is), intent(in) :: n, a(n)
    real(dp)                :: s
    integer(is)             :: i, j
    s = 1.0_dp
    do j = 2, n
       do i = 1, j-1
          if (a(i) > a(j)) s = -s
       enddo
    enddo
  end function parity

end module mrsf_ovlexact
