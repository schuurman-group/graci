!**********************************************************************
! mrsf_sblocks: the three-index integrals B^Q_pq in symmetry blocks
! (Abelian point group, orbitals that belong to one irrep each) and
! their Coulomb-type products
!
! The auxiliary functions Q are ordered irrep by irrep (G = 1..nir) and
! B^Q_pq is non-zero for irr(p) x irr(q) = G only. Irreps are numbered
! such that g x h = ieor(g-1,h-1) + 1. Within an irrep the holes and the
! particles keep the order of the local lists (C, O1, O2 and O1, O2, V).
! For every G there are three arrays (rows, nqi(G)), the rows running
! over the blocks one after the other:
!   bhh(G)  hole-hole          block h : (holes of h x G, holes of h)
!   bph(G)  particle-hole      block h : (particles of h x G, holes of h)
!   bpp(G)  particle-particle  block h : (particles of g = h x G, particles
!           of h), g >= h only; full squares for g = h
! They take the place of Bvv, Boo, Bcv (and Bhp, BooQ of the gradient);
! the small arrays Dall, Bco and Bvo are filled as usual.
!
! A particle-hole matrix Z(a,i) decouples in the products with B into
! independent parts of the symmetry S = irr(a) x irr(i). phset_t holds a
! batch of matrices in these parts: for every S the vectors with a
! non-zero element there. Nothing else is assumed about the vectors, so
! the products are exact for vectors that mix irreps as well.
!**********************************************************************
module mrsf_sblocks

  use mrsf_constants
  use mrsf_global
  use mrsf_io
#ifdef USE_MKL
  use iso_c_binding, only: c_int
#endif

  implicit none

  type sarr_t
     real(dp), allocatable :: B(:,:)
  end type sarr_t

  ! batch of particle-hole matrices; the part S of the vectors vl(1:nv(S),S)
  ! is stored for the holes of the irrep h (particles of h x S) as
  ! z(zpos(s,S,h)+1:), a matrix (particles, vector, hole)
  type phset_t
     integer(is)              :: nvec = 0
     integer(is)              :: nv(8) = 0, base(8) = 0, ntot = 0
     integer(is), allocatable :: vl(:,:)
     real(dp), allocatable    :: z(:)
  end type phset_t

  logical                  :: sb_ready = .false.   ! the loaded integrals are in this form
  integer(is)              :: nir = 0
  integer(is)              :: nhi(8) = 0, npi(8) = 0, h0(8) = 0, p0(8) = 0
  integer(is), allocatable :: hs(:), ps(:)         ! irrep-sorted position -> local hole / particle
  integer(is), allocatable :: hirr(:), pirr(:)     ! irreps of the local holes / particles
  integer(is), allocatable :: hpos(:), ppos(:)     ! their positions within the irrep
  integer(is)              :: nqi(8) = 0, q0(8) = 0
  integer(is), allocatable :: qirr(:)              ! irrep of an auxiliary function
  integer(is)              :: nhh(8) = 0, nph(8) = 0, npp(8) = 0
  integer(is)              :: ohh(8,8) = -1, oph(8,8) = -1, opp(8,8) = -1    ! (h,G)
  type(sarr_t)             :: bhh(8), bph(8), bpp(8)

#ifdef USE_MKL
  interface
     function mkl_threads_local(n) bind(c, name='MKL_Set_Num_Threads_Local') result(prev)
       import :: c_int
       integer(c_int), value :: n
       integer(c_int)        :: prev
     end function mkl_threads_local
  end interface
#endif

contains

!######################################################################
! smul: product of two irreps
!######################################################################
  pure function smul(g, h) result(k)
    integer(is), intent(in) :: g, h
    integer(is)             :: k
    k = ieor(g-1, h-1) + 1
  end function smul

!######################################################################
! blas_sequential / blas_restore: sequential MKL inside OpenMP regions
!######################################################################
  subroutine blas_sequential()
#ifdef USE_MKL
    integer(c_int) :: prev
    prev = mkl_threads_local(1_c_int)
#endif
  end subroutine blas_sequential

  subroutine blas_restore()
#ifdef USE_MKL
    integer(c_int) :: prev
    prev = mkl_threads_local(0_c_int)
#endif
  end subroutine blas_restore

!######################################################################
! sb_bytes: memory of the store (GB)
!######################################################################
  function sb_gb() result(gb)
    real(dp)    :: gb
    integer(is) :: G
    gb = 0.0_dp
    do G = 1, nir
       gb = gb + real(nhh(G) + nph(G) + npp(G), dp)*real(nqi(G), dp)
    enddo
    gb = 8.0e-9_dp*gb
  end function sb_gb

  subroutine sb_free()

    integer(is) :: G

    do G = 1, 8
       if (allocated(bhh(G)%B)) deallocate(bhh(G)%B)
       if (allocated(bph(G)%B)) deallocate(bph(G)%B)
       if (allocated(bpp(G)%B)) deallocate(bpp(G)%B)
    enddo
    if (allocated(hs)) deallocate(hs, ps, hirr, pirr, hpos, ppos)
    if (allocated(qirr)) deallocate(qirr)
    sb_ready = .false.
    nir = 0

  end subroutine sb_free

!######################################################################
! sb_layout: orbitals by irrep and the layout of the blocks for the
! orbital classes of the current session; irr(nmo) = 1..nir1
!######################################################################
  subroutine sb_layout(nir1, irr, nq)

    integer(is), intent(in) :: nir1, irr(nmo), nq(8)
    integer(is)             :: g, h, GG, i, a, k

    nir = nir1
    allocate(hs(nocca), hirr(nocca), hpos(nocca), ps(nvirb), pirr(nvirb), ppos(nvirb))
    do i = 1, nocca
       hirr(i) = irr(Hmap(i))
    enddo
    do a = 1, nvirb
       pirr(a) = irr(Pmap(a))
    enddo
    k = 0
    nhi = 0; h0 = 0
    do g = 1, nir
       h0(g) = k
       do i = 1, nocca
          if (hirr(i) /= g) cycle
          k = k + 1
          hs(k) = i
          hpos(i) = k - h0(g)
       enddo
       nhi(g) = k - h0(g)
    enddo
    k = 0
    npi = 0; p0 = 0
    do g = 1, nir
       p0(g) = k
       do a = 1, nvirb
          if (pirr(a) /= g) cycle
          k = k + 1
          ps(k) = a
          ppos(a) = k - p0(g)
       enddo
       npi(g) = k - p0(g)
    enddo

    nqi = 0; q0 = 0
    nqi(1:nir) = nq(1:nir)
    do g = 2, nir
       q0(g) = q0(g-1) + nqi(g-1)
    enddo
    naux = sum(nqi)
    allocate(qirr(naux))
    do g = 1, nir
       qirr(q0(g)+1:q0(g)+nqi(g)) = g
    enddo

    nhh = 0; nph = 0; npp = 0
    ohh = -1; oph = -1; opp = -1
    do GG = 1, nir
       do h = 1, nir
          g = smul(h, GG)
          ohh(h,GG) = nhh(GG)
          nhh(GG) = nhh(GG) + nhi(g)*nhi(h)
          oph(h,GG) = nph(GG)
          nph(GG) = nph(GG) + npi(g)*nhi(h)
          if (g >= h) then
             opp(h,GG) = npp(GG)
             npp(GG) = npp(GG) + npi(g)*npi(h)
          endif
       enddo
    enddo

  end subroutine sb_layout

!######################################################################
! sb_load: fill the store from the MO tensor of libscf: for every G an
! array (np(G), nq(G)), one after the other in M; the block (g,h), g >= h,
! g x h = G, starts at off(g,h,G) and is (nm(g), nm(h)), the orbitals of
! an irrep in ascending order
!######################################################################
  subroutine sb_load(nir1, irr, nm, np, nq, off, M)

    integer(is), intent(in) :: nir1, irr(nmo), nm(8), np(8), nq(8), off(8,8,8)
    real(dp), intent(in)    :: M(*)

    integer(is), allocatable :: loc(:), ph(:), pp(:)
    integer(is) :: cnt(8), g, h, GG, k, l, q, o, ngr
    integer(ib) :: m0(8), c

    call sb_free()
    call sb_layout(nir1, irr, nq)

    ! position of an orbital within its irrep in M
    allocate(loc(nmo), ph(nocca), pp(nvirb))
    cnt = 0
    do k = 1, nmo
       cnt(irr(k)) = cnt(irr(k)) + 1
       loc(k) = cnt(irr(k))
    enddo
    do k = 1, nocca
       ph(k) = loc(Hmap(hs(k)))
    enddo
    do k = 1, nvirb
       pp(k) = loc(Pmap(ps(k)))
    enddo
    m0 = 0
    do GG = 2, nir
       m0(GG) = m0(GG-1) + int(np(GG-1),ib)*int(nq(GG-1),ib)
    enddo

    do GG = 1, nir
       allocate(bhh(GG)%B(max(nhh(GG),1),max(nqi(GG),1)), bph(GG)%B(max(nph(GG),1),max(nqi(GG),1)), &
            bpp(GG)%B(max(npp(GG),1),max(nqi(GG),1)))
    enddo

    !$omp parallel do private(l, GG, q, c, h, g, ngr, k, o) schedule(dynamic,4)
    do l = 1, naux
       GG = qirr(l)
       q = l - q0(GG)
       c = m0(GG) + int(q-1,ib)*int(np(GG),ib)
       do h = 1, nir
          g = smul(h, GG)
          ! hole-hole: (g,h) from the stored block or its transpose
          do k = 1, nhi(h)
             o = ohh(h,GG) + (k-1)*nhi(g)
             if (g >= h) then
                bhh(GG)%B(o+1:o+nhi(g),q) = M(c + off(g,h,GG) + (ph(h0(h)+k)-1)*nm(g) + ph(h0(g)+1:h0(g)+nhi(g)))
             else
                bhh(GG)%B(o+1:o+nhi(g),q) = M(c + off(h,g,GG) + (ph(h0(g)+1:h0(g)+nhi(g))-1)*nm(h) + ph(h0(h)+k))
             endif
             o = oph(h,GG) + (k-1)*npi(g)
             if (g >= h) then
                bph(GG)%B(o+1:o+npi(g),q) = M(c + off(g,h,GG) + (ph(h0(h)+k)-1)*nm(g) + pp(p0(g)+1:p0(g)+npi(g)))
             else
                bph(GG)%B(o+1:o+npi(g),q) = M(c + off(h,g,GG) + (pp(p0(g)+1:p0(g)+npi(g))-1)*nm(h) + ph(h0(h)+k))
             endif
          enddo
          if (g < h) cycle
          do k = 1, npi(h)
             o = opp(h,GG) + (k-1)*npi(g)
             bpp(GG)%B(o+1:o+npi(g),q) = M(c + off(g,h,GG) + (pp(p0(h)+k)-1)*nm(g) + pp(p0(g)+1:p0(g)+npi(g)))
          enddo
       enddo
    enddo
    !$omp end parallel do
    deallocate(loc, ph, pp)

    call sb_small_arrays()
    sb_ready = .true.

  end subroutine sb_load

!######################################################################
! sb_small_arrays: Dall(naux,nmo), Bco(naux,nC,2), Bvo(naux,nV,2)
!######################################################################
  subroutine sb_small_arrays()

    integer(is) :: i, a, x

    allocate(Dall(naux,nmo), Bco(naux,max(nC,1),2), Bvo(naux,max(nV,1),2))
    Bco = 0.0_dp; Bvo = 0.0_dp
    do i = 1, nocca
       call sb_hh(i, i, Dall(1,Hmap(i)))
    enddo
    !$omp parallel do private(a) schedule(static)
    do a = 3, nvirb
       call sb_pp_diag(a, Dall(1,Pmap(a)))
    enddo
    !$omp end parallel do
    do x = 1, 2
       do i = 1, nC
          call sb_hh(i, nC+x, Bco(1,i,x))
       enddo
       do a = 3, nvirb
          call sb_ph(a, nC+x, Bvo(1,a-2,x))
       enddo
    enddo

  end subroutine sb_small_arrays

!######################################################################
! sb_hh, sb_ph, sb_pp_diag: B^Q of one pair of local orbitals for all Q
!######################################################################
  subroutine sb_hh(i, j, v)
    integer(is), intent(in) :: i, j
    real(dp), intent(out)   :: v(naux)
    integer(is)             :: G
    G = smul(hirr(i), hirr(j))
    v = 0.0_dp
    v(q0(G)+1:q0(G)+nqi(G)) = bhh(G)%B(ohh(hirr(j),G) + hpos(i) + (hpos(j)-1)*nhi(hirr(i)), 1:nqi(G))
  end subroutine sb_hh

  subroutine sb_ph(a, i, v)
    integer(is), intent(in) :: a, i
    real(dp), intent(out)   :: v(naux)
    integer(is)             :: G
    G = smul(pirr(a), hirr(i))
    v = 0.0_dp
    v(q0(G)+1:q0(G)+nqi(G)) = bph(G)%B(oph(hirr(i),G) + ppos(a) + (hpos(i)-1)*npi(pirr(a)), 1:nqi(G))
  end subroutine sb_ph

  subroutine sb_pp_diag(a, v)
    integer(is), intent(in) :: a
    real(dp), intent(out)   :: v(naux)
    v = 0.0_dp
    v(q0(1)+1:q0(1)+nqi(1)) = bpp(1)%B(opp(pirr(a),1) + ppos(a) + (ppos(a)-1)*npi(pirr(a)), 1:nqi(1))
  end subroutine sb_pp_diag

!######################################################################
! zpos: start of the block of the holes of irrep h in the part S
!######################################################################
  pure function zpos(s, Sy, h) result(o)
    type(phset_t), intent(in) :: s
    integer(is), intent(in)   :: Sy, h
    integer(is)               :: o
    o = s%base(Sy) + s%nv(Sy)*oph(h,Sy)
  end function zpos

!######################################################################
! ph_alloc: storage for the vectors given by nv, vl
!######################################################################
  subroutine ph_alloc(s)
    type(phset_t), intent(inout) :: s
    integer(is)                  :: Sy
    s%ntot = 0
    s%base = 0
    do Sy = 1, nir
       s%base(Sy) = s%ntot
       s%ntot = s%ntot + s%nv(Sy)*nph(Sy)
    enddo
    if (allocated(s%z)) deallocate(s%z)
    allocate(s%z(max(s%ntot,1)))
  end subroutine ph_alloc

!######################################################################
! ph_like: r = zero vectors with the parts of s
!######################################################################
  subroutine ph_like(s, r)
    type(phset_t), intent(in)    :: s
    type(phset_t), intent(inout) :: r
    r%nvec = s%nvec
    r%nv = s%nv
    if (allocated(r%vl)) deallocate(r%vl)
    allocate(r%vl, source=s%vl)
    call ph_alloc(r)
    r%z = 0.0_dp
  end subroutine ph_like

!######################################################################
! ph_pack: the matrices Z(nvirb,nh,v), v = 1..nvec, leading dimensions
! (nvirb,ldh); nh = nocca, or nC for matrices without the SOMO columns
!######################################################################
  subroutine ph_pack(nvec, nh, ldh, Z, s)

    integer(is), intent(in)      :: nvec, nh, ldh
    real(dp), intent(in)         :: Z(nvirb,ldh,nvec)
    type(phset_t), intent(inout) :: s

    integer(is) :: v, i, a, g, h, Sy, k, j, n, o
    logical     :: act(8,nvec)

    act = .false.
    !$omp parallel do private(v, i, a) schedule(static) if (nvec*nh*nvirb > 50000)
    do v = 1, nvec
       do i = 1, nh
          do a = 1, nvirb
             if (Z(a,i,v) /= 0.0_dp) act(smul(pirr(a),hirr(i)),v) = .true.
          enddo
       enddo
    enddo
    !$omp end parallel do
    s%nvec = nvec
    s%nv = 0
    if (allocated(s%vl)) deallocate(s%vl)
    allocate(s%vl(max(nvec,1),8))
    s%vl = 0
    do Sy = 1, nir
       do v = 1, nvec
          if (.not. act(Sy,v)) cycle
          s%nv(Sy) = s%nv(Sy) + 1
          s%vl(s%nv(Sy),Sy) = v
       enddo
    enddo
    call ph_alloc(s)

    do Sy = 1, nir
       n = s%nv(Sy)
       if (n == 0) cycle
       !$omp parallel do private(h, g, j, i, k, v, o) schedule(static) if (n*nph(Sy) > 50000)
       do h = 1, nir
          g = smul(h, Sy)
          if (npi(g) == 0) cycle
          do j = 1, nhi(h)
             i = hs(h0(h)+j)
             do k = 1, n
                o = zpos(s,Sy,h) + ((j-1)*n + k-1)*npi(g)
                if (i <= nh) then
                   v = s%vl(k,Sy)
                   s%z(o+1:o+npi(g)) = Z(ps(p0(g)+1:p0(g)+npi(g)),i,v)
                else
                   s%z(o+1:o+npi(g)) = 0.0_dp
                endif
             enddo
          enddo
       enddo
       !$omp end parallel do
    enddo

  end subroutine ph_pack

!######################################################################
! ph_add: Z(:,1:nh,v) += fac * s; ph_add_t: the same for the transposed
! matrices Z(i,a,v), dimensions (nocca,nvirb)
!######################################################################
  subroutine ph_add(s, fac, nh, ldh, Z)

    type(phset_t), intent(in) :: s
    real(dp), intent(in)      :: fac
    integer(is), intent(in)   :: nh, ldh
    real(dp), intent(inout)   :: Z(nvirb,ldh,*)

    integer(is) :: Sy, h, g, j, i, k, v, o, a, n

    !$omp parallel do private(Sy, h, g, j, i, k, v, o, a, n) schedule(dynamic,1) collapse(2) if (s%ntot > 50000)
    do Sy = 1, nir
       do h = 1, nir
          n = s%nv(Sy)
          g = smul(h, Sy)
          do j = 1, nhi(h)
             i = hs(h0(h)+j)
             if (i > nh) cycle
             do k = 1, n
                v = s%vl(k,Sy)
                o = zpos(s,Sy,h) + ((j-1)*n + k-1)*npi(g)
                do a = 1, npi(g)
                   Z(ps(p0(g)+a),i,v) = Z(ps(p0(g)+a),i,v) + fac*s%z(o+a)
                enddo
             enddo
          enddo
       enddo
    enddo
    !$omp end parallel do

  end subroutine ph_add

  subroutine ph_add_t(s, fac, Z)

    type(phset_t), intent(in) :: s
    real(dp), intent(in)      :: fac
    real(dp), intent(inout)   :: Z(nocca,nvirb,*)

    integer(is) :: Sy, h, g, j, i, k, v, o, a, n

    !$omp parallel do private(Sy, h, g, j, i, k, v, o, a, n) schedule(dynamic,1) collapse(2) if (s%ntot > 50000)
    do Sy = 1, nir
       do h = 1, nir
          n = s%nv(Sy)
          g = smul(h, Sy)
          do k = 1, n
             v = s%vl(k,Sy)
             do a = 1, npi(g)
                o = zpos(s,Sy,h) + (k-1)*npi(g) + a
                do j = 1, nhi(h)
                   i = hs(h0(h)+j)
                   Z(i,ps(p0(g)+a),v) = Z(i,ps(p0(g)+a),v) + fac*s%z(o+(j-1)*n*npi(g))
                enddo
             enddo
          enddo
       enddo
    enddo
    !$omp end parallel do

  end subroutine ph_add_t

!######################################################################
! ph_swap: the part S as columns (nph(S), nv(S)) and back
!######################################################################
  subroutine ph_columns(s, Sy, c)
    type(phset_t), intent(in) :: s
    integer(is), intent(in)   :: Sy
    real(dp), intent(out)     :: c(nph(Sy),s%nv(Sy))
    integer(is)               :: h, g, j, k, o, r
    do k = 1, s%nv(Sy)
       do h = 1, nir
          g = smul(h, Sy)
          do j = 1, nhi(h)
             o = zpos(s,Sy,h) + ((j-1)*s%nv(Sy) + k-1)*npi(g)
             r = oph(h,Sy) + (j-1)*npi(g)
             c(r+1:r+npi(g),k) = s%z(o+1:o+npi(g))
          enddo
       enddo
    enddo
  end subroutine ph_columns

  subroutine ph_from_columns(s, Sy, c)
    type(phset_t), intent(inout) :: s
    integer(is), intent(in)      :: Sy
    real(dp), intent(in)         :: c(nph(Sy),s%nv(Sy))
    integer(is)                  :: h, g, j, k, o, r
    do k = 1, s%nv(Sy)
       do h = 1, nir
          g = smul(h, Sy)
          do j = 1, nhi(h)
             o = zpos(s,Sy,h) + ((j-1)*s%nv(Sy) + k-1)*npi(g)
             r = oph(h,Sy) + (j-1)*npi(g)
             s%z(o+1:o+npi(g)) = c(r+1:r+npi(g),k)
          enddo
       enddo
    enddo
  end subroutine ph_from_columns

!######################################################################
! sb_jq_ph: jq(Q,v) += fac sum_ai B^Q_ai Z(a,i,v)
!######################################################################
  subroutine sb_jq_ph(s, fac, jq)

    type(phset_t), intent(in) :: s
    real(dp), intent(in)      :: fac
    real(dp), intent(inout)   :: jq(naux,*)

    real(dp), allocatable :: c(:,:), w(:,:)
    integer(is)           :: G, k, n

    do G = 1, nir
       n = s%nv(G)
       if (n == 0 .or. nph(G) == 0 .or. nqi(G) == 0) cycle
       allocate(c(nph(G),n), w(nqi(G),n))
       call ph_columns(s, G, c)
       call dgemm('T','N', nqi(G), n, nph(G), fac, bph(G)%B, nph(G), c, nph(G), 0.0_dp, w, nqi(G))
       do k = 1, n
          jq(q0(G)+1:q0(G)+nqi(G),s%vl(k,G)) = jq(q0(G)+1:q0(G)+nqi(G),s%vl(k,G)) + w(:,k)
       enddo
       deallocate(c, w)
    enddo

  end subroutine sb_jq_ph

!######################################################################
! sb_active_jq: for the irrep G of the auxiliary functions the vectors
! with a non-zero element and their coefficients w(nqi(G), n)
!######################################################################
  subroutine sb_active_jq(nvec, jq, G, n, vl, w)

    integer(is), intent(in)            :: nvec, G
    real(dp), intent(in)               :: jq(naux,nvec)
    integer(is), intent(out)           :: n, vl(nvec)
    real(dp), allocatable, intent(out) :: w(:,:)
    integer(is)                        :: v, k

    n = 0
    vl = 0
    do v = 1, nvec
       if (any(jq(q0(G)+1:q0(G)+nqi(G),v) /= 0.0_dp)) then
          n = n + 1
          vl(n) = v
       endif
    enddo
    allocate(w(max(nqi(G),1),max(n,1)))
    do k = 1, n
       w(1:nqi(G),k) = jq(q0(G)+1:q0(G)+nqi(G),vl(k))
    enddo

  end subroutine sb_active_jq

!######################################################################
! sb_j_ph: s = the matrices J(a,i,v) = sum_Q B^Q_ai jq(Q,v)
!######################################################################
  subroutine sb_j_ph(nvec, jq, s)

    integer(is), intent(in)      :: nvec
    real(dp), intent(in)         :: jq(naux,nvec)
    type(phset_t), intent(inout) :: s

    type(sarr_t)          :: w(8)
    real(dp), allocatable :: c(:,:)
    integer(is)           :: G

    s%nvec = nvec
    s%nv = 0
    if (allocated(s%vl)) deallocate(s%vl)
    allocate(s%vl(max(nvec,1),8))
    s%vl = 0
    do G = 1, nir
       call sb_active_jq(nvec, jq, G, s%nv(G), s%vl(1,G), w(G)%B)
    enddo
    call ph_alloc(s)
    do G = 1, nir
       if (s%nv(G) == 0 .or. nph(G) == 0) cycle
       allocate(c(nph(G),s%nv(G)))
       call dgemm('N','N', nph(G), s%nv(G), nqi(G), 1.0_dp, bph(G)%B, nph(G), w(G)%B, nqi(G), 0.0_dp, c, nph(G))
       call ph_from_columns(s, G, c)
       deallocate(c)
    enddo

  end subroutine sb_j_ph

!######################################################################
! sb_jq_hh: jq(Q,v) += fac sum_ij B^Q_ij A(i,j,v)
!######################################################################
  subroutine sb_jq_hh(nvec, A, fac, jq)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: A(nocca,nocca,nvec), fac
    real(dp), intent(inout) :: jq(naux,nvec)

    real(dp), allocatable :: c(:)
    integer(is)           :: G, h, k, j, o, v

    do G = 1, nir
       if (nhh(G) == 0 .or. nqi(G) == 0) cycle
       allocate(c(nhh(G)))
       do v = 1, nvec
          do h = 1, nir
             k = smul(h, G)
             do j = 1, nhi(h)
                o = ohh(h,G) + (j-1)*nhi(k)
                c(o+1:o+nhi(k)) = A(hs(h0(k)+1:h0(k)+nhi(k)),hs(h0(h)+j),v)
             enddo
          enddo
          if (any(c /= 0.0_dp)) call dgemv('T', nhh(G), nqi(G), fac, bhh(G)%B, nhh(G), c, 1, 1.0_dp, jq(q0(G)+1,v), 1)
       enddo
       deallocate(c)
    enddo

  end subroutine sb_jq_hh

!######################################################################
! sb_j_hh, sb_j_pp: J(p,q,v) = sum_Q B^Q_pq jq(Q,v) for two holes / two
! particles (local order)
!######################################################################
  subroutine sb_j_hh(nvec, jq, J)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: jq(naux,nvec)
    real(dp), intent(out)   :: J(nocca,nocca,nvec)

    real(dp), allocatable :: c(:,:), w(:,:)
    integer(is)           :: G, h, k, l, o, n, i, vl(nvec)

    J = 0.0_dp
    do G = 1, nir
       if (nhh(G) == 0) cycle
       call sb_active_jq(nvec, jq, G, n, vl, w)
       if (n == 0) cycle
       allocate(c(nhh(G),n))
       call dgemm('N','N', nhh(G), n, nqi(G), 1.0_dp, bhh(G)%B, nhh(G), w, nqi(G), 0.0_dp, c, nhh(G))
       do i = 1, n
          do h = 1, nir
             k = smul(h, G)
             do l = 1, nhi(h)
                o = ohh(h,G) + (l-1)*nhi(k)
                J(hs(h0(k)+1:h0(k)+nhi(k)),hs(h0(h)+l),vl(i)) = c(o+1:o+nhi(k),i)
             enddo
          enddo
       enddo
       deallocate(c)
    enddo

  end subroutine sb_j_hh

  subroutine sb_j_pp(nvec, jq, J)

    integer(is), intent(in) :: nvec
    real(dp), intent(in)    :: jq(naux,nvec)
    real(dp), intent(out)   :: J(nvirb,nvirb,nvec)

    real(dp), allocatable :: c(:,:), w(:,:)
    integer(is)           :: G, h, k, l, a, o, n, i, vl(nvec)

    !$omp parallel do collapse(2) private(i, l) schedule(static)
    do i = 1, nvec
       do l = 1, nvirb
          J(:,l,i) = 0.0_dp
       enddo
    enddo
    !$omp end parallel do
    do G = 1, nir
       if (npp(G) == 0) cycle
       call sb_active_jq(nvec, jq, G, n, vl, w)
       if (n == 0) cycle
       allocate(c(npp(G),n))
       call dgemm('N','N', npp(G), n, nqi(G), 1.0_dp, bpp(G)%B, npp(G), w, nqi(G), 0.0_dp, c, npp(G))
       do i = 1, n
          do h = 1, nir
             k = smul(h, G)
             if (k < h) cycle
             do l = 1, npi(h)
                o = opp(h,G) + (l-1)*npi(k)
                do a = 1, npi(k)
                   J(ps(p0(k)+a),ps(p0(h)+l),vl(i)) = c(o+a,i)
                   if (k /= h) J(ps(p0(h)+l),ps(p0(k)+a),vl(i)) = c(o+a,i)
                enddo
             enddo
          enddo
       enddo
       deallocate(c)
    enddo

  end subroutine sb_j_pp

end module mrsf_sblocks
