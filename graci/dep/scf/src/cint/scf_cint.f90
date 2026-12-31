!**********************************************************************
! scf_cint: derivative integrals from libcint (the build shipped with
! the installed PySCF), called shell by shell from Fortran.
!   - the AO and auxiliary shells in one set of libcint arrays (PySCF's
!     conc_env(mol, auxmol): AO atoms and shells first, then the aux
!     ones; 0-based pointers), copied here;
!   - (grad i j|P) int3c2e_ip1 with the optimizer built from the AO
!     shells only (as PySCF's _int3c_wrapper), (i j|P) int3c2e (its
!     optimizer is made by the caller that needs it: scf_df_sym),
!     (grad P|Q) int2c2e_ip1, (grad i|j) int1e_ipovlp, (grad i|T|j)
!     int1e_ipkin, (grad i|1/r_C|j) int1e_iprinv; spherical or Cartesian;
!   - second derivatives for the Hessian (cint_set_second, 9 components
!     in the order xx, xy, .., zz): (grad grad i j|P) int3c2e_ipip1,
!     (grad i grad j|P) int3c2e_ipvip1 (first index on i), (i j|grad
!     grad P) int3c2e_ipip2, (grad grad P|Q) int2c2e_ipip1 and the
!     one-electron int1e_ipipovlp, int1e_ipipkin, int1e_ipiprinv,
!     int1e_iprinvip;
!   - the atom of every shell, function offsets, AO blocks (consecutive
!     shells of one atom with at most ab_target functions) and aux tiles
!     (consecutive aux shells of one atom up to a given size).
! The integral routines write into the caller's array through `dims`
! (leading dimensions of the output, the block of a shell triple at the
! address passed); the workspace (cache) is thread-private, its size is
! queried with a NULL output. The arrays here are read-only during the
! kernels; a thread needing its own origin for 1/r_C copies cenv.
!**********************************************************************
module scf_cint

  use scf_constants
  use iso_c_binding

  implicit none

  abstract interface
     function cint_fn(out, dims, shls, atm, natm, bas, nbas, env, opt, cache) bind(c) result(nz)
       import :: c_int, c_double, c_ptr
       type(c_ptr), value    :: out, opt, cache
       integer(c_int)        :: dims(*), shls(*), atm(*), bas(*)
       integer(c_int), value :: natm, nbas
       real(c_double)        :: env(*)
       integer(c_int)        :: nz
     end function cint_fn
  end interface

  procedure(cint_fn), bind(c, name='int3c2e_ip1_sph')  :: int3c2e_ip1_sph
  procedure(cint_fn), bind(c, name='int3c2e_ip1_cart') :: int3c2e_ip1_cart
  procedure(cint_fn), bind(c, name='int3c2e_sph')      :: int3c2e_sph
  procedure(cint_fn), bind(c, name='int3c2e_cart')     :: int3c2e_cart
  procedure(cint_fn), bind(c, name='int2c2e_ip1_sph')  :: int2c2e_ip1_sph
  procedure(cint_fn), bind(c, name='int2c2e_ip1_cart') :: int2c2e_ip1_cart
  procedure(cint_fn), bind(c, name='int1e_ipovlp_sph') :: int1e_ipovlp_sph
  procedure(cint_fn), bind(c, name='int1e_ipovlp_cart'):: int1e_ipovlp_cart
  procedure(cint_fn), bind(c, name='int1e_ipkin_sph')  :: int1e_ipkin_sph
  procedure(cint_fn), bind(c, name='int1e_ipkin_cart') :: int1e_ipkin_cart
  procedure(cint_fn), bind(c, name='int1e_iprinv_sph') :: int1e_iprinv_sph
  procedure(cint_fn), bind(c, name='int1e_iprinv_cart'):: int1e_iprinv_cart
  procedure(cint_fn), bind(c, name='int3c2e_ipip1_sph') :: int3c2e_ipip1_sph
  procedure(cint_fn), bind(c, name='int3c2e_ipip1_cart') :: int3c2e_ipip1_cart
  procedure(cint_fn), bind(c, name='int3c2e_ipvip1_sph') :: int3c2e_ipvip1_sph
  procedure(cint_fn), bind(c, name='int3c2e_ipvip1_cart') :: int3c2e_ipvip1_cart
  procedure(cint_fn), bind(c, name='int3c2e_ipip2_sph') :: int3c2e_ipip2_sph
  procedure(cint_fn), bind(c, name='int3c2e_ipip2_cart') :: int3c2e_ipip2_cart
  procedure(cint_fn), bind(c, name='int2c2e_ipip1_sph') :: int2c2e_ipip1_sph
  procedure(cint_fn), bind(c, name='int2c2e_ipip1_cart') :: int2c2e_ipip1_cart
  procedure(cint_fn), bind(c, name='int1e_ipipovlp_sph') :: int1e_ipipovlp_sph
  procedure(cint_fn), bind(c, name='int1e_ipipovlp_cart') :: int1e_ipipovlp_cart
  procedure(cint_fn), bind(c, name='int1e_ipipkin_sph') :: int1e_ipipkin_sph
  procedure(cint_fn), bind(c, name='int1e_ipipkin_cart') :: int1e_ipipkin_cart
  procedure(cint_fn), bind(c, name='int1e_ipiprinv_sph') :: int1e_ipiprinv_sph
  procedure(cint_fn), bind(c, name='int1e_ipiprinv_cart') :: int1e_ipiprinv_cart
  procedure(cint_fn), bind(c, name='int1e_iprinvip_sph') :: int1e_iprinvip_sph
  procedure(cint_fn), bind(c, name='int1e_iprinvip_cart') :: int1e_iprinvip_cart

  interface
     subroutine int3c2e_ip1_optimizer(opt, atm, natm, bas, nbas, env) bind(c, name='int3c2e_ip1_optimizer')
       import :: c_int, c_double, c_ptr
       type(c_ptr)           :: opt
       integer(c_int)        :: atm(*), bas(*)
       integer(c_int), value :: natm, nbas
       real(c_double)        :: env(*)
     end subroutine int3c2e_ip1_optimizer
     subroutine int3c2e_optimizer(opt, atm, natm, bas, nbas, env) bind(c, name='int3c2e_optimizer')
       import :: c_int, c_double, c_ptr
       type(c_ptr)           :: opt
       integer(c_int)        :: atm(*), bas(*)
       integer(c_int), value :: natm, nbas
       real(c_double)        :: env(*)
     end subroutine int3c2e_optimizer
     subroutine int3c2e_ipip1_optimizer(opt, atm, natm, bas, nbas, env) bind(c, name='int3c2e_ipip1_optimizer')
       import :: c_int, c_double, c_ptr
       type(c_ptr)           :: opt
       integer(c_int)        :: atm(*), bas(*)
       integer(c_int), value :: natm, nbas
       real(c_double)        :: env(*)
     end subroutine int3c2e_ipip1_optimizer
     subroutine int3c2e_ipvip1_optimizer(opt, atm, natm, bas, nbas, env) bind(c, name='int3c2e_ipvip1_optimizer')
       import :: c_int, c_double, c_ptr
       type(c_ptr)           :: opt
       integer(c_int)        :: atm(*), bas(*)
       integer(c_int), value :: natm, nbas
       real(c_double)        :: env(*)
     end subroutine int3c2e_ipvip1_optimizer
     subroutine int3c2e_ipip2_optimizer(opt, atm, natm, bas, nbas, env) bind(c, name='int3c2e_ipip2_optimizer')
       import :: c_int, c_double, c_ptr
       type(c_ptr)           :: opt
       integer(c_int)        :: atm(*), bas(*)
       integer(c_int), value :: natm, nbas
       real(c_double)        :: env(*)
     end subroutine int3c2e_ipip2_optimizer
     subroutine cint_del_optimizer(opt) bind(c, name='CINTdel_optimizer')
       import :: c_ptr
       type(c_ptr) :: opt
     end subroutine cint_del_optimizer
  end interface

  procedure(cint_fn), pointer :: f3c_ip1 => null(), f3c => null(), f2c_ip1 => null()
  procedure(cint_fn), pointer :: f1e_ovl => null(), f1e_kin => null(), f1e_rinv => null()
  ! second derivatives: both on i, one on i and one on j, both on P
  procedure(cint_fn), pointer :: f3c_ii => null(), f3c_ij => null(), f3c_pp => null(), f2c_ii => null()
  procedure(cint_fn), pointer :: f1e_ovl2 => null(), f1e_kin2 => null(), f1e_rinv_ii => null(), f1e_rinv_ij => null()

  ! position of the 1/r_C origin in env (PySCF's PTR_RINV_ORIG, 0-based 4)
  integer(is), parameter :: rinv_orig = 4
  ! largest number of functions of an AO block
  integer(is), parameter :: ab_target = 48

  logical     :: cint_ready = .false.
  integer(is) :: cn_atm = 0          ! atoms in the concatenated list
  integer(is) :: cn_bas = 0          ! shells in the concatenated list
  integer(is) :: cn_ao = 0           ! AO shells (the first cn_ao shells)
  integer(is) :: cn_ax = 0           ! aux shells
  integer(is) :: cn_nat = 0          ! atoms of the molecule
  integer(is) :: cn_nao = 0, cn_naux = 0, cn_env = 0
  integer(c_int), allocatable, target :: catm(:,:), cbas(:,:)
  real(c_double), allocatable, target :: cenv(:)
  integer(is), allocatable :: shn(:)     ! (cn_bas) functions of every shell
  integer(is), allocatable :: sho(:)     ! (cn_bas) 0-based offset of its first function (AO or aux index)
  integer(is), allocatable :: sha(:)     ! (cn_bas) its atom (1-based, in the molecule)
  integer(is) :: shmax_ao = 0, shmax_ax = 0
  ! AO blocks: shells ab_s0..ab_s1, first function offset, size, atom
  integer(is) :: nab = 0, ab_nmax = 0
  integer(is), allocatable :: ab_s0(:), ab_s1(:), ab_off(:), ab_n(:), ab_atm(:)
  ! workspace sizes (doubles) and the 3-centre optimizer
  integer(is) :: ncache3 = 0, ncache2 = 0, ncache1 = 0
  type(c_ptr) :: opt3 = c_null_ptr
  type(c_ptr) :: opt3_ii = c_null_ptr, opt3_ij = c_null_ptr, opt3_pp = c_null_ptr

contains

!######################################################################
! cint_set: copy the concatenated arrays (atm(6,natm_c), bas(8,nbas_c),
! env), of which the first nbas_ao shells are the AO shells on the natm
! atoms of the molecule; nao, naux: the expected numbers of functions.
! ierr 1: function counts differ, 2: a shell on an atom outside the
! molecule
!######################################################################
  subroutine cint_set(natm, natm_c, nbas_c, nenv, atm, bas, env, nbas_ao, cart, nao, naux, ierr)

    integer(is), intent(in)  :: natm, natm_c, nbas_c, nenv, nbas_ao, nao, naux
    integer(is), intent(in)  :: atm(6,natm_c), bas(8,nbas_c)
    real(dp), intent(in)     :: env(nenv)
    logical, intent(in)      :: cart
    integer(is), intent(out) :: ierr

    integer(is)    :: s, l, n, ia, off, ib0
    integer(c_int) :: shls(4), dims(4), m

    ierr = 0
    call cint_free()
    cn_nat = natm; cn_atm = natm_c; cn_bas = nbas_c; cn_ao = nbas_ao; cn_ax = nbas_c - nbas_ao
    cn_env = nenv
    allocate(catm(6,natm_c), cbas(8,nbas_c), cenv(nenv), shn(nbas_c), sho(nbas_c), sha(nbas_c))
    catm = atm
    cbas = bas
    cenv = env

    ! functions, offsets and atoms of the shells
    off = 0
    shmax_ao = 0; shmax_ax = 0
    do s = 1, nbas_c
       if (s == nbas_ao + 1) then
          cn_nao = off
          off = 0
       endif
       l = bas(2,s)
       if (cart) then
          n = (l+1)*(l+2)/2*bas(4,s)
       else
          n = (2*l+1)*bas(4,s)
       endif
       shn(s) = n
       sho(s) = off
       off = off + n
       ia = bas(1,s) + 1
       if (s > nbas_ao) then
          ia = ia - natm
          shmax_ax = max(shmax_ax, n)
       else
          shmax_ao = max(shmax_ao, n)
       endif
       if (ia < 1 .or. ia > natm) ierr = 2
       sha(s) = ia
    enddo
    if (cn_ax > 0) then
       cn_naux = off
    else
       cn_nao = off
       cn_naux = 0
    endif
    if (cn_nao /= nao .or. cn_naux /= naux) ierr = 1
    if (ierr /= 0) return

    ! AO blocks
    allocate(ab_s0(nbas_ao), ab_s1(nbas_ao), ab_off(nbas_ao), ab_n(nbas_ao), ab_atm(nbas_ao))
    nab = 0
    ib0 = 0
    do s = 1, nbas_ao
       if (nab > 0) then
          if (sha(s) == ab_atm(nab) .and. ab_n(nab) + shn(s) <= ab_target) then
             ab_s1(nab) = s
             ab_n(nab) = ab_n(nab) + shn(s)
             cycle
          endif
       endif
       nab = nab + 1
       ab_s0(nab) = s
       ab_s1(nab) = s
       ab_off(nab) = sho(s)
       ab_n(nab) = shn(s)
       ab_atm(nab) = sha(s)
    enddo
    ab_nmax = maxval(ab_n(1:nab))

    ! integral routines
    if (cart) then
       f3c_ip1 => int3c2e_ip1_cart; f3c => int3c2e_cart; f2c_ip1 => int2c2e_ip1_cart
       f1e_ovl => int1e_ipovlp_cart; f1e_kin => int1e_ipkin_cart; f1e_rinv => int1e_iprinv_cart
    else
       f3c_ip1 => int3c2e_ip1_sph; f3c => int3c2e_sph; f2c_ip1 => int2c2e_ip1_sph
       f1e_ovl => int1e_ipovlp_sph; f1e_kin => int1e_ipkin_sph; f1e_rinv => int1e_iprinv_sph
    endif

    ! workspace sizes: the largest of the diagonal shell combinations (as
    ! PySCF's GTOmax_cache_size), times the number of centres: every term
    ! of libcint's size formula is a product of non-decreasing shell
    ! quantities, so a mixed combination needs at most the sum of the
    ! diagonal ones
    ncache3 = 0; ncache2 = 0; ncache1 = 0
    dims = 1
    do s = 1, nbas_c
       shls = int(s-1, c_int)
       if (cn_ax > 0) then
          m = f3c_ip1(c_null_ptr, dims, shls, catm, cn_atm, cbas, cn_bas, cenv, c_null_ptr, c_null_ptr)
          ncache3 = max(ncache3, int(m, is))
          m = f3c(c_null_ptr, dims, shls, catm, cn_atm, cbas, cn_bas, cenv, c_null_ptr, c_null_ptr)
          ncache3 = max(ncache3, int(m, is))
       endif
       if (s > nbas_ao) then
          m = f2c_ip1(c_null_ptr, dims, shls, catm, cn_atm, cbas, cn_bas, cenv, c_null_ptr, c_null_ptr)
          ncache2 = max(ncache2, int(m, is))
       else
          m = f1e_ovl(c_null_ptr, dims, shls, catm, cn_atm, cbas, cn_bas, cenv, c_null_ptr, c_null_ptr)
          ncache1 = max(ncache1, int(m, is))
          m = f1e_kin(c_null_ptr, dims, shls, catm, cn_atm, cbas, cn_bas, cenv, c_null_ptr, c_null_ptr)
          ncache1 = max(ncache1, int(m, is))
          m = f1e_rinv(c_null_ptr, dims, shls, catm, cn_atm, cbas, cn_bas, cenv, c_null_ptr, c_null_ptr)
          ncache1 = max(ncache1, int(m, is))
       endif
    enddo
    ncache3 = 3*ncache3 + 64
    ncache2 = 2*ncache2 + 64
    ncache1 = 2*ncache1 + 64

    ! 3-centre optimizer from the AO shells
    if (cn_ax > 0) call int3c2e_ip1_optimizer(opt3, catm, cn_atm, cbas, cn_ao, cenv)
    cint_ready = .true.

  end subroutine cint_set

!######################################################################
! cint_set_second: routines, workspace sizes and optimizers of the
! second-derivative integrals (after cint_set; released by cint_free)
!######################################################################
  subroutine cint_set_second(cart)

    logical, intent(in) :: cart

    integer(is)    :: s
    integer(c_int) :: shls(4), dims(4)
    integer(is)    :: n3, n2, n1

    if (cart) then
       f3c_ii => int3c2e_ipip1_cart; f3c_ij => int3c2e_ipvip1_cart; f3c_pp => int3c2e_ipip2_cart
       f2c_ii => int2c2e_ipip1_cart
       f1e_ovl2 => int1e_ipipovlp_cart; f1e_kin2 => int1e_ipipkin_cart
       f1e_rinv_ii => int1e_ipiprinv_cart; f1e_rinv_ij => int1e_iprinvip_cart
    else
       f3c_ii => int3c2e_ipip1_sph; f3c_ij => int3c2e_ipvip1_sph; f3c_pp => int3c2e_ipip2_sph
       f2c_ii => int2c2e_ipip1_sph
       f1e_ovl2 => int1e_ipipovlp_sph; f1e_kin2 => int1e_ipipkin_sph
       f1e_rinv_ii => int1e_ipiprinv_sph; f1e_rinv_ij => int1e_iprinvip_sph
    endif

    ! workspace: as in cint_set, the sum of the diagonal combinations
    n3 = 0; n2 = 0; n1 = 0
    dims = 1
    do s = 1, cn_bas
       shls = int(s-1, c_int)
       if (cn_ax > 0) then
          n3 = max(n3, need(f3c_ii), need(f3c_ij), need(f3c_pp))
       endif
       if (s > cn_ao) then
          n2 = max(n2, need(f2c_ii))
       else
          n1 = max(n1, need(f1e_ovl2), need(f1e_kin2), need(f1e_rinv_ii), need(f1e_rinv_ij))
       endif
    enddo
    ncache3 = max(ncache3, 3*n3 + 64)
    ncache2 = max(ncache2, 2*n2 + 64)
    ncache1 = max(ncache1, 2*n1 + 64)

    ! optimizers from the AO shells (as in cint_set)
    if (cn_ax > 0) then
       call int3c2e_ipip1_optimizer(opt3_ii, catm, cn_atm, cbas, cn_ao, cenv)
       call int3c2e_ipvip1_optimizer(opt3_ij, catm, cn_atm, cbas, cn_ao, cenv)
       call int3c2e_ipip2_optimizer(opt3_pp, catm, cn_atm, cbas, cn_ao, cenv)
    endif

  contains

    function need(f) result(m)
      procedure(cint_fn) :: f
      integer(is) :: m
      m = int(f(c_null_ptr, dims, shls, catm, cn_atm, cbas, cn_bas, cenv, c_null_ptr, c_null_ptr), is)
    end function need

  end subroutine cint_set_second

  subroutine cint_free()
    if (c_associated(opt3)) call cint_del_optimizer(opt3)
    if (c_associated(opt3_ii)) call cint_del_optimizer(opt3_ii)
    if (c_associated(opt3_ij)) call cint_del_optimizer(opt3_ij)
    if (c_associated(opt3_pp)) call cint_del_optimizer(opt3_pp)
    opt3 = c_null_ptr; opt3_ii = c_null_ptr; opt3_ij = c_null_ptr; opt3_pp = c_null_ptr
    if (allocated(catm)) deallocate(catm, cbas, cenv, shn, sho, sha)
    if (allocated(ab_s0)) deallocate(ab_s0, ab_s1, ab_off, ab_n, ab_atm)
    nab = 0
    cn_bas = 0; cn_ao = 0; cn_ax = 0; cn_nat = 0; cn_nao = 0; cn_naux = 0
    cint_ready = .false.
  end subroutine cint_free

!######################################################################
! cint_tiles: aux tiles of at most nmax functions (whole shells of one
! atom; a larger shell is a tile of its own), ordered by decreasing
! size. t_s0, t_s1: aux shell range (1-based among the aux shells),
! t_off: 0-based offset of the first function, t_n: size, t_atm: atom
!######################################################################
  subroutine cint_tiles(nmax, ntile, ntmax, t_s0, t_s1, t_off, t_n, t_atm)

    integer(is), intent(in)               :: nmax
    integer(is), intent(out)              :: ntile, ntmax
    integer(is), allocatable, intent(out) :: t_s0(:), t_s1(:), t_off(:), t_n(:), t_atm(:)

    integer(is) :: k, s, i, j, tmp(5)

    allocate(t_s0(cn_ax), t_s1(cn_ax), t_off(cn_ax), t_n(cn_ax), t_atm(cn_ax))
    ntile = 0
    do k = 1, cn_ax
       s = cn_ao + k
       if (ntile > 0) then
          if (sha(s) == t_atm(ntile) .and. t_n(ntile) + shn(s) <= nmax) then
             t_s1(ntile) = k
             t_n(ntile) = t_n(ntile) + shn(s)
             cycle
          endif
       endif
       ntile = ntile + 1
       t_s0(ntile) = k
       t_s1(ntile) = k
       t_off(ntile) = sho(s)
       t_n(ntile) = shn(s)
       t_atm(ntile) = sha(s)
    enddo
    ! insertion sort by decreasing size
    do i = 2, ntile
       tmp = [t_s0(i), t_s1(i), t_off(i), t_n(i), t_atm(i)]
       j = i - 1
       do while (j >= 1)
          if (t_n(j) >= tmp(4)) exit
          t_s0(j+1) = t_s0(j); t_s1(j+1) = t_s1(j); t_off(j+1) = t_off(j)
          t_n(j+1) = t_n(j); t_atm(j+1) = t_atm(j)
          j = j - 1
       enddo
       t_s0(j+1) = tmp(1); t_s1(j+1) = tmp(2); t_off(j+1) = tmp(3)
       t_n(j+1) = tmp(4); t_atm(j+1) = tmp(5)
    enddo
    ntmax = 0
    if (ntile > 0) ntmax = maxval(t_n(1:ntile))

  end subroutine cint_tiles

end module scf_cint
