!**********************************************************************
! scf_interface: bind(C) entry points of libscf
!   scf_set_basis     basis (PySCF _atm, _bas, _env, ao_loc, cart2sph)
!   scf_set_grid      quadrature grid, screening, AO cache
!   scf_set_operator  h, S, E_nuc, the DF tensor (address kept), the
!                     functional, the symmetry-adapted orbitals
!   scf_set_symmetry  point group, AO image tables and atom images
!                     (libsym); marks the grid as a skeleton grid
!                     (symmetry-unique points)
!   scf_df_build      the DF tensor in the basis of the symmetry-adapted
!                     functions (used by the Fock builds instead of
!                     PySCF's); scf_df_get: its blocks
!   scf_set_aux_symmetry  image tables of the auxiliary functions, for the
!                     petite list of scf_gradient
!   scf_run           one SCF (ROKS/ROHF for nalpha > nbeta, else RKS/RHF)
!   scf_fock_eval     Fock matrices, energy, Roothaan matrix and gradient
!                     norm of given orbitals (tests)
!   scf_gto_eval      AO values of all shells (tests)
!   scf_gradient      nuclear gradient of the state of the last scf_run
!   scf_hessian       nuclear Hessian of the state of the last scf_run
!   scf_first_order   first-order Fock matrices of given first-order
!                     orbitals (tests)
!   scf_dfgrad_fam    two-electron DF gradient terms of given three-index
!                     densities (stateless; MRSF-TDDFT)
!   scf_dfgrad_sym    the same over the symmetry-unique atom triples
!                     (petite list)
!   scf_onegrad       one-electron gradient terms of given densities
!                     (stateless)
!   scf_onegrad_sym   the same over the symmetry-unique atom pairs and
!                     triples (petite list)
!   scf_timings, scf_sym_stats, scf_petite_stats, scf_free
! Arrays are passed by address (F-ordered float64 from Python's 'dptr'
! or copied int32 arrays); ierr = 0 on success.
!**********************************************************************
module scf_interface

  use iso_c_binding
  use scf_constants
  use scf_io
  use scf_gto
  use scf_xc
  use scf_grid
  use scf_df
  use scf_fock
  use scf_sym
  use scf_solver
  use scf_cint
  use scf_grad_df
  use scf_grad_1e
  use scf_grad_xc
  use scf_hess_1e
  use scf_hess_df
  use scf_resp_blocks
  use scf_response
  use scf_resp_xc
  use scf_cphf
  use scf_hess
  use scf_hess_field
  !$ use omp_lib

  implicit none

  character(len=255) :: basis_stamp = ''
  logical            :: op_set = .false.

contains

!######################################################################
! scf_set_basis: atm(6,natm), bas(8,nbas), env(nenv) (0-based pointers),
! aoloc(nbas+1) (0-based offsets), c2sm(nc2s): cart2sph(l) column-major
! for l = 0..lmax starting at c2soff(l)+1; the basis is kept until the
! stamp changes (a new basis also discards the grid)
!######################################################################
  subroutine scf_set_basis(natm, nbas, nenv, atm, bas, env, nao, aoloc, cart, lmax, nc2s, c2sm, c2soff, &
       stamp1, ierr) bind(c, name='scf_set_basis')

    integer(is), intent(in)            :: natm, nbas, nenv, nao, lmax, nc2s
    integer(is), intent(in)            :: atm(6,natm), bas(8,nbas), aoloc(nbas+1), c2soff(0:lmax)
    real(dp), intent(in)               :: env(nenv), c2sm(nc2s)
    logical(c_bool), intent(in)        :: cart
    character(kind=c_char), intent(in) :: stamp1(*)
    integer(is), intent(out)           :: ierr
    character(len=255)                 :: stamp
    logical                            :: lcart

    ierr = 0
    call c2fstr(stamp1, stamp)
    if (stamp == basis_stamp .and. nbas_b == nbas .and. nao_b == nao .and. len_trim(stamp) > 0) return
    lcart = cart
    call grid_free()
    call gto_set(natm, nbas, nenv, atm, bas, env, nao, aoloc, lcart, lmax, nc2s, c2sm, c2soff, ierr)
    if (ierr == 0) then
       basis_stamp = stamp
    else
       basis_stamp = ''
    endif

  end subroutine scf_set_basis

!######################################################################
! scf_set_grid: xyz(3,ng) (PySCF's C-ordered coordinates), weights,
! ncomp 4 (GGA) or 1 (LDA), budget (GB) for the AO cache; reused when
! the stamp is unchanged; ierr 3: no basis
!######################################################################
  subroutine scf_set_grid(ng, xyz, w, ncomp, budget, stamp1, ierr) bind(c, name='scf_set_grid')

    integer(is), intent(in)            :: ng, ncomp
    real(dp), intent(in)               :: xyz(3,ng), w(ng), budget
    character(kind=c_char), intent(in) :: stamp1(*)
    integer(is), intent(out)           :: ierr
    character(len=255)                 :: stamp

    ierr = 0
    if (nbas_b == 0) then
       ierr = 3
       return
    endif
    call c2fstr(stamp1, stamp)
    if (stamp == gstamp .and. ngrid == ng .and. ncomp_g == ncomp .and. len_trim(stamp) > 0) return
    call grid_set(ng, xyz, w, ncomp, budget*1.0e9_dp, stamp, ierr)

  end subroutine scf_set_grid

!######################################################################
! scf_set_operator: h, S (nao,nao), E_nuc, the DF tensor B(npair,naux)
! (the C-ordered (naux, npair) PySCF array; its address is kept and must
! stay valid while the library uses it), c_x, the functional (libxc ids,
! families 1 LDA / 2 GGA, coefficients; nfunc = 0 for HF), nspin (2 for
! ROKS, 1 for RKS), the symmetry-adapted orbitals so(nao,nao) in irrep
! blocks of nso(i) columns with PySCF irrep ids irrid(i)
! ierr 4: nao differs from the basis; 5: functional; 6: symmetry blocks
!######################################################################
  subroutine scf_set_operator(nao, naux, h, S, enuc, B, cx, nfunc, ids, fam, coefs, nspin, &
       nirr1, nso, irrid, so, ierr) bind(c, name='scf_set_operator')

    integer(is), intent(in)       :: nao, naux, nfunc, nspin, nirr1
    integer(is), intent(in)       :: ids(*), fam(*), nso(nirr1), irrid(nirr1)
    real(dp), intent(in)          :: h(nao,nao), S(nao,nao), enuc, cx, coefs(*)
    real(dp), intent(in), target  :: B(nao*(nao+1)/2, naux)
    real(dp), intent(in)          :: so(nao,nao)
    integer(is), intent(out)      :: ierr
    integer(is)                   :: ie

    ierr = 0
    op_set = .false.
    if (nbas_b > 0 .and. nao /= nao_b) then
       ierr = 4
       return
    endif
    call fock_set(nao, h, S, enuc, cx, nfunc > 0)
    call df_set(nao, naux, c_loc(B))
    call xc_setup(nfunc, ids, fam, coefs, nspin, ie)
    if (ie /= 0) then
       ierr = 5
       return
    endif
    call blk_give(nao, nirr1, nso, irrid, so, ie)
    if (ie /= 0) then
       ierr = 6
       return
    endif
    op_set = .true.

  end subroutine scf_set_operator

!######################################################################
! scf_set_symmetry: the point group of the molecule in the standard
! orientation (libsym group code, nop operations) and the tables of
! libsym: operation R maps AO m onto fsgn(m,R) times AO fimg(m,R) and
! atom a onto atom aimg(a,R). The tables serve the petite list of the
! gradient integrals (scf_gradient) and, with skel = 1, the skeleton
! quadrature: the grid given to scf_set_grid then holds one point of
! every orbit of the group with the weight m_u w_u, the XC matrices of
! all Fock builds are projected onto the group and a start density that
! is not totally symmetric is projected. Call it after scf_set_grid: a
! new grid is a full grid until it is marked here.
! ierr 16: group or tables; 17: nao or natm differs from the basis;
!      18: no grid
!######################################################################
  subroutine scf_set_symmetry(code, nao, nop, fimg, fsgn, natm, aimg, skel, ierr) &
       bind(c, name='scf_set_symmetry')

    integer(is), intent(in)  :: code, nao, nop, natm, skel
    integer(is), intent(in)  :: fimg(nao,nop), fsgn(nao,nop), aimg(natm,nop)
    integer(is), intent(out) :: ierr
    integer(is)              :: ie

    ierr = 0
    gskel = .false.
    if (nbas_b == 0 .or. nao /= nao_b .or. natm /= natm_b) then
       ierr = 17
       return
    endif
    ! a tensor in the basis of the functions of other tables is useless
    if (dfs_ready) call df_free()
    call sym_set(code, nao, nop, fimg, fsgn, natm, aimg, ie)
    if (ie /= 0) then
       ierr = 16
       return
    endif
    if (skel == 1) then
       if (ngrid == 0) then
          ierr = 18
          return
       endif
       gskel = .true.
    endif

  end subroutine scf_set_symmetry

!######################################################################
! scf_set_aux_symmetry: images and signs of the auxiliary functions
! (naux,nop) under the operations of the group of scf_set_symmetry
! (libsym's tables). scf_gradient needs them for its petite list.
! ierr 16: no group, another number of operations, or not such a table
!######################################################################
  subroutine scf_set_aux_symmetry(naux, nop, pimg, psgn, ierr) bind(c, name='scf_set_aux_symmetry')

    integer(is), intent(in)  :: naux, nop, pimg(naux,nop), psgn(naux,nop)
    integer(is), intent(out) :: ierr

    call sym_set_aux(naux, nop, pimg, psgn, ierr)
    if (ierr /= 0) ierr = 16

  end subroutine scf_set_aux_symmetry

!######################################################################
! scf_df_build: the DF tensor in the basis of the symmetry-adapted
! functions, from libcint integrals over the aux functions on
! symmetry-unique atoms (scf_df_sym). All following Fock builds use it;
! PySCF's tensor need not be given (naux = 0 in scf_set_operator). Call
! it after scf_set_operator, scf_set_symmetry and scf_set_aux_symmetry.
!   natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c: libcint arrays with the
!        AO shells (the first nbas_ao) and the aux shells, as in
!        scf_gradient
!   V(naux,naux): the metric (P|Q)
!   stats: seconds for the metric, the integrals, the triangular solves,
!        in total; bytes of the tensor; integral values made, values of
!        the full tensor; tasks
! ierr 12: libcint arrays inconsistent with the basis; 16: no symmetry
!      tables; 21: the metric is not positive definite (linearly
!      dependent aux basis): the full tensor has to be used
!######################################################################
  subroutine scf_df_build(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, naux, V, stats, ierr) &
       bind(c, name='scf_df_build')

    integer(is), intent(in)  :: natm, natm_c, nbas_c, nenv_c, nbas_ao, naux
    integer(is), intent(in)  :: atm_c(6,natm_c), bas_c(8,nbas_c)
    real(dp), intent(in)     :: env_c(nenv_c), V(naux,naux)
    real(dp), intent(out)    :: stats(8)
    integer(is), intent(out) :: ierr
    integer(is) :: ie

    stats = 0.0_dp
    ierr = 12
    if (.not. op_set .or. natm /= natm_b .or. nbas_ao /= nbas_b) return
    call cint_set(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, cart_b, nao_f, naux, ie)
    if (ie /= 0) then
       call cint_free()
       return
    endif
    ierr = 0
    call dfs_build(naux, V, stats, ie)
    if (ie == 1) ierr = 16
    if (ie == 2) ierr = 21
    call cint_free()
    if (ierr == 0) naux_d = naux

  end subroutine scf_df_build

!######################################################################
! scf_df_get: the blocks of irrep irrep (0, 1, ...) of the tensor of
! scf_df_build: sizes np, nq (get = 0) or B(np,nq) as well (get = 1);
! libsym's sym_so_layout describes the pairs. get = 2: B(nq,nq) is the
! Cholesky factor (lower triangle) of the block of the metric.
! ierr 7: no such tensor
!######################################################################
  subroutine scf_df_get(irrep, get, np, nq, B, ierr) bind(c, name='scf_df_get')

    integer(is), intent(in)    :: irrep, get
    integer(is), intent(out)   :: np, nq
    real(dp), intent(inout)    :: B(*)
    integer(is), intent(out)   :: ierr
    integer(is) :: q
    integer(ib) :: o

    np = 0
    nq = 0
    ierr = 7
    if (.not. dfs_ready .or. irrep < 0 .or. irrep >= sym_nop) return
    ierr = 0
    np = tb(irrep+1)%np
    nq = tb(irrep+1)%nq
    if (get == 0) return
    if (get == 2) then
       do q = 1, nq
          o = int(q-1,ib)*nq
          B(o+1:o+q-1) = 0.0_dp
          B(o+q:o+nq) = tb(irrep+1)%L(q:nq,q)
       enddo
       return
    endif
    do q = 1, nq
       o = int(q-1,ib)*np
       B(o+1:o+np) = tb(irrep+1)%B(1:np,q)
    enddo

  end subroutine scf_df_get

!######################################################################
! scf_df_mo: the tensor of scf_df_build in the basis of the orbitals
! C(nao,nmo) (dfs_mo). fill = 0: only the irreps irr(nmo) of the orbitals
! (0, 1, ...), the orbitals nm(8) per irrep and, per irrep of the aux
! functions, the pairs np(8), the aux functions nq(8) and the offsets
! off(8,8,8) of the blocks (g,h), g >= h, in a column; fill = 1: M as
! well, the arrays (np,nq) of the irreps one after the other. The tensor
! that scf_free_session keeps serves as well.
! ierr 7: no such tensor or another number of AOs; 24: an orbital mixes
!      irreps
!######################################################################
  subroutine scf_df_mo(nao, nmo, C, fill, irr, nm, np, nq, off, M, ierr) bind(c, name='scf_df_mo')

    integer(is), intent(in)    :: nao, nmo, fill
    real(dp), intent(in)       :: C(nao,nmo)
    integer(is), intent(out)   :: irr(nmo), nm(8), np(8), nq(8), off(8,8,8), ierr
    real(dp), intent(inout)    :: M(*)
    integer(is) :: ie

    call dfs_mo(nao, nmo, C, fill == 1, irr, nm, np, nq, off, M, ie)
    irr = irr - 1
    ierr = 0
    if (ie == 1) ierr = 7
    if (ie == 2) ierr = 24

  end subroutine scf_df_mo

!######################################################################
! checks shared by scf_run and scf_fock_eval; ierr 7: no operator, 8: XC
! without a grid, 9: electron counts, 10: functional spin
!######################################################################
  subroutine check_ready(nao, na, nb, ierr)
    integer(is), intent(in)  :: nao, na, nb
    integer(is), intent(out) :: ierr
    ierr = 0
    if (.not. op_set .or. nao /= nao_f .or. naux_d == 0) then
       ierr = 7
    else if (have_xc .and. ngrid == 0) then
       ierr = 8
    else if (na < nb .or. nb < 0 .or. na > nao) then
       ierr = 9
    else if (have_xc .and. ((na > nb .and. xc_nspin /= 2) .or. (na == nb .and. xc_nspin /= 1))) then
       ierr = 10
    endif
  end subroutine check_ready

!######################################################################
! scf_run: one SCF from the start factor X0(nao,k0a) (alpha density
! X0 X0^T, beta density from its first k0b columns; RKS: D = 2 X0 X0^T)
!   opts: conv_tol, conv_tol_grad, max_cycle, diis_space, diis_start,
!         level_shift, exact_until, verbose
!   outputs: C, mo_energy, mo_occ, mo_irrep (PySCF's order), Fa, Fb (the
!         spin Fock matrices of the final density; RKS: Fa = Fb = F),
!   ener: E, E_1e, E_coul, E_exch, E_xc, E_nuc, |g|, dE of the last cycle
!   info: converged, cycles, shortcut cycles, occupation rule ok, parts
!         of the start density (closed, open) that were not totally
!         symmetric (0, 1 or 2; with irreps the projections are used)
! ierr 16: skeleton grid or DF tensor in the SO basis without the tables
!      of the group; 23: symmetry-adapted functions not orthonormal, or
!      overlap matrix not positive definite
!######################################################################
  subroutine scf_run(nao, na, nb, k0a, k0b, X0, opts, C, e, occ, irr, Fa, Fb, ener, info, ierr) &
       bind(c, name='scf_run')

    integer(is), intent(in)  :: nao, na, nb, k0a, k0b
    real(dp), intent(in)     :: X0(nao,k0a), opts(8)
    real(dp), intent(out)    :: C(nao,nao), e(nao), occ(nao), Fa(nao,nao), Fb(nao,nao), ener(8)
    integer(is), intent(out) :: irr(nao), info(8), ierr
    real(dp), allocatable    :: Xs(:,:), Ys(:,:)
    integer(is), allocatable :: ics(:)
    real(dp)                 :: Etot
    integer(is)              :: ksa, ksb, nfix

    info = 0
    ener = 0.0_dp
    call check_ready(nao, na, nb, ierr)
    if (ierr /= 0) return
    if (k0b > k0a .or. k0a < 1) then
       ierr = 9
       return
    endif
    conv_tol      = opts(1)
    conv_tol_grad = opts(2)
    max_cycle     = max(1, nint(opts(3)))
    diis_space    = max(1, nint(opts(4)))
    diis_start    = nint(opts(5))
    level_shift   = opts(6)
    exact_until   = nint(opts(7))
    verbose       = opts(8) > 0.5_dp

    ! blocks of the solver; start density totally symmetric, irrep by irrep
    if (((have_xc .and. gskel) .or. dfs_ready) .and. sym_nfn /= nao) then
       ierr = 16
       return
    endif
    call solver_layout(ierr)
    if (ierr /= 0) then
       ierr = 23
       return
    endif
    call symmetric_start(nao, k0a, merge(k0b, k0a, na > nb), X0, Xs, Ys, ics, ksa, ksb, nfix, sym_start_dev)

    if (na > nb) then
       call scf_iterate_roks(nao, na, nb, ksa, ksb, Xs, Ys, ics, C, e, occ, irr, Fa, Fb, Etot)
    else
       call scf_iterate_rks(nao, na, ksa, Xs, Ys, ics, C, e, occ, irr, Fa, Etot)
       Fb = Fa
    endif
    deallocate(Xs, Ys, ics)
    info(5) = nfix
    ener(1:6) = ecomp
    ener(7) = g_final
    ener(8) = de_final
    info(1) = merge(1, 0, converged)
    info(2) = ncycle
    info(3) = nshort
    info(4) = merge(1, 0, occ_rule_ok)

  end subroutine scf_run

!######################################################################
! scf_fock_eval: for orbitals C with occupations occ (2/1/0) and irrep
! ids irr: mode 0 ROKS exact (Fa, Fb, Fc, dCO = (Fa - Fb) C_O, R from the
! projector formula, exact gradient), mode 1 ROKS shortcut (Fc, dCO, R
! and gradient from F_c and dCO), mode 2 RKS (Fa = F, R = F)
!   ener: E, E_1e, E_coul, E_exch, E_xc, E_nuc, |g|
! ierr 22: the DF tensor is that of the SO basis (scf_df_build) and the
!      density is not totally symmetric
!######################################################################
  subroutine scf_fock_eval(mode, nao, C, occ, irr, ener, Fa, Fb, Fc, dCO, R, ierr) bind(c, name='scf_fock_eval')

    integer(is), intent(in)  :: mode, nao, irr(nao)
    real(dp), intent(in)     :: C(nao,nao), occ(nao)
    real(dp), intent(out)    :: ener(8), Fa(nao,nao), Fb(nao,nao), Fc(nao,nao), dCO(nao,2), R(nao,nao)
    integer(is), intent(out) :: ierr

    real(dp), allocatable    :: X(:,:), Da(:,:), Db(:,:), fcmo(:,:), dmo(:,:)
    integer(is), allocatable :: ic(:), op(:)
    integer(is) :: na, nb, i, k
    real(dp)    :: Etot, gn

    ener = 0.0_dp
    nb = count(occ > 1.5_dp)
    na = nb + count(abs(occ - 1.0_dp) < 1.0e-6_dp)
    call check_ready(nao, na, nb, ierr)
    if (ierr /= 0) return
    if (na - nb > 2) then
       ierr = 9
       return
    endif
    ! the AOs as one block: the matrices of the caller are the blocks
    call blk_single(nao)
    call fock_layout()
    allocate(X(nao,max(na,1)), Da(nao,nao), Db(nao,nao), fcmo(nao,nao), dmo(nao,2), ic(max(na,1)), op(max(na-nb,1)))
    ic = 1
    k = 0
    do i = 1, nao
       if (occ(i) > 1.5_dp) then
          k = k + 1
          X(:,k) = C(:,i)
       endif
    enddo
    do i = 1, nao
       if (abs(occ(i) - 1.0_dp) < 1.0e-6_dp) then
          k = k + 1
          X(:,k) = C(:,i)
          op(k-nb) = i
       endif
    enddo
    Fa = 0.0_dp; Fb = 0.0_dp; Fc = 0.0_dp; dCO = 0.0_dp; R = 0.0_dp
    if (dfs_ready) then
       call dfs_factor(nao, na, nb, X, i)
       if (i /= 0) then
          ierr = 22
          return
       endif
    endif
    select case (mode)
    case (0)
       call build_roks(nao, na, nb, X, X, ic, 0, Etot, Fa, Fb, Fc, dCO, Da, Db)
       call roothaan_ao(Fa, Fb, Da, Db, R)
       gn = gnorm_roks_exact(nao, C, occ, irr, Fa, Fb)
    case (1)
       call build_roks(nao, na, nb, X, X, ic, 1, Etot, Fa, Fb, Fc, dCO, Da, Db)
       call roothaan_short(nao, C, occ, na-nb, op, Fc, dCO, R, fcmo, dmo)
       gn = gnorm_roks_short(nao, occ, irr, na-nb, op, fcmo, dmo)
    case default
       call build_rks(nao, nb, X, X, ic, Etot, Fa, Da)
       R = Fa
       gn = gnorm_rks(nao, C, occ, irr, Fa)
    end select
    ener(1:6) = ecomp
    ener(7) = gn
    deallocate(X, Da, Db, fcmo, dmo, ic, op)

  end subroutine scf_fock_eval

!######################################################################
! scf_gto_eval: values (deriv 0) or values and gradients (deriv 1) of all
! AOs at the points xyz(3,np): ao(np, nao, 1+3*deriv); deriv = 10, 11,
! 12, 13: the gradient-pass routine gto_eval2 with deriv - 10 (1, 4, 10
! or 20 components)
!######################################################################
  subroutine scf_gto_eval(np, xyz, deriv, ao, ierr) bind(c, name='scf_gto_eval')

    integer(is), intent(in)  :: np, deriv
    real(dp), intent(in)     :: xyz(3,np)
    real(dp), intent(out)    :: ao(np,nao_b,*)
    integer(is), intent(out) :: ierr

    integer(is), allocatable :: shl(:)
    real(dp), allocatable    :: x(:), y(:), z(:)
    integer(is) :: i, g0, n

    ierr = 0
    if (nbas_b == 0) then
       ierr = 3
       return
    endif
    allocate(shl(nbas_b), x(np), y(np), z(np))
    do i = 1, nbas_b
       shl(i) = i
    enddo
    x = xyz(1,:); y = xyz(2,:); z = xyz(3,:)
    if (deriv < 10) then
       call gto_eval(np, x, y, z, nbas_b, shl, deriv, np, nao_b, ao)
    else
       do g0 = 1, np, nbk
          n = min(nbk, np - g0 + 1)
          call gto_eval2(n, x(g0), y(g0), z(g0), nbas_b, shl, deriv - 10, np, nao_b, ao(g0,1,1))
       enddo
    endif
    deallocate(shl, x, y, z)

  end subroutine scf_gto_eval

!######################################################################
! scf_gradient: nuclear gradient of the SCF state of the last scf_run
! (density-fitted two-electron terms, one-electron terms, nuclear
! repulsion, XC on the fixed grid and the translation of the grid
! points); call it before scf_free. The weight response of the grid is
! added by the caller from qxc (libgrid).
!   atm_c, bas_c, env_c: the AO and aux shells in one set of libcint
!        arrays (PySCF conc_env(mol, auxmol)), nbas_ao AO shells first
!   Lc:  lower Cholesky factor of the aux metric (P|Q) (the factor of
!        the DF tensor given to scf_set_operator)
!   zc:  nuclear charges; Fa, Fb: the spin Fock matrices from scf_run
!   own: the atom of every grid point (1-based, 0: none)
!   opts: 1: add the grid translation part to grad (1/0); 2: bytes of
!        the three-index density tiles of a thread (0: default);
!        3: tolerance of the energy checks (0: 1e-8); 4: petite list for
!        the one-electron and 3-centre terms (1/0), see below
!   grad(3,natm): the sum of the parts (without the weight response)
!   parts(3,natm,8): nuclear repulsion, kinetic, nuclear attraction,
!        overlap, 3-centre, 2-centre, XC fixed grid, XC grid translation
!   qxc(ng): energy density rho exc per grid point
!   tg: 1 preparation, 2 3-centre, 3 libcint in it, 4 density tiles,
!       5 contraction (3-5: averages over the threads), 6 2-centre,
!       7 one-electron, 8 XC, 9 AO evaluation, 10 XC dgemm (9, 10:
!       averages over the threads), 11 integral values of the 3-centre
!       term, 12 tasks, 13 largest aux tile, 14 total, 15 deviation of
!       the two-electron and XC energies from the Fock build, 16
!       deviation of Lc B from (mn|P)
! Skeleton grid (scf_set_symmetry): ng and own refer to the unique
! points; the XC parts 7 and 8 are skeleton sums, which the caller
! projects onto the point group, and qxc holds the values at the
! unique points (the orbit sizes are in the weights, not in qxc).
! Petite list (opts(4) = 1, a point group from scf_set_symmetry and the
! tables of the aux functions from scf_set_aux_symmetry): if every
! occupied orbital belongs to one irrep and the density and the
! energy-weighted density are totally symmetric (deviations below
! pl_tol), the parts 2-5 are sums over the symmetry-unique atom pairs
! and triples, which the caller projects onto the point group as well;
! otherwise the full lists are used. scf_petite_stats tells which. The
! fitted density is projected first at the aux functions that the
! petite list reads: it is symmetric only to the rounding error times
! the condition number of (P|Q).
! ierr 11: no SCF state; 12: libcint arrays inconsistent with the basis;
!      13: Lc is not the factor of the DF tensor (or naux differs);
!      14: energies differ from the Fock build; 15: grid size differs
!######################################################################
  subroutine scf_gradient(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, naux, Lc, zc, Fa, Fb, &
       ng, own, opts, grad, parts, qxc, tg, ierr) bind(c, name='scf_gradient')

    integer(is), intent(in)  :: natm, natm_c, nbas_c, nenv_c, nbas_ao, naux, ng
    integer(is), intent(in)  :: atm_c(6,natm_c), bas_c(8,nbas_c), own(*)
    real(dp), intent(in)     :: env_c(nenv_c), Lc(naux,naux), zc(natm), Fa(nao_f,nao_f), Fb(nao_f,nao_f), opts(4)
    real(dp), intent(out)    :: grad(3,natm), parts(3,natm,8), qxc(*), tg(16)
    integer(is), intent(out) :: ierr

    real(dp), allocatable    :: gam(:,:,:), cvec(:), gpq(:,:), D(:,:), W(:,:)
    integer(is), allocatable :: aimg(:,:)
    integer(is) :: nao, ka, kb, vform(1), kptr(2), nt, i, npl
    real(dp)    :: st(10), sc(1), exc, tx(4), t0, tstart, dum(1), tol

    tstart = wall_time()
    grad = 0.0_dp
    parts = 0.0_dp
    tg = 0.0_dp
    ierr = 0
    nao = nao_f
    pl_stat = 0.0_dp
    if (.not. op_set .or. .not. allocated(Xy) .or. ky_a < 1 .or. &
         .not. (allocated(jq_last) .or. dfs_ready)) then
       ierr = 11
       return
    endif
    if (naux /= naux_d) then
       ierr = 13
       return
    endif
    if (have_xc .and. ng /= ngrid) then
       ierr = 15
       return
    endif
    if (natm /= natm_b .or. nbas_ao /= nbas_b) then
       ierr = 12
       return
    endif
    tile_bytes = 5.0e5_dp
    if (opts(2) > 0.0_dp) tile_bytes = opts(2)
    tol = 1.0e-8_dp
    if (opts(3) > 0.0_dp) tol = opts(3)
    ka = ky_a
    kb = ky_b
    nt = 1
    !$ nt = omp_get_max_threads()

    ! libcint arrays, densities of the state, petite list
    t0 = wall_time()
    call state_setup(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, naux, Lc, Fa, Fb, &
         opts(4) > 0.5_dp, tol, gam, cvec, gpq, D, W, npl, aimg, tg(16), tg(15), ierr)
    if (ierr /= 0) return
    tg(1) = wall_time() - t0

    ! 3-centre term
    sc(1) = 2.0_dp
    kptr = 0
    dum = 0.0_dp
    if (cx_f /= 0.0_dp) then
       vform(1) = 1
       call grad_3c(1, vform, sc, nao, naux, ka, Xy, gam, dum, dum, kptr, dum, dum, natm, parts(1,1,5), st, &
            npl, aimg)
    else
       vform(1) = 2
       call grad_3c(1, vform, sc, nao, naux, ka, Xy, dum, D, cvec, kptr, dum, dum, natm, parts(1,1,5), st, &
            npl, aimg)
    endif
    tg(2) = st(8)
    tg(3:5) = st(1:3)
    tg(11) = st(4)
    tg(12) = st(5)
    tg(13) = st(7)
    if (npl > 1) pl_stat(1) = real(npl,dp)
    pl_stat(2) = st(9)
    pl_stat(3) = st(4)
    pl_stat(7) = st(6)

    ! 2-centre term
    t0 = wall_time()
    call grad_2c(1, naux, gpq, natm, parts(1,1,6))
    tg(6) = wall_time() - t0

    ! one-electron terms and the nuclear repulsion
    t0 = wall_time()
    call grad_1e(1, nao, D, W, natm, zc, parts(1,1,2), parts(1,1,3), parts(1,1,4), npl, aimg)
    call grad_nuc(natm, zc, parts(1,1,1))
    tg(7) = wall_time() - t0

    ! XC
    if (have_xc) then
       t0 = wall_time()
       call grad_xc(nao, ka, kb, Xy, natm, own, parts(1,1,7), parts(1,1,8), qxc, exc, tx)
       tg(8) = wall_time() - t0
       tg(9) = tx(1)/real(nt,dp)
       tg(10) = tx(2)/real(nt,dp)
       tg(15) = tg(15) + abs(exc - ecomp(5))
       if (abs(exc - ecomp(5)) > tol) ierr = 14
    endif

    do i = 1, 7
       grad = grad + parts(:,:,i)
    enddo
    if (opts(1) > 0.5_dp) grad = grad + parts(:,:,8)
    if (allocated(gam)) deallocate(gam)
    deallocate(cvec, gpq, D, W, aimg)
    call cint_free()
    tg(14) = wall_time() - tstart

  end subroutine scf_gradient

!######################################################################
! state_setup: what the derivatives of the SCF state of the last
! scf_run start from (scf_gradient, scf_hessian; arguments as there):
! the libcint arrays (cint_set), the occupied form gam, cvec, gpq of the
! two-electron densities, D and W, and the images aimg(natm,npl) of the
! atoms for the petite list. perr: deviation of Lc B from (mn|P); dev:
! deviation of the two-electron energies from the Fock build.
! petite: the petite list is asked for. It is used (npl > 1) if every
! occupied orbital belongs to one irrep and D and W are totally
! symmetric; the fitted density is then projected at the aux functions
! that it reads. pl_stat describes it.
! ierr 12, 13, 14 as scf_gradient (the libcint arrays are released)
!######################################################################
  subroutine state_setup(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, naux, Lc, Fa, Fb, &
       petite, tol, gam, cvec, gpq, D, W, npl, aimg, perr, dev, ierr)

    integer(is), intent(in) :: natm, natm_c, nbas_c, nenv_c, nbas_ao, naux
    integer(is), intent(in) :: atm_c(6,natm_c), bas_c(8,nbas_c)
    real(dp), intent(in)    :: env_c(nenv_c), Lc(naux,naux), Fa(nao_f,nao_f), Fb(nao_f,nao_f), tol
    logical, intent(in)     :: petite
    real(dp), allocatable, intent(out)    :: gam(:,:,:), cvec(:), gpq(:,:), D(:,:), W(:,:)
    integer(is), allocatable, intent(out) :: aimg(:,:)
    integer(is), intent(out) :: npl, ierr
    real(dp), intent(out)    :: perr, dev

    real(dp), allocatable    :: Wk(:,:)
    integer(is), allocatable :: chx(:,:)
    integer(is) :: nao, ka, ie, i
    real(dp)    :: e2(2), dj

    ierr = 0
    npl = 1
    perr = 0.0_dp
    dev = 0.0_dp
    nao = nao_f
    ka = ky_a
    call cint_set(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, cart_b, nao, naux, ie)
    if (ie /= 0) then
       ierr = 12
       call cint_free()
       return
    endif

    ! the factor of the aux metric against the DF tensor (the tensor in
    ! the SO basis has its own factors, Lc is not used)
    if (.not. dfs_ready) call df_probe(naux, Lc, perr)
    if (perr > 1.0e-7_dp) then
       ierr = 13
       call cint_free()
       return
    endif

    ! occupied form, densities; energies against the last Fock build
    call grad_df_prepare(nao, naux, Lc, cx_f, gam, cvec, gpq, e2, dj)
    if (cx_f /= 0.0_dp) then
       dev = abs(e2(1) + e2(2) - ecomp(3) - ecomp(4)) + dj
    else
       dev = abs(e2(1) - ecomp(3))
    endif
    if (dev > tol) then
       ierr = 14
       call cint_free()
       return
    endif
    allocate(D(nao,nao), W(nao,nao))
    call grad_dw(nao, Fa, Fb, D, W)

    ! petite list: the operations of the point group if the occupied
    ! orbitals are pure and the densities totally symmetric, else the
    ! identity alone (full lists)
    if (petite) then
       pl_stat(8) = 1.0_dp
       if (sym_code > 0 .and. sym_nop > 1 .and. sym_nfn == nao .and. sym_natm == natm &
            .and. sym_naux == naux) then
          allocate(Wk(nao,nao), chx(ka,sym_nop))
          pl_stat(4) = sym_asymmetry(nao, D, Wk)
          pl_stat(5) = sym_asymmetry(nao, W, Wk)
          deallocate(Wk)
          call sym_characters(nao, ka, Xy, chx, pl_stat(9))
          if (pl_stat(4) <= pl_tol .and. pl_stat(5) <= pl_tol*max(1.0_dp, maxval(abs(W))) &
               .and. pl_stat(9) <= pl_tol) then
             npl = sym_nop
             ! fitted density at the aux functions of the petite list
             ! (symmetric already if it was fitted in the SO basis)
             if (dfs_ready) then
                continue
             else if (cx_f /= 0.0_dp) then
                call sym_fitted(ka, chx, naux, gam)
             else
                chx = 1
                call sym_fitted(1_is, chx, naux, cvec)
             endif
          else
             pl_stat(6) = 1.0_dp
          endif
          deallocate(chx)
       endif
    endif
    allocate(aimg(natm,npl))
    if (npl > 1) then
       aimg = sym_aimg
    else
       do i = 1, natm
          aimg(i,1) = i
       enddo
    endif

  end subroutine state_setup

!######################################################################
! scf_hessian: nuclear Hessian of the SCF state of the last scf_run; call
! it before scf_free. Arguments as scf_gradient;
!   opts: 1: petite list and symmetry blocks (1/0); 2: bytes of the
!        three-index density tiles of a thread (0: default); 3: tolerance
!        of the energy checks (0: 1e-8); 4: 1 returns b^x in x1 (tests);
!        5: bytes of the work arrays of a thread in the pass over the
!        first derivatives (0: default); 6: the grid moves with the
!        atoms (1/0); 7: threshold of the linear equations, largest
!        residual norm of a displacement (0: 1e-4); 8: their largest
!        number of iterations (0: 30)
!   ng, own as scf_gradient; w1(3 natm,ng): first derivatives of the
!        weights (libgrid; opts(6) = 1), on a skeleton grid with the orbit
!        sizes
!   nfield: 3: also the derivatives of the dipole moment and the
!        polarizability, from an electric field as three more vectors of
!        the linear equations (scf_hess_field); 0: only the Hessian
!   dip(nao,nao,12): integrals <m|r_F|n> (F = x, y, z), then
!        <m|r_F d_a n> as (n,m,a,F) (nfield = 3)
!   parts(3 natm,3 natm,16): 1 nuclear repulsion, 2 kinetic, 3 nuclear
!        attraction, 4 overlap, 5 3-centre, 6 2-centre terms with second
!        derivatives of the integrals; products of first-order
!        quantities (scf_hess): 7 three-index integrals, 8 orbitals with
!        first derivatives of the integrals and of the functions in the
!        XC terms, 9 orbitals with orbitals; XC: 10 weights with
!        densities, 11 second derivatives of the functional, 12
!        products of first-order orbitals, 13 second-order functions,
!        15 solution of the linear equations. The Hessian is the sum of
!        the parts; part 14, the second derivatives of the weights, is
!        added by the caller from qxc (libgrid).
!   qxc(ng): energy density rho exc per grid point
!   x1(nao,ka,3 natm): first-order occupied orbitals (in the order of
!        the last Fock build, closed ones first), or b^x (opts(4) = 1)
!   dmu(3,3 natm): derivatives of the dipole moment (nuclei and
!        electrons), polar(3,3): static polarizability (nfield = 3)
!   th: 1 preparation, 2 3-centre second derivatives, 3 libcint in it, 4
!        density tiles, 5 contraction (3-5: averages over the threads),
!        6 integral values, 7 tasks, 8 largest aux tile, 9 2-centre,
!        10 one-electron; first derivatives: 11 3-centre, 12 libcint in
!        it, 13 contraction, 14 integral values, 15 largest aux tile, 16
!        one-electron, 17 2-centre, 18 blocks and L^-1, 19 b^x and T; 20
!        orbital blocks of the tensor, 21 tensor (mn|kl) of the linear
!        equations; 22 XC pass, 23 AO evaluation, 24 orbitals on the
!        grid, 25 first-order densities, 26 second-order functions, 27
!        XC part of b^x (23-27: averages over the threads); 28 deviation
!        of the XC energy from the Fock build; linear equations: 29
!        two-electron and Fock part of the products, 30 XC kernel, 31
!        the rest; 32 total; 33-40 info of cphf_solve (converged,
!        iterations, products, negative eigenvalues, smallest
!        eigenvalue, largest residual, minimal-residual steps, largest
!        subspace), 41-44 XC kernel: state, densities, kernel, potential
!        (averages), 45 its matrix products in 1e9 flops, 46 estimate of
!        the memory (GB), 47 free memory (GB)
! ierr as scf_gradient; 17: the grid holds the symmetry-unique points only,
! but the state has no symmetry blocks; 18: overlap matrix not positive
! definite; 19: not enough memory (th(46), th(47))
!######################################################################
  subroutine scf_hessian(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, naux, Lc, zc, Fa, Fb, &
       ng, own, w1, nfield, dip, opts, parts, qxc, x1, dmu, polar, th, ierr) bind(c, name='scf_hessian')

    integer(is), intent(in)  :: natm, natm_c, nbas_c, nenv_c, nbas_ao, naux, ng, nfield
    integer(is), intent(in)  :: atm_c(6,natm_c), bas_c(8,nbas_c), own(*)
    real(dp), intent(in), target :: Lc(naux,naux)
    real(dp), intent(in)     :: env_c(nenv_c), zc(natm), Fa(nao_f,nao_f), Fb(nao_f,nao_f), opts(8), w1(3*natm,*)
    real(dp), intent(in)     :: dip(nao_f,nao_f,*)
    real(dp), intent(out)    :: parts(3*natm,3*natm,16), qxc(*), x1(*), dmu(3,3*natm), polar(3,3), th(48)
    integer(is), intent(out) :: ierr

    real(dp), allocatable    :: gam(:,:,:), cvec(:), gpq(:,:), D(:,:), W(:,:), eps(:,:)
    integer(is), allocatable :: aimg(:,:)
    type(r2_t)  :: e2(8)
    integer(is) :: nao, ka, npl, nsf, i, nt, maxit
    real(dp)    :: t0, tstart, tol, tb, tb1, perr, dev, st(8), dum(1), exc, tx(5), th1(10), tolh

    tstart = wall_time()
    parts = 0.0_dp
    dmu = 0.0_dp
    polar = 0.0_dp
    th = 0.0_dp
    ierr = 0
    nao = nao_f
    pl_stat = 0.0_dp
    if (.not. op_set .or. .not. allocated(Xy) .or. ky_a < 1 .or. &
         .not. (allocated(jq_last) .or. dfs_ready)) then
       ierr = 11
       return
    endif
    if (naux /= naux_d) then
       ierr = 13
       return
    endif
    if (natm /= natm_b .or. nbas_ao /= nbas_b) then
       ierr = 12
       return
    endif
    if (have_xc .and. ng /= ngrid) then
       ierr = 15
       return
    endif
    if (have_xc .and. gskel .and. .not. dfs_ready) then
       ierr = 17
       return
    endif
    ka = ky_a
    ! memory: densities of the occupied orbitals, first-order (kl|P) of all
    ! displacements (twice), first-order orbitals and Fock matrices, and
    ! about 12 vectors per displacement for the linear equations
    tol = 1.0_dp
    if (cx_f /= 0.0_dp) tol = 0.5_dp*real(ka,dp)*real(ka+1,dp)
    th(46) = 8.0e-9_dp*(2.0_dp*real(ka,dp)**2*real(naux,dp) + 6.0_dp*real(natm,dp)*real(naux,dp)*tol &
         + 45.0_dp*real(natm,dp)*real(nao,dp)*real(ka,dp))
    th(47) = 1.0e-9_dp*free_memory()
    if (th(47) > 0.0_dp .and. th(46) > 0.95_dp*th(47)) then
       ierr = 19
       return
    endif
    tol = 1.0e-8_dp
    if (opts(3) > 0.0_dp) tol = opts(3)
    tb = 5.0e5_dp
    if (opts(2) > 0.0_dp) tb = opts(2)
    tb1 = 1.2e6_dp
    if (opts(5) > 0.0_dp) tb1 = opts(5)

    t0 = wall_time()
    call state_setup(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, naux, Lc, Fa, Fb, &
         opts(1) > 0.5_dp, tol, gam, cvec, gpq, D, W, npl, aimg, perr, dev, ierr)
    if (ierr /= 0) return
    call cint_set_second(cart_b)
    th(1) = wall_time() - t0

    ! terms with second derivatives of the integrals
    dum = 0.0_dp
    if (cx_f /= 0.0_dp) then
       call hess_3c(1_is, nao, naux, ka, Xy, gam, D, cvec, natm, npl, aimg, tb, parts(1,1,5), st)
    else
       call hess_3c(2_is, nao, naux, ka, Xy, dum, D, cvec, natm, npl, aimg, tb, parts(1,1,5), st)
    endif
    th(2) = st(8)
    th(3:6) = st(1:4)
    th(7) = st(5)
    th(8) = st(7)
    t0 = wall_time()
    call hess_2c(naux, gpq, natm, parts(1,1,6))
    th(9) = wall_time() - t0
    t0 = wall_time()
    call hess_1e(nao, D, W, natm, zc, parts(1,1,2), parts(1,1,3), parts(1,1,4), npl, aimg)
    call hess_nuc(natm, zc, parts(1,1,1))
    th(10) = wall_time() - t0
    if (npl > 1) then
       pl_stat(1) = real(npl,dp)
       do i = 2, 5
          call hess_project(natm, npl, sym_ops, aimg, parts(1,1,i))
       enddo
    endif

    ! first-order quantities in blocks of irreps; the petite list needs
    ! them (tensor in the SO basis)
    t0 = wall_time()
    call rb_set(nao, naux, Lc, ierr)
    if (ierr /= 0) then
       ierr = 11
       call cint_free()
       return
    endif
    th(20) = wall_time() - t0
    nsf = 1
    if (dfs_ready) nsf = npl
    if (cx_f /= 0.0_dp) then
       call hess_first(natm, cx_f, zc, Fa, Fb, gam, D, cvec, nsf, aimg, tb1, have_xc, own, opts(6) > 0.5_dp, w1, &
            parts(1,1,7), parts(1,1,8), parts(1,1,9), parts(1,1,10), qxc, exc, tx, th1)
    else
       call hess_first(natm, cx_f, zc, Fa, Fb, dum, D, cvec, nsf, aimg, tb1, have_xc, own, opts(6) > 0.5_dp, w1, &
            parts(1,1,7), parts(1,1,8), parts(1,1,9), parts(1,1,10), qxc, exc, tx, th1)
    endif
    th(11:19) = th1(1:9)
    if (have_xc) then
       th(22) = th1(10)
       nt = 1
       !$ nt = omp_get_max_threads()
       th(23:27) = tx/real(nt,dp)
       th(28) = abs(exc - ecomp(5))
       if (th(28) > tol) ierr = 14
       if (gskel) call hess_project(natm, sym_nop, sym_ops, sym_aimg, parts(1,1,13))
    endif

    ! linear equations: Fock matrices and exchange tensor
    t0 = wall_time()
    allocate(eps(ka,ka))
    call rb_multipliers(nao, ka, Fa, Fb, eps)
    call resp_set(cx_f, Fa, Fb, Sm, eps, 0.5_dp*free_memory())
    th(21) = wall_time() - t0
    deallocate(eps)
    tolh = 1.0e-4_dp
    if (opts(7) > 0.0_dp) tolh = opts(7)
    maxit = 30
    if (opts(8) > 0.5_dp) maxit = nint(opts(8))
    rx_flops = 0.0_dp
    t0 = wall_time()
    call cphf_set(i)
    if (i /= 0) ierr = 18
    if (ierr == 0) then
       ! the field as three more vectors
       if (nfield == 3) then
          call field_add(dip)
       else
          call field_none()
       endif
       call cphf_solve(hf_n, hx_b, tolh, maxit, hx_z, e2, th(33:40))
       call hess_cartesian(natm, e2, parts(1,1,15))
       if (nfield == 3) call field_results(natm, zc, D, dip(1,1,4), e2, dmu, polar)
       th(29:30) = cp_time(1:2)
       th(31) = wall_time() - t0 - cp_time(1) - cp_time(2)
       nt = 1
       !$ nt = omp_get_max_threads()
       th(41:44) = cp_xc/real(nt,dp)
       th(45) = 1.0e-9_dp*rx_flops
       if (opts(4) > 0.5_dp) then
          call hess_orbitals(natm, hx_b, x1)
       else
          call hess_first_orbitals()
          call hess_orbitals(natm, hx_z, x1)
       endif
    endif
    call cphf_free()
    call resp_free()

    call hess_free()
    call rb_free()
    if (allocated(gam)) deallocate(gam)
    deallocate(cvec, gpq, D, W, aimg)
    call cint_free()
    th(32) = wall_time() - tstart

  end subroutine scf_hessian

!######################################################################
! scf_first_order: first-order Fock matrices b(nao,ka,nvec) on the
! occupied orbitals for first-order orbitals z(nao,ka,nvec), of the state
! of the last scf_run (scf_cphf). ka: number of occupied orbitals, their
! order is that of the last Fock build (returned in x0(nao,ka)). opts(1):
! largest size in bytes of the kept tensor (mn|kl) (0: half of the free
! memory); opts(2): with the XC kernel (1/0). th: 1 orbital blocks, 2
! tensor, 3 products with it, 4 with the half-transformed tensor, 5
! Coulomb, 6 Fock matrices, 7: 1 if the tensor was kept, 8 XC kernel
! ierr 11, 13 as scf_gradient; 16: ka differs
!######################################################################
  subroutine scf_first_order(naux, Lc, Fa, Fb, ka, nvec, z, opts, x0, b, th, ierr) bind(c, name='scf_first_order')

    integer(is), intent(in)      :: naux, ka, nvec
    real(dp), intent(in), target :: Lc(naux,naux)
    real(dp), intent(in)         :: Fa(nao_f,nao_f), Fb(nao_f,nao_f), z(nao_f,ka,nvec), opts(4)
    real(dp), intent(out)        :: x0(nao_f,ka), b(nao_f,ka,nvec), th(8)
    integer(is), intent(out)     :: ierr
    real(dp), allocatable :: eps(:,:)
    real(dp) :: t0, eb

    th = 0.0_dp
    ierr = 0
    if (.not. op_set .or. .not. allocated(Xy) .or. ky_a < 1) then
       ierr = 11
    else if (naux /= naux_d) then
       ierr = 13
    else if (ka /= ky_a) then
       ierr = 16
    endif
    if (ierr /= 0) return
    t0 = wall_time()
    call rb_set(nao_f, naux, Lc, ierr)
    th(1) = wall_time() - t0
    allocate(eps(ka,ka))
    call rb_multipliers(nao_f, ka, Fa, Fb, eps)
    eb = opts(1)
    if (eb <= 0.0_dp) eb = 0.5_dp*free_memory()
    call resp_set(cx_f, Fa, Fb, Sm, eps, eb)
    x0 = Xy(:,1:ka)
    cp_time = 0.0_dp
    call cphf_ao(nvec, z, b, opts(2) > 0.5_dp .and. have_xc)
    th(2:6) = rs_time
    th(8) = cp_time(2)
    if (rs_incore .and. cx_f /= 0.0_dp) th(7) = 1.0_dp
    call resp_free()
    call rb_free()
    deallocate(eps)

  end subroutine scf_first_order

!######################################################################
! scf_dfgrad_fam: 3-centre and 2-centre DF gradient terms of nvec
! three-index densities (stateless; the libcint arrays as in
! scf_gradient). vform(v):
!   1  Gamma^P = X gam^P X^T, X(nao,ka), gam(ka,ka,naux,i) (i-th of form 1)
!   2  Gamma^P = Dm c_P, Dm(nao,nao,i), cv(naux,i) (i-th of form 2)
!   3  Gamma^P = L^P R^T + R L^P^T with the columns kptr(v)+1..kptr(v+1)
!      of Lf(nao,ktot,naux) and Rf(nao,ktot)
! g3(3,natm,v) = sc(v) [-sum_{m in A} + sum_{P in A}] (grad m n|P) Gamma^P_mn
! g2(3,natm,v) = sum_{P in A} (grad P|Q) gpq(P,Q,v), gpq symmetric
! opts(1): tile bytes (0: default). tg as the statistics of grad_3c
! (1 libcint, 2 tiles, 3 contraction, 4 values, 5 tasks, 6 tiles, 7
! largest tile, 8 wall), 9: 2-centre wall, 10: integral values of the
! full list, 11: operations of the petite list (1: full list).
! ierr 12: arrays
!######################################################################
  subroutine scf_dfgrad_fam(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, cart, nao, naux, &
       nvec, vform, sc, ka, X, gam, Dm, cv, kptr, Lf, Rf, gpq, opts, g3, g2, tg, ierr) &
       bind(c, name='scf_dfgrad_fam')

    integer(is), intent(in)     :: natm, natm_c, nbas_c, nenv_c, nbas_ao, nao, naux, nvec, ka
    integer(is), intent(in)     :: atm_c(6,natm_c), bas_c(8,nbas_c), vform(nvec), kptr(nvec+1)
    logical(c_bool), intent(in) :: cart
    real(dp), intent(in)        :: env_c(nenv_c), sc(nvec), X(*), gam(*), Dm(*), cv(*), Lf(*), Rf(*)
    real(dp), intent(in)        :: gpq(naux,naux,nvec), opts(4)
    real(dp), intent(out)       :: g3(3,natm,nvec), g2(3,natm,nvec), tg(16)
    integer(is), intent(out)    :: ierr
    integer(is) :: one(1)

    one = 1
    call dfgrad_work(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, cart, nao, naux, &
         nvec, vform, sc, ka, X, gam, Dm, cv, kptr, Lf, Rf, gpq, opts, 1_is, one, g3, g2, tg, ierr)

  end subroutine scf_dfgrad_fam

!######################################################################
! scf_dfgrad_sym: scf_dfgrad_fam with the petite list for the 3-centre
! term: simg(natm,nsym) are the images of the atoms under a group of
! operations (the identity first; libsym's table of the point group or
! of a subgroup) under which all the three-index densities are totally
! symmetric. g3 is then the weighted sum over the symmetry-unique atom
! triples: its projection onto the vectors that are totally symmetric
! under the operations (by the caller) is the term of the full list. Of
! the aux index of gam, cv and Lf only the functions on atoms that are
! the smallest of their images are read. g2 is the complete 2-centre
! term. ierr 20: simg is not such a table
!######################################################################
  subroutine scf_dfgrad_sym(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, cart, nao, naux, &
       nvec, vform, sc, ka, X, gam, Dm, cv, kptr, Lf, Rf, gpq, opts, nsym, simg, g3, g2, tg, ierr) &
       bind(c, name='scf_dfgrad_sym')

    integer(is), intent(in)     :: natm, natm_c, nbas_c, nenv_c, nbas_ao, nao, naux, nvec, ka, nsym
    integer(is), intent(in)     :: atm_c(6,natm_c), bas_c(8,nbas_c), vform(nvec), kptr(nvec+1), simg(natm,*)
    logical(c_bool), intent(in) :: cart
    real(dp), intent(in)        :: env_c(nenv_c), sc(nvec), X(*), gam(*), Dm(*), cv(*), Lf(*), Rf(*)
    real(dp), intent(in)        :: gpq(naux,naux,nvec), opts(4)
    real(dp), intent(out)       :: g3(3,natm,nvec), g2(3,natm,nvec), tg(16)
    integer(is), intent(out)    :: ierr
    integer(is) :: ie

    ie = 1
    if (natm >= 1 .and. nsym >= 1) call sym_check_images(natm, nsym, simg, ie)
    if (ie /= 0) then
       ierr = 20
       tg = 0.0_dp
       g3 = 0.0_dp
       g2 = 0.0_dp
       return
    endif
    call dfgrad_work(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, cart, nao, naux, &
         nvec, vform, sc, ka, X, gam, Dm, cv, kptr, Lf, Rf, gpq, opts, nsym, simg, g3, g2, tg, ierr)

  end subroutine scf_dfgrad_sym

  subroutine dfgrad_work(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, cart, nao, naux, &
       nvec, vform, sc, ka, X, gam, Dm, cv, kptr, Lf, Rf, gpq, opts, nsym, simg, g3, g2, tg, ierr)

    integer(is), intent(in)     :: natm, natm_c, nbas_c, nenv_c, nbas_ao, nao, naux, nvec, ka, nsym
    integer(is), intent(in)     :: atm_c(6,natm_c), bas_c(8,nbas_c), vform(nvec), kptr(nvec+1), simg(natm,*)
    logical(c_bool), intent(in) :: cart
    real(dp), intent(in)        :: env_c(nenv_c), sc(nvec), X(*), gam(*), Dm(*), cv(*), Lf(*), Rf(*)
    real(dp), intent(in)        :: gpq(naux,naux,nvec), opts(4)
    real(dp), intent(out)       :: g3(3,natm,nvec), g2(3,natm,nvec), tg(16)
    integer(is), intent(out)    :: ierr
    logical     :: lcart
    integer(is) :: ie
    real(dp)    :: st(10), t0

    ierr = 0
    tg = 0.0_dp
    g3 = 0.0_dp
    g2 = 0.0_dp
    lcart = cart
    call cint_set(natm, natm_c, nbas_c, nenv_c, atm_c, bas_c, env_c, nbas_ao, lcart, nao, naux, ie)
    if (ie /= 0) then
       ierr = 12
       call cint_free()
       return
    endif
    tile_bytes = 5.0e5_dp
    if (opts(1) > 0.0_dp) tile_bytes = opts(1)
    call grad_3c(nvec, vform, sc, nao, naux, ka, X, gam, Dm, cv, kptr, Lf, Rf, natm, g3, st, nsym, simg)
    tg(1:8) = st(1:8)
    tg(10:11) = st(9:10)
    t0 = wall_time()
    call grad_2c(nvec, naux, gpq, natm, g2)
    tg(9) = wall_time() - t0
    call cint_free()

  end subroutine dfgrad_work

!######################################################################
! scf_onegrad: kinetic, nuclear attraction and overlap gradient terms
! of nvec densities D(nao,nao,v) and energy-weighted densities
! W(nao,nao,v), and the nuclear repulsion gradient gn (stateless; atm,
! bas, env: the AO basis in libcint arrays). ierr 12: arrays
!######################################################################
  subroutine scf_onegrad(natm, nbas, nenv, atm, bas, env, cart, nao, nvec, D, W, zc, gk, gv, go, gn, ierr) &
       bind(c, name='scf_onegrad')

    integer(is), intent(in)     :: natm, nbas, nenv, nao, nvec
    integer(is), intent(in)     :: atm(6,natm), bas(8,nbas)
    logical(c_bool), intent(in) :: cart
    real(dp), intent(in)        :: env(nenv), D(nao,nao,nvec), W(nao,nao,nvec), zc(natm)
    real(dp), intent(out)       :: gk(3,natm,nvec), gv(3,natm,nvec), go(3,natm,nvec), gn(3,natm)
    integer(is), intent(out)    :: ierr
    integer(is) :: one(1)

    one = 1
    call onegrad_work(natm, nbas, nenv, atm, bas, env, cart, nao, nvec, D, W, zc, 1_is, one, gk, gv, go, gn, ierr)

  end subroutine scf_onegrad

!######################################################################
! scf_onegrad_sym: scf_onegrad with the petite list: simg(natm,nsym) are
! the images of the atoms under a group of operations (as in
! scf_dfgrad_sym) under which all D and W are totally symmetric. gk, gv
! and go are then weighted sums over the symmetry-unique atom pairs and
! triples, to be projected by the caller; gn is complete.
! ierr 20: simg is not such a table
!######################################################################
  subroutine scf_onegrad_sym(natm, nbas, nenv, atm, bas, env, cart, nao, nvec, D, W, zc, nsym, simg, &
       gk, gv, go, gn, ierr) bind(c, name='scf_onegrad_sym')

    integer(is), intent(in)     :: natm, nbas, nenv, nao, nvec, nsym
    integer(is), intent(in)     :: atm(6,natm), bas(8,nbas), simg(natm,*)
    logical(c_bool), intent(in) :: cart
    real(dp), intent(in)        :: env(nenv), D(nao,nao,nvec), W(nao,nao,nvec), zc(natm)
    real(dp), intent(out)       :: gk(3,natm,nvec), gv(3,natm,nvec), go(3,natm,nvec), gn(3,natm)
    integer(is), intent(out)    :: ierr
    integer(is) :: ie

    ie = 1
    if (natm >= 1 .and. nsym >= 1) call sym_check_images(natm, nsym, simg, ie)
    if (ie /= 0) then
       ierr = 20
       gk = 0.0_dp; gv = 0.0_dp; go = 0.0_dp; gn = 0.0_dp
       return
    endif
    call onegrad_work(natm, nbas, nenv, atm, bas, env, cart, nao, nvec, D, W, zc, nsym, simg, gk, gv, go, gn, ierr)

  end subroutine scf_onegrad_sym

  subroutine onegrad_work(natm, nbas, nenv, atm, bas, env, cart, nao, nvec, D, W, zc, nsym, simg, &
       gk, gv, go, gn, ierr)

    integer(is), intent(in)     :: natm, nbas, nenv, nao, nvec, nsym
    integer(is), intent(in)     :: atm(6,natm), bas(8,nbas), simg(natm,*)
    logical(c_bool), intent(in) :: cart
    real(dp), intent(in)        :: env(nenv), D(nao,nao,nvec), W(nao,nao,nvec), zc(natm)
    real(dp), intent(out)       :: gk(3,natm,nvec), gv(3,natm,nvec), go(3,natm,nvec), gn(3,natm)
    integer(is), intent(out)    :: ierr
    logical     :: lcart
    integer(is) :: ie

    ierr = 0
    gk = 0.0_dp; gv = 0.0_dp; go = 0.0_dp; gn = 0.0_dp
    lcart = cart
    call cint_set(natm, natm, nbas, nenv, atm, bas, env, nbas, lcart, nao, 0_is, ie)
    if (ie /= 0) then
       ierr = 12
       call cint_free()
       return
    endif
    call grad_1e(nvec, nao, D, W, natm, zc, gk, gv, go, nsym, simg)
    call grad_nuc(natm, zc, gn)
    call cint_free()

  end subroutine onegrad_work

!######################################################################
! scf_xcgrad: XC gradient terms of the densities D_a = X X^T,
! D_b = X_c X_c^T of X(nao,ka) = [closed | open] with kb closed columns
! (nspin = 1: D = 2 X X^T) on the grid xyz(3,ng), w(ng), for the
! functional (ids, fam, coefs as in scf_set_operator; LDA, GGA):
! defix(3,natm) fixed grid, detr(3,natm) translation of the grid points
! with their atoms own(ng) (1-based, 0: none), q(ng) = rho exc for the
! weight response, exc = E_xc, ts as grad_xc. Needs the basis
! (scf_set_basis); replaces the grid and the functional of the library
! and releases them (not for use inside an SCF session).
! ierr 3: no basis or nao differs; 5: functional
!######################################################################
  subroutine scf_xcgrad(nao, ka, kb, X, nfunc, ids, fam, coefs, nspin, natm, ng, xyz, w, own, &
       defix, detr, q, exc, ts, ierr) bind(c, name='scf_xcgrad')

    integer(is), intent(in)  :: nao, ka, kb, nfunc, nspin, natm, ng
    integer(is), intent(in)  :: ids(nfunc), fam(nfunc), own(ng)
    real(dp), intent(in)     :: X(nao,ka), coefs(nfunc), xyz(3,ng), w(ng)
    real(dp), intent(out)    :: defix(3,natm), detr(3,natm), q(ng), exc, ts(4)
    integer(is), intent(out) :: ierr
    integer(is) :: ie

    ierr = 0
    defix = 0.0_dp; detr = 0.0_dp; q = 0.0_dp; exc = 0.0_dp; ts = 0.0_dp
    if (nbas_b == 0 .or. nao /= nao_b) then
       ierr = 3
       return
    endif
    call xc_setup(nfunc, ids, fam, coefs, nspin, ie)
    if (ie /= 0 .or. nfunc < 1) then
       call xc_release()
       ierr = 5
       return
    endif
    call grid_set_points(ng, xyz, w)
    call grad_xc(nao, ka, kb, X, natm, own, defix, detr, q, exc, ts)
    call grid_free()
    call xc_release()

  end subroutine scf_xcgrad

!######################################################################
! scf_timings: J, K (s), K flops, XC passes (s), AO cache fill (s), flops
! of one V product over the grid, significant-AO fraction, V cost
! fraction, diagonalisations, matrix work, SCF total, grid points,
! blocks, AO cache used (1/0), max significant AOs per block
!######################################################################
  subroutine scf_timings(t) bind(c, name='scf_timings')
    real(dp), intent(out) :: t(16)
    t = 0.0_dp
    t(1)  = time_j
    t(2)  = time_k
    t(3)  = flop_k
    t(4)  = time_xcpass
    t(5)  = time_aofill
    t(6)  = flop_xc
    t(7)  = frac_sig
    t(8)  = cost_sig
    t(9)  = time_diag
    t(10) = time_mat
    t(11) = time_total
    t(12) = real(ngrid, dp)
    t(13) = real(nblk, dp)
    t(14) = merge(1.0_dp, 0.0_dp, cached)
    t(15) = real(nsigmax, dp)
    t(16) = time_y
  end subroutine scf_timings

!######################################################################
! scf_sym_stats: seconds in the projections and the start test, number
! of projected matrices, skeleton grid (1/0), largest part of an open
! orbital outside its irrep (scf_fock_eval only: zero by construction
! in scf_run), largest deviation of the start density from its totally
! symmetric projection, group code, operations
!######################################################################
  subroutine scf_sym_stats(t) bind(c, name='scf_sym_stats')
    real(dp), intent(out) :: t(8)
    t = 0.0_dp
    t(1) = time_sym
    t(2) = real(sym_nproj, dp)
    t(3) = merge(1.0_dp, 0.0_dp, gskel)
    t(4) = sym_resid
    t(5) = sym_start_dev
    t(6) = real(sym_code, dp)
    t(7) = real(sym_nop, dp)
  end subroutine scf_sym_stats

!######################################################################
! scf_petite_stats: the petite list of the last scf_gradient: operations
! used (0: full lists), integral values of the full list of the 3-centre
! term, values made, deviations of the density and of the
! energy-weighted density from their totally symmetric projections,
! densities not symmetric and full lists used (1/0), aux tiles kept,
! petite list asked for (1/0), largest part of an occupied orbital
! outside its irrep
!######################################################################
  subroutine scf_petite_stats(t) bind(c, name='scf_petite_stats')
    real(dp), intent(out) :: t(10)
    t = pl_stat
  end subroutine scf_petite_stats

  subroutine scf_xc_subtimers(t) bind(c, name='scf_xc_subtimers')
    real(dp), intent(out) :: t(6)
    t = tsub
  end subroutine scf_xc_subtimers

  subroutine scf_reset_timings() bind(c, name='scf_reset_timings')
    time_j = 0.0_dp; time_k = 0.0_dp; flop_k = 0.0_dp; time_y = 0.0_dp
    time_xcpass = 0.0_dp; time_diag = 0.0_dp; time_mat = 0.0_dp; time_total = 0.0_dp
    tsub = 0.0_dp
    time_sym = 0.0_dp; sym_nproj = 0; sym_resid = 0.0_dp; sym_start_dev = 0.0_dp
  end subroutine scf_reset_timings

!######################################################################
! scf_free: release everything
!######################################################################
  subroutine scf_free() bind(c, name='scf_free')
    call scf_free_session()
    call df_free()
    call sym_release()
  end subroutine scf_free

!######################################################################
! scf_free_session: everything but the DF tensor of scf_df_build and the
! tables of the group, which scf_df_mo and scf_df_get still need; they
! are released by scf_free or by the next scf_set_operator
!######################################################################
  subroutine scf_free_session() bind(c, name='scf_free_session')
    call grid_free()
    call gto_free()
    if (dfs_ready) then
       call dfs_free_density()
    else
       call df_free()
       call sym_release()
    endif
    call fock_free()
    call xc_release()
    call solver_free()
    call cint_free()
    basis_stamp = ''
    op_set = .false.
  end subroutine scf_free_session

end module scf_interface
