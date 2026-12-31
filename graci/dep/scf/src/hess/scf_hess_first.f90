!**********************************************************************
! scf_hess_first: first-derivative integrals of the nuclear Hessian,
! contracted as they are made. For a displacement x (direction a of atom
! A; X the occupied orbitals, n_k their occupations, gamma^P_kl the
! three-index density in the occupied form, scf_grad_df)
!   g^x(m,k)  = n_k sum_n h^x_mn X_nk + sum_lP (m l|P)^x gamma^P_kl
!               - sum_nl S^x_mn X_nl eps_lk
!   t^x(P,kl) = (k l|P)^x - sum_Q (P|Q)^x d^Q_kl        (k >= l)
!   U^x(k,l)  = -1/2 (k| S^x |l)
! without exchange only the trace t^x(P) = sum_k n_k (k k|P)^x -
! sum_Q (P|Q)^x c_Q is made, and gamma^P_kl = c_P n_k delta_kl.
!
! 3-centre integrals (first_3c). (grad m n|P), m on atom A, n on any
! atom, P on atom C, moves with A (sign -) and with C (sign +), as
! (m n|P) and as (n m|P). For A = C both cancel: the task is skipped.
! Task = (aux tile T of atom C, atom A); for every AO block of A and
! every AO block B libcint writes I(m,n,P,a) into one tile, and
!   J(m,l,P,a) = sum_n I X_nl               one dgemm per P and a
!   S(n,k,a)   = sum_mP I (X gamma^P)_mk    one dgemm per P and a
! while it is in the second-level cache; then once per AO block of A
!   sum_lP J gamma^P_lk -> rows m of g,  X^T J -> (k l|P)^x .
! t^x of the atom A is written by this task only; that of the atom C is
! minus the sum over the other atoms (first_sum), so t needs neither
! locks nor private copies. g is private to the threads.
!
! Petite list (nsym > 1): the task uses the symmetry-unique ordered
! triples (C; A, B) with their weights from libsym. g and t are then
! skeletons: their contractions with coefficients of symmetry-adapted
! functions, orbitals and displacements whose product is totally
! symmetric are those of the complete quantities. Quantities that are
! made completely (overlap, kinetic energy) can be added to them. Of the
! aux functions only those on lead atoms occur in t (nql of them, at
! ql(P)); the 2-centre part, made for these P with all Q, takes the
! length of the orbit as its weight.
!**********************************************************************
module scf_hess_first

  use scf_constants
  use scf_io
  use scf_cint
  use scf_sym, only: sym_lead_atoms, sym_triple_weights, sym_abort
  use iso_c_binding
  !$ use omp_lib

  implicit none

  external :: dgemm, dgemv
  private  :: dgemm, dgemv

contains

!######################################################################
! first_3c: adds the 3-centre terms to g(nao,ka,3,natm) and t(nql,npt,
! 3,natm). exch: npt = ka(ka+1)/2 pairs k >= l at k(k-1)/2+l and
! gam(ka,ka,naux); else npt = 1 and D(nao,nao), cv(naux). occ(ka): n_k.
! tbytes: target size of the work arrays of a thread. stat: libcint and
! contraction times (averages over the threads), integral values, tasks,
! largest tile, wall time
!######################################################################
  subroutine first_3c(exch, nao, naux, ka, X, occ, gam, D, cv, natm, nsym, simg, nql, ql, npt, tbytes, t, g, stat)

    logical, intent(in)     :: exch
    integer(is), intent(in) :: nao, naux, ka, natm, nsym, simg(natm,nsym), nql, ql(naux), npt
    real(dp), intent(in)    :: X(nao,ka), occ(ka), gam(ka,ka,*), D(nao,nao), cv(naux), tbytes
    real(dp), intent(inout) :: t(nql,npt,3,natm), g(nao,ka,3,natm)
    real(dp), intent(out)   :: stat(8)

    integer(is), allocatable :: t_s0(:), t_s1(:), t_off(:), t_n(:), t_atm(:), lead(:)
    real(dp), allocatable    :: g1(:,:,:,:), J(:), Gh(:), gt(:), Sb(:), Qs(:), Xn(:,:)
    real(dp), allocatable, target :: buf(:), cache(:)
    integer(is) :: nptmax, ntile, ntmax, ntask, it, nt, ie, n, k, a
    real(dp)    :: per, tl(3), tsum(3), t0

    t0 = wall_time()
    stat = 0.0_dp
    per = 8.0_dp*(3.0_dp*real(ab_nmax,dp)**2)
    if (exch) per = per + 8.0_dp*(4.0_dp*real(ab_nmax,dp)*real(ka,dp) + 4.0_dp*real(ka,dp)**2)
    nptmax = max(1, int(tbytes/per))
    call cint_tiles(nptmax, ntile, ntmax, t_s0, t_s1, t_off, t_n, t_atm)
    if (nsym > 1) then
       allocate(lead(natm))
       call sym_lead_atoms(natm, nsym, simg, lead, ie)
       if (ie /= 0) call sym_abort('sym_lead_atoms', ie)
       n = 0
       do it = 1, ntile
          if (lead(t_atm(it)) == 0) cycle
          n = n + 1
          t_s0(n) = t_s0(it); t_s1(n) = t_s1(it); t_off(n) = t_off(it)
          t_n(n) = t_n(it); t_atm(n) = t_atm(it)
       enddo
       ntile = n
       ntmax = 1
       if (ntile > 0) ntmax = maxval(t_n(1:ntile))
       deallocate(lead)
    endif
    ntask = ntile*natm
    nt = 1
    !$ nt = omp_get_max_threads()
    tsum = 0.0_dp
    ! orbitals times their occupations (without exchange)
    allocate(Xn(nao,ka))
    do k = 1, ka
       Xn(:,k) = occ(k)*X(:,k)
    enddo

    !$omp parallel private(it, g1, J, Gh, gt, Sb, Qs, buf, cache, tl, a)
    call blas_sequential()
    allocate(g1(nao,ka,3,natm), buf(3*ab_nmax*ab_nmax*ntmax), cache(ncache3), Sb(max(ab_nmax*ka*3,3*ab_nmax**2)))
    if (exch) then
       allocate(J(3*ab_nmax*ka*ntmax), Gh(ab_nmax*ka*ntmax), gt(ka*ka*ntmax), Qs(3*ka*ka*ntmax))
    else
       allocate(J(ab_nmax*ab_nmax), Gh(1), gt(1), Qs(3*ntmax))
    endif
    g1 = 0.0_dp
    tl = 0.0_dp
    !$omp do schedule(dynamic,1)
    do it = 1, ntask
       call task((it-1)/natm + 1, mod(it-1, natm) + 1, buf, J, Gh, gt, Sb, Qs, cache, g1, tl)
    enddo
    !$omp end do
    !$omp critical (first3c_sum)
    g = g + g1
    tsum = tsum + tl
    !$omp end critical (first3c_sum)
    deallocate(g1, buf, cache, J, Gh, gt, Sb, Qs)
    call blas_restore()
    !$omp end parallel

    stat(1:2) = tsum(1:2)/real(nt,dp)
    stat(3) = tsum(3)
    stat(4) = real(ntask,dp)
    stat(5) = real(ntmax,dp)
    stat(6) = wall_time() - t0
    deallocate(t_s0, t_s1, t_off, t_n, t_atm, Xn)

  contains

    ! aux tile tT (atom C), derivative on the functions of atom A
    subroutine task(tT, A, It1, J1, Gh1, gt1, Sb1, Qs1, cache1, g2, tl1)
      integer(is), intent(in) :: tT, A
      real(dp), intent(inout), target :: It1(*), cache1(*)
      real(dp), intent(inout) :: J1(*), Gh1(*), gt1(ka,*), Sb1(*), Qs1(*), g2(nao,ka,3,natm), tl1(3)
      integer(is) :: C, nP, p0, w(nab), iA, iB, nA, nB, ie1, nzs, p, k1, l1
      real(dp)    :: w0

      C = t_atm(tT)
      if (A == C) return
      nP = t_n(tT); p0 = t_off(tT)
      w = 1
      if (nsym > 1) then
         call sym_triple_weights(natm, nsym, simg, 1_is, C, A, nab, ab_atm, w, ie1)
         if (ie1 /= 0) call sym_abort('sym_triple_weights', ie1)
         if (all(w == 0)) return
      endif
      if (exch) then
         ! gamma^P_lk as gt(l, P, k)
         do k1 = 1, ka
            do p = 1, nP
               do l1 = 1, ka
                  gt1(l1,(k1-1)*nP+p) = gam(l1,k1,p0+p)
               enddo
            enddo
         enddo
         Qs1(1:3*ka*ka*nP) = 0.0_dp
      else
         Qs1(1:3*nP) = 0.0_dp
      endif

      do iA = 1, nab
         if (ab_atm(iA) /= A) cycle
         nA = ab_n(iA)
         w0 = wall_time()
         if (exch) then
            do p = 1, nP
               call dgemm('N', 'N', nA, ka, ka, 1.0_dp, X(ab_off(iA)+1,1), nao, gam(1,1,p0+p), ka, 0.0_dp, &
                    Gh1((p-1)*nA*ka+1), nA)
            enddo
            J1(1:3*nA*ka*nP) = 0.0_dp
         endif
         tl1(2) = tl1(2) + wall_time() - w0
         do iB = 1, nab
            if (w(iB) == 0) cycle
            nB = ab_n(iB)
            w0 = wall_time()
            call integrals(tT, iA, iB, nA, nB, nP, It1, cache1, nzs)
            tl1(1) = tl1(1) + wall_time() - w0
            tl1(3) = tl1(3) + 3.0_dp*real(nA*nB,dp)*real(nP,dp)
            if (nzs == 0) cycle
            w0 = wall_time()
            if (exch) then
               call half(real(w(iB),dp), A, C, ab_off(iB), nA, nB, nP, It1, Gh1, J1, Sb1, g2)
            else
               call trace(real(w(iB),dp), A, C, ab_off(iA), ab_off(iB), nA, nB, nP, cv(p0+1), It1, J1, Sb1, Qs1, g2)
            endif
            tl1(2) = tl1(2) + wall_time() - w0
         enddo
         if (exch) then
            w0 = wall_time()
            call rows(A, C, ab_off(iA), nA, nP, J1, gt1, Sb1, g2)
            call dgemm('T', 'N', ka, 3*ka*nP, nA, 1.0_dp, X(ab_off(iA)+1,1), nao, J1, nA, 1.0_dp, Qs1, ka)
            tl1(2) = tl1(2) + wall_time() - w0
         endif
      enddo
      w0 = wall_time()
      call store(A, nP, ql(p0+1)-1, Qs1)
      tl1(2) = tl1(2) + wall_time() - w0
    end subroutine task

    ! J += w I X, S = w I^T (X gamma); -S and +S into the rows n of g
    subroutine half(wt, A, C, b0, nA, nB, nP, It1, Gh1, J1, Sb1, g2)
      real(dp), intent(in)    :: wt
      integer(is), intent(in) :: A, C, b0, nA, nB, nP
      real(dp), intent(in)    :: It1(nA,nB,nP,3), Gh1(nA,ka,nP)
      real(dp), intent(inout) :: J1(nA,ka,nP,3), Sb1(nB,ka,3), g2(nao,ka,3,natm)
      integer(is) :: a1, p, k1, n1
      do a1 = 1, 3
         Sb1(:,:,a1) = 0.0_dp
         do p = 1, nP
            call dgemm('N', 'N', nA, ka, nB, wt, It1(1,1,p,a1), nA, X(b0+1,1), nao, 1.0_dp, J1(1,1,p,a1), nA)
            call dgemm('T', 'N', nB, ka, nA, wt, It1(1,1,p,a1), nA, Gh1(1,1,p), nA, 1.0_dp, Sb1(1,1,a1), nB)
         enddo
      enddo
      do a1 = 1, 3
         do k1 = 1, ka
            do n1 = 1, nB
               g2(b0+n1,k1,a1,A) = g2(b0+n1,k1,a1,A) - Sb1(n1,k1,a1)
               g2(b0+n1,k1,a1,C) = g2(b0+n1,k1,a1,C) + Sb1(n1,k1,a1)
            enddo
         enddo
      enddo
    end subroutine half

    ! rows m of g: R(m,k) = sum_lP J(m,l,P) gamma^P_lk
    subroutine rows(A, C, a0, nA, nP, J1, gt1, R, g2)
      integer(is), intent(in) :: A, C, a0, nA, nP
      real(dp), intent(in)    :: J1(nA,ka,nP,3), gt1(ka*nP,ka)
      real(dp), intent(inout) :: R(nA,ka), g2(nao,ka,3,natm)
      integer(is) :: a1, k1, m1
      do a1 = 1, 3
         call dgemm('N', 'N', nA, ka, ka*nP, 1.0_dp, J1(1,1,1,a1), nA, gt1, ka*nP, 0.0_dp, R, nA)
         do k1 = 1, ka
            do m1 = 1, nA
               g2(a0+m1,k1,a1,A) = g2(a0+m1,k1,a1,A) - R(m1,k1)
               g2(a0+m1,k1,a1,C) = g2(a0+m1,k1,a1,C) + R(m1,k1)
            enddo
         enddo
      enddo
    end subroutine rows

    ! without exchange: Ic = sum_P I c_P, its products with X, and the
    ! traces sum_mn I D_mn
    subroutine trace(wt, A, C, a0, b0, nA, nB, nP, c1, It1, Dt, Ic, Qs1, g2)
      real(dp), intent(in)    :: wt, c1(nP)
      integer(is), intent(in) :: A, C, a0, b0, nA, nB, nP
      real(dp), intent(in)    :: It1(nA*nB,nP,3)
      real(dp), intent(inout) :: Dt(nA*nB), Ic(nA,nB,3), Qs1(nP,3), g2(nao,ka,3,natm)
      integer(is) :: a1, m1, n1
      do n1 = 1, nB
         do m1 = 1, nA
            Dt((n1-1)*nA+m1) = D(a0+m1,b0+n1)
         enddo
      enddo
      do a1 = 1, 3
         call dgemv('T', nA*nB, nP, wt, It1(1,1,a1), nA*nB, Dt, 1, 1.0_dp, Qs1(1,a1), 1)
         call dgemv('N', nA*nB, nP, 1.0_dp, It1(1,1,a1), nA*nB, c1, 1, 0.0_dp, Ic(1,1,a1), 1)
         call dgemm('N', 'N', nA, ka, nB, -wt, Ic(1,1,a1), nA, Xn(b0+1,1), nao, 1.0_dp, g2(a0+1,1,a1,A), nao)
         call dgemm('N', 'N', nA, ka, nB,  wt, Ic(1,1,a1), nA, Xn(b0+1,1), nao, 1.0_dp, g2(a0+1,1,a1,C), nao)
         call dgemm('T', 'N', nB, ka, nA, -wt, Ic(1,1,a1), nA, Xn(a0+1,1), nao, 1.0_dp, g2(b0+1,1,a1,A), nao)
         call dgemm('T', 'N', nB, ka, nA,  wt, Ic(1,1,a1), nA, Xn(a0+1,1), nao, 1.0_dp, g2(b0+1,1,a1,C), nao)
      enddo
    end subroutine trace

    ! t of the atom A for the functions of the tile (rows q0+1..q0+nP)
    subroutine store(A, nP, q0, Qs1)
      integer(is), intent(in) :: A, nP, q0
      real(dp), intent(in)    :: Qs1(*)
      integer(is) :: a1, k1, l1, p, kl, o1, o2
      do a1 = 1, 3
         if (.not. exch) then
            do p = 1, nP
               t(q0+p,1,a1,A) = t(q0+p,1,a1,A) - 2.0_dp*Qs1((a1-1)*nP+p)
            enddo
            cycle
         endif
         kl = 0
         do k1 = 1, ka
            do l1 = 1, k1
               kl = kl + 1
               o1 = (a1-1)*ka*ka*nP + (l1-1)*ka + k1
               o2 = (a1-1)*ka*ka*nP + (k1-1)*ka + l1
               do p = 1, nP
                  t(q0+p,kl,a1,A) = t(q0+p,kl,a1,A) - Qs1(o1+(p-1)*ka*ka) - Qs1(o2+(p-1)*ka*ka)
               enddo
            enddo
         enddo
      enddo
    end subroutine store

    ! I(m,n,P,a) = (grad_a m n|P) for the AO blocks iA, iB and the tile
    subroutine integrals(tT, iA, iB, nA, nB, nP, It1, cache1, nzs)
      integer(is), intent(in)  :: tT, iA, iB, nA, nB, nP
      real(dp), intent(inout), target :: It1(nA,nB,nP,3), cache1(*)
      integer(is), intent(out) :: nzs
      integer(is)    :: i, j2, k1, s, io, jo, po, a1, p, n1
      integer(c_int) :: dims(3), shls(3), nz
      dims(1) = nA; dims(2) = nB; dims(3) = nP
      nzs = 0
      po = 0
      do k1 = t_s0(tT), t_s1(tT)
         s = cn_ao + k1
         shls(3) = s - 1
         do j2 = ab_s0(iB), ab_s1(iB)
            jo = sho(j2) - ab_off(iB)
            shls(2) = j2 - 1
            do i = ab_s0(iA), ab_s1(iA)
               io = sho(i) - ab_off(iA)
               shls(1) = i - 1
               nz = f3c_ip1(c_loc(It1(io+1,jo+1,po+1,1)), dims, shls, catm, cn_atm, cbas, cn_bas, cenv, opt3, &
                    c_loc(cache1))
               nzs = nzs + nz
               if (nz == 0) then
                  do a1 = 1, 3
                     do p = po+1, po+shn(s)
                        do n1 = jo+1, jo+shn(j2)
                           It1(io+1:io+shn(i),n1,p,a1) = 0.0_dp
                        enddo
                     enddo
                  enddo
               endif
            enddo
         enddo
         po = po + shn(s)
      enddo
    end subroutine integrals

  end subroutine first_3c

!######################################################################
! first_2c: t of the atom A /= C: - sum_{Q on A} (grad P|Q) d(Q,kl), P on
! the atom C (translational invariance gives the rest, first_sum).
! ql(P): rows of t (0: not kept); wq(natm): weights of the atoms C;
! dq(naux,npt)
!######################################################################
  subroutine first_2c(naux, npt, dq, natm, nql, ql, wq, t)

    integer(is), intent(in) :: naux, npt, natm, nql, ql(naux)
    real(dp), intent(in)    :: dq(naux,npt), wq(natm)
    real(dp), intent(inout) :: t(nql,npt,3,natm)

    integer(is), allocatable :: s0(:), s1(:), q0(:), qn(:)
    real(dp), allocatable, target :: V(:), cache(:)
    integer(is)    :: C, A, k, s, p, q, sp, sq, po, qo, it, a1, i, j
    integer(c_int) :: dims(2), shls(2), nz

    ! aux shells and functions of the atoms
    allocate(s0(natm), s1(natm), q0(natm), qn(natm))
    s0 = 1; s1 = 0; q0 = 0; qn = 0
    do k = 1, cn_ax
       s = cn_ao + k
       A = sha(s)
       if (qn(A) == 0) then
          s0(A) = k
          q0(A) = sho(s)
       endif
       s1(A) = k
       qn(A) = qn(A) + shn(s)
    enddo

    !$omp parallel private(V, cache, it, C, A, p, q, sp, sq, po, qo, dims, shls, nz, a1, i, j)
    call blas_sequential()
    allocate(V(3*maxval(qn)**2), cache(ncache2))
    !$omp do schedule(dynamic,1)
    do it = 0, natm*natm - 1
       C = it/natm + 1
       A = mod(it, natm) + 1
       if (A == C .or. qn(A) == 0 .or. qn(C) == 0) cycle
       if (ql(q0(C)+1) == 0) cycle
       dims(1) = qn(C); dims(2) = qn(A)
       do q = s0(A), s1(A)
          sq = cn_ao + q
          qo = sho(sq) - q0(A)
          do p = s0(C), s1(C)
             sp = cn_ao + p
             po = sho(sp) - q0(C)
             shls(1) = sp - 1; shls(2) = sq - 1
             nz = f2c_ip1(c_loc(V(qo*qn(C)+po+1)), dims, shls, catm, cn_atm, cbas, cn_bas, cenv, c_null_ptr, &
                  c_loc(cache))
             if (nz /= 0) cycle
             do a1 = 0, 2
                do j = qo, qo+shn(sq)-1
                   do i = po+1, po+shn(sp)
                      V((a1*qn(A)+j)*qn(C)+i) = 0.0_dp
                   enddo
                enddo
             enddo
          enddo
       enddo
       do a1 = 1, 3
          call dgemm('N', 'N', qn(C), npt, qn(A), -wq(C), V((a1-1)*qn(A)*qn(C)+1), qn(C), dq(q0(A)+1,1), naux, &
               1.0_dp, t(ql(q0(C)+1),1,a1,A), nql)
       enddo
    enddo
    !$omp end do
    deallocate(V, cache)
    call blas_restore()
    !$omp end parallel
    deallocate(s0, s1, q0, qn)

  end subroutine first_2c

!######################################################################
! first_sum: t of the atom C of an aux function = minus the sum over
! the other atoms (translational invariance)
!######################################################################
  subroutine first_sum(naux, npt, natm, nql, ql, t)

    integer(is), intent(in) :: naux, npt, natm, nql, ql(naux)
    real(dp), intent(inout) :: t(nql,npt,3,natm)

    integer(is) :: k, s, a1, kl, A, C, p0, p, n
    real(dp), allocatable :: v(:)

    n = max(1, nql)
    !$omp parallel private(kl, a1, v, A, k, s, C, p0, p)
    allocate(v(n))
    !$omp do collapse(2) schedule(static)
    do a1 = 1, 3
       do kl = 1, npt
          v = 0.0_dp
          do A = 1, natm
             do p = 1, nql
                v(p) = v(p) + t(p,kl,a1,A)
             enddo
          enddo
          do k = 1, cn_ax
             s = cn_ao + k
             p0 = ql(sho(s)+1)
             if (p0 == 0) cycle
             C = sha(s)
             do p = p0, p0+shn(s)-1
                t(p,kl,a1,C) = -v(p)
             enddo
          enddo
       enddo
    enddo
    !$omp end do
    deallocate(v)
    !$omp end parallel

  end subroutine first_sum

!######################################################################
! first_1e: one-electron terms. Overlap and kinetic energy completely:
! adds n_k T^x X_k - sum_l S^x X_l eps_lk to g and returns U(ka,ka,3,
! natm) = -1/2 X^T S^x X; nuclear attraction (charges zc) over the
! symmetry-unique ordered triples (nucleus; m, n): adds to g
!######################################################################
  subroutine first_1e(nao, ka, X, occ, eps, natm, zc, nsym, simg, g, U)

    integer(is), intent(in) :: nao, ka, natm, nsym, simg(natm,nsym)
    real(dp), intent(in)    :: X(nao,ka), occ(ka), eps(ka,ka), zc(natm)
    real(dp), intent(inout) :: g(nao,ka,3,natm)
    real(dp), intent(out)   :: U(ka,ka,3,natm)

    real(dp), allocatable :: Xn(:,:), Xe(:,:), g1(:,:,:,:), env(:), M(:,:), H(:)
    real(dp), allocatable, target :: V(:), cache(:)
    integer(is), allocatable :: s0(:), s1(:), f0(:), fn(:)
    integer(is) :: A, s, a1, nA, k, l, o, it, C, n, nmax, w(nab), ie, iB, j
    logical     :: any1

    allocate(Xn(nao,ka), Xe(nao,ka), s0(natm), s1(natm), f0(natm), fn(natm))
    do k = 1, ka
       Xn(:,k) = occ(k)*X(:,k)
    enddo
    call dgemm('N', 'N', nao, ka, ka, 1.0_dp, X, nao, eps, ka, 0.0_dp, Xe, nao)
    s0 = 1; s1 = 0; f0 = 0; fn = 0
    do s = 1, cn_ao
       A = sha(s)
       if (fn(A) == 0) then
          s0(A) = s
          f0(A) = sho(s)
       endif
       s1(A) = s
       fn(A) = fn(A) + shn(s)
    enddo
    nmax = maxval(fn)
    U = 0.0_dp

    !$omp parallel private(A, a1, nA, k, l, o, it, C, n, w, ie, iB, j, any1, g1, env, M, V, cache, H)
    call blas_sequential()
    allocate(V(3*nmax*nao), cache(ncache1), M(ka,ka), H(nmax*ka), env(cn_env), g1(nao,ka,3,natm))
    env = cenv
    g1 = 0.0_dp
    ! overlap and kinetic energy: the displacements of an atom belong to
    ! one task
    !$omp do schedule(dynamic,1)
    do A = 1, natm
       nA = fn(A)
       if (nA == 0) cycle
       call block1(f1e_kin, s0(A), s1(A), f0(A), nA, env, V, cache)
       do a1 = 1, 3
          o = (a1-1)*nA*nao + 1
          call dgemm('N', 'N', nA, ka, nao, -1.0_dp, V(o), nA, Xn, nao, 1.0_dp, g1(f0(A)+1,1,a1,A), nao)
          call dgemm('T', 'N', nao, ka, nA, -1.0_dp, V(o), nA, Xn(f0(A)+1,1), nao, 1.0_dp, g1(1,1,a1,A), nao)
       enddo
       call block1(f1e_ovl, s0(A), s1(A), f0(A), nA, env, V, cache)
       do a1 = 1, 3
          o = (a1-1)*nA*nao + 1
          call dgemm('N', 'N', nA, ka, nao, 1.0_dp, V(o), nA, Xe, nao, 1.0_dp, g1(f0(A)+1,1,a1,A), nao)
          call dgemm('T', 'N', nao, ka, nA, 1.0_dp, V(o), nA, Xe(f0(A)+1,1), nao, 1.0_dp, g1(1,1,a1,A), nao)
          call dgemm('N', 'N', nA, ka, nao, 1.0_dp, V(o), nA, X, nao, 0.0_dp, H, nA)
          call dgemm('T', 'N', ka, ka, nA, 1.0_dp, X(f0(A)+1,1), nao, H, nA, 0.0_dp, M, ka)
          do l = 1, ka
             do k = 1, ka
                U(k,l,a1,A) = 0.5_dp*(M(k,l) + M(l,k))
             enddo
          enddo
       enddo
    enddo
    !$omp end do
    ! nuclear attraction, nucleus C, derivative on the functions of A
    !$omp do schedule(dynamic,1)
    do it = 0, natm*natm - 1
       C = it/natm + 1
       A = mod(it, natm) + 1
       nA = fn(A)
       if (A == C .or. nA == 0 .or. zc(C) == 0.0_dp) cycle
       w = 1
       if (nsym > 1) then
          call sym_triple_weights(natm, nsym, simg, 1_is, C, A, nab, ab_atm, w, ie)
          if (ie /= 0) call sym_abort('sym_triple_weights', ie)
          if (all(w == 0)) cycle
       endif
       env(rinv_orig+1:rinv_orig+3) = cenv(catm(2,C)+1:catm(2,C)+3)
       call block1(f1e_rinv, s0(A), s1(A), f0(A), nA, env, V, cache, w)
       do a1 = 1, 3
          o = (a1-1)*nA*nao + 1
          call dgemm('N', 'N', nA, ka, nao, zc(C), V(o), nA, Xn, nao, 1.0_dp, g1(f0(A)+1,1,a1,A), nao)
          call dgemm('N', 'N', nA, ka, nao, -zc(C), V(o), nA, Xn, nao, 1.0_dp, g1(f0(A)+1,1,a1,C), nao)
          call dgemm('T', 'N', nao, ka, nA, zc(C), V(o), nA, Xn(f0(A)+1,1), nao, 1.0_dp, g1(1,1,a1,A), nao)
          call dgemm('T', 'N', nao, ka, nA, -zc(C), V(o), nA, Xn(f0(A)+1,1), nao, 1.0_dp, g1(1,1,a1,C), nao)
       enddo
    enddo
    !$omp end do
    !$omp critical (first1e_sum)
    g = g + g1
    !$omp end critical (first1e_sum)
    deallocate(V, cache, M, H, env, g1)
    call blas_restore()
    !$omp end parallel
    deallocate(Xn, Xe, s0, s1, f0, fn)

  contains

    ! V(m,n,a) = (grad_a m|O|n), m in the shells i0..i1, all n; wb: weights
    ! of the AO blocks of n (0: zeros)
    subroutine block1(fun, i0, i1, m0, nA1, env1, V1, cache1, wb)
      procedure(cint_fn)      :: fun
      integer(is), intent(in) :: i0, i1, m0, nA1
      integer(is), intent(in), optional :: wb(nab)
      real(dp), intent(inout) :: env1(*)
      real(dp), intent(inout), target :: V1(nA1,nao,3), cache1(*)
      integer(is)    :: ib, i, js, io, jo, a2, n1
      integer(c_int) :: dims(2), shls(2), nz
      real(dp)       :: f
      dims(1) = nA1; dims(2) = nao
      do ib = 1, nab
         f = 1.0_dp
         if (present(wb)) f = real(wb(ib),dp)
         do js = ab_s0(ib), ab_s1(ib)
            jo = sho(js)
            shls(2) = js - 1
            do i = i0, i1
               io = sho(i) - m0
               shls(1) = i - 1
               nz = 0
               if (f /= 0.0_dp) nz = fun(c_loc(V1(io+1,jo+1,1)), dims, shls, catm, cn_atm, cbas, cn_bas, env1, &
                    c_null_ptr, c_loc(cache1))
               if (nz /= 0 .and. f == 1.0_dp) cycle
               do a2 = 1, 3
                  do n1 = jo+1, jo+shn(js)
                     if (nz == 0) then
                        V1(io+1:io+shn(i),n1,a2) = 0.0_dp
                     else
                        V1(io+1:io+shn(i),n1,a2) = f*V1(io+1:io+shn(i),n1,a2)
                     endif
                  enddo
               enddo
            enddo
         enddo
      enddo
    end subroutine block1

  end subroutine first_1e

end module scf_hess_first
