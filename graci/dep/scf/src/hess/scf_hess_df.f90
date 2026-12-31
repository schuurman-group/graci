!**********************************************************************
! scf_hess_df: density-fitted two-electron terms of the nuclear Hessian
!
! Second derivatives of the integrals (hess_3c, hess_2c). With the
! densities of the gradient (scf_grad_df),
!   sum (mn|P)^xy Gamma^P_mn - 1/2 sum (P|Q)^xy gamma_PQ,
! contracted as the integrals are made. Translational invariance
! removes the derivatives on one centre; for a term with its functions
! i, j, P on the atoms A, B, C:
!   three atoms       (grad grad i j|P), (grad i grad j|P),
!                     (grad grad j i|P)              27 components
!   A = B             (i j|grad grad P)               9
!   A = C or B = C    (grad grad j i|P) or (grad grad i j|P)   9
!   one atom          none
!
! Work is split as in the gradient: tasks (aux tile T, AO block A), for
! every AO block B <= A the tile Gamma(n in B, m in A, P in T) by one
! dgemm, then the shell pairs (i in A, j in B), i >= j. libcint writes the
! 9 components of a shell pair with the whole aux tile into one buffer
! (nine columns of di dj nP values, some 50 kB), and one dgemv with the
! gathered piece of Gamma contracts them, so nothing larger than the
! second-level cache is touched between the integral and its use.
!
! Petite list: as in grad_3c, the weights of the atom triples come from
! libsym; the result is projected by the caller (hess_project).
!**********************************************************************
module scf_hess_df

  use scf_constants
  use scf_io
  use scf_cint
  use scf_sym, only: sym_lead_atoms, sym_triple_weights, sym_abort
  use scf_hess_1e, only: hess_add2, hess_add3
  use iso_c_binding
  !$ use omp_lib

  implicit none

  external :: dgemm, dgemv
  real(dp), external :: ddot
  private  :: dgemm, dgemv, ddot

contains

!######################################################################
! hess_3c: H(3,natm,3,natm) for one density of the form
!   form 1: Gamma^P = X gam^P X^T, X(nao,ka), gam(ka,ka,naux)
!   form 2: Gamma^P = D c_P, D(nao,nao), cv(naux)
! nsym, simg(natm,nsym): atom images of the petite list (nsym = 1: full
! list). tbytes: target size of the Gamma tiles of a thread. stat:
! libcint, tile and contraction times (averages over the threads),
! integral values made, tasks, tiles, largest tile, wall time
!######################################################################
  subroutine hess_3c(form, nao, naux, ka, X, gam, D, cv, natm, nsym, simg, tbytes, H, stat)

    integer(is), intent(in) :: form, nao, naux, ka, natm, nsym, simg(natm,nsym)
    real(dp), intent(in)    :: X(nao,ka), gam(ka,ka,*), D(nao,nao), cv(*), tbytes
    real(dp), intent(out)   :: H(3,natm,3,natm), stat(8)

    integer(is), allocatable :: t_s0(:), t_s1(:), t_off(:), t_n(:), t_atm(:), lead(:)
    real(dp), allocatable    :: hl(:,:,:,:), Gt(:), Ht(:), gg(:)
    real(dp), allocatable, target :: buf(:), cache(:)
    integer(is) :: nptmax, ntile, ntmax, ntask, it, tT, tA, nt, ie, n
    real(dp)    :: per, tl(4), tsum(4), t0

    t0 = wall_time()
    H = 0.0_dp
    stat = 0.0_dp

    per = 8.0_dp*real(ab_nmax,dp)*(real(ab_nmax,dp) + real(ka,dp))
    nptmax = max(1, int(tbytes/per))
    call cint_tiles(nptmax, ntile, ntmax, t_s0, t_s1, t_off, t_n, t_atm)

    ! petite list: only the tiles on lead atoms have representatives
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
    ntask = ntile*nab
    nt = 1
    !$ nt = omp_get_max_threads()
    tsum = 0.0_dp

    !$omp parallel private(it, tT, tA, hl, buf, cache, Gt, Ht, gg, tl)
    call blas_sequential()
    allocate(hl(3,natm,3,natm), buf(9*shmax_ao*shmax_ao*ntmax), cache(ncache3), Gt(ab_nmax*ab_nmax*ntmax), &
         Ht(ka*ab_nmax*ntmax), gg(shmax_ao*shmax_ao*ntmax))
    hl = 0.0_dp
    tl = 0.0_dp
    !$omp do schedule(dynamic,1)
    do it = 1, ntask
       tT = (it-1)/nab + 1
       tA = nab - mod(it-1, nab)
       call task(tT, tA, Gt, Ht, buf, cache, gg, hl, tl)
    enddo
    !$omp end do
    !$omp critical (hess3c_sum)
    H = H + hl
    tsum = tsum + tl
    !$omp end critical (hess3c_sum)
    deallocate(hl, buf, cache, Gt, Ht, gg)
    call blas_restore()
    !$omp end parallel

    stat(1:3) = tsum(1:3)/real(nt,dp)
    stat(4) = tsum(4)
    stat(5) = real(ntask,dp)
    stat(6) = real(ntile,dp)
    stat(7) = real(ntmax,dp)
    stat(8) = wall_time() - t0
    deallocate(t_s0, t_s1, t_off, t_n, t_atm)

  contains

    ! one task: aux tile tT1, AO block tA1, all AO blocks tB <= tA1
    subroutine task(tT1, tA1, Gt1, Ht1, buf1, cache1, gg1, hl1, tl1)
      integer(is), intent(in) :: tT1, tA1
      real(dp), intent(inout) :: Gt1(*), Ht1(*), gg1(*), hl1(3,natm,3,natm), tl1(4)
      real(dp), intent(inout), target :: buf1(*), cache1(*)
      integer(is) :: nA, nP, a0, p0, atA, atB, atT, tB, nB, b0, w(nab), ie1
      real(dp)    :: w0
      logical     :: half

      nA = ab_n(tA1); a0 = ab_off(tA1); atA = ab_atm(tA1)
      nP = t_n(tT1); p0 = t_off(tT1); atT = t_atm(tT1)
      w(1:tA1) = 1
      if (nsym > 1) then
         call sym_triple_weights(natm, nsym, simg, 0_is, atT, atA, tA1, ab_atm, w, ie1)
         if (ie1 /= 0) call sym_abort('sym_triple_weights', ie1)
      endif
      half = .false.
      do tB = 1, tA1
         atB = ab_atm(tB)
         if (w(tB) == 0 .or. (atA == atT .and. atB == atT)) cycle
         nB = ab_n(tB); b0 = ab_off(tB)
         w0 = wall_time()
         if (form == 1) then
            if (.not. half) call half_occ(nA, nP, a0, p0, Ht1)
            half = .true.
            ! Gamma(n, m, P) = sum_l X(n,l) H(l, m, P)
            call dgemm('N', 'N', nB, nA*nP, ka, 1.0_dp, X(b0+1,1), nao, Ht1, ka, 0.0_dp, Gt1, nB)
         else
            call tile_r1(nB, nA, nP, b0, a0, p0, Gt1)
         endif
         tl1(2) = tl1(2) + wall_time() - w0
         call pairs(tA1, tB, tT1, nA, nB, nP, real(w(tB),dp), Gt1, buf1, cache1, gg1, hl1, tl1)
      enddo
    end subroutine task

    ! H(l, m, P) = sum_k gamma^P_lk X(m,k), m in the AO block
    subroutine half_occ(nA, nP, a0, p0, Hh)
      integer(is), intent(in) :: nA, nP, a0, p0
      real(dp), intent(out)   :: Hh(ka,nA,nP)
      integer(is) :: p
      do p = 1, nP
         call dgemm('N', 'T', ka, nA, ka, 1.0_dp, gam(1,1,p0+p), ka, X(a0+1,1), nao, 0.0_dp, Hh(1,1,p), ka)
      enddo
    end subroutine half_occ

    ! Gamma(n, m, P) = D(n,m) c_P
    subroutine tile_r1(nB, nA, nP, b0, a0, p0, Gm)
      integer(is), intent(in) :: nB, nA, nP, b0, a0, p0
      real(dp), intent(out)   :: Gm(nB,nA,nP)
      integer(is) :: p, a, b
      do p = 1, nP
         do a = 1, nA
            do b = 1, nB
               Gm(b,a,p) = cv(p0+p)*D(b0+b,a0+a)
            enddo
         enddo
      enddo
    end subroutine tile_r1

    ! shell pairs (i in tA1, j in tB); wt: weight of the atom triple
    subroutine pairs(tA1, tB, tT1, nA, nB, nP, wt, Gm, buf1, cache1, gg1, hl1, tl1)
      integer(is), intent(in) :: tA1, tB, tT1, nA, nB, nP
      real(dp), intent(in)    :: wt, Gm(nB,nA,nP)
      real(dp), intent(inout), target :: buf1(*), cache1(*)
      real(dp), intent(inout) :: gg1(*), hl1(3,natm,3,natm), tl1(4)
      integer(is) :: i, j, jend, di, dj, io, jo, n, p, a, b, q, atA, atB, atT
      real(dp)    :: f, tii(3,3), tij(3,3), tjj(3,3)
      logical     :: gi, gj

      atA = ab_atm(tA1); atB = ab_atm(tB); atT = t_atm(tT1)
      do i = ab_s0(tA1), ab_s1(tA1)
         di = shn(i)
         io = sho(i) - ab_off(tA1)
         jend = ab_s1(tB)
         if (tA1 == tB) jend = i
         do j = ab_s0(tB), jend
            dj = shn(j)
            jo = sho(j) - ab_off(tB)
            n  = dj*di*nP
            f  = 2.0_dp*wt
            if (i == j) f = wt
            ! layouts (i, j, P) and (j, i, P) of the density
            gi = atA == atB .or. atA /= atT
            gj = atA /= atB .and. atB /= atT
            if (gi) then
               q = 0
               do p = 1, nP
                  do b = 1, dj
                     do a = 1, di
                        q = q + 1
                        gg1(q) = Gm(jo+b,io+a,p)
                     enddo
                  enddo
               enddo
               if (atA == atB) then
                  call values(f3c_pp, opt3_pp, tT1, i, j, di, dj, nP, n, f, gg1, buf1, cache1, tl1, tii)
                  call hess_add2(natm, hl1, atA, atT, tii)
                  cycle
               endif
               call values(f3c_ii, opt3_ii, tT1, i, j, di, dj, nP, n, f, gg1, buf1, cache1, tl1, tii)
               if (atB == atT) then
                  call hess_add2(natm, hl1, atA, atT, tii)
                  cycle
               endif
               call values(f3c_ij, opt3_ij, tT1, i, j, di, dj, nP, n, f, gg1, buf1, cache1, tl1, tij)
            endif
            if (gj) then
               q = 0
               do p = 1, nP
                  do a = 1, di
                     do b = 1, dj
                        q = q + 1
                        gg1(q) = Gm(jo+b,io+a,p)
                     enddo
                  enddo
               enddo
               call values(f3c_ii, opt3_ii, tT1, j, i, dj, di, nP, n, f, gg1, buf1, cache1, tl1, tjj)
            endif
            if (atA == atT) then
               call hess_add2(natm, hl1, atB, atT, tjj)
            else
               call hess_add3(natm, hl1, atA, atB, atT, tii, tij, tjj)
            endif
         enddo
      enddo
    end subroutine pairs

    ! t(x,y) = f sum (component xy of the shells s1, s2 with the aux
    ! tile) g(m1, m2, P)
    subroutine values(fn, opt, tT1, s1, s2, d1, d2, nP, n, f, g, buf1, cache1, tl1, t)
      procedure(cint_fn)       :: fn
      type(c_ptr), intent(in)  :: opt
      integer(is), intent(in)  :: tT1, s1, s2, d1, d2, nP, n
      real(dp), intent(in)     :: f, g(n)
      real(dp), intent(inout), target :: buf1(*), cache1(*)
      real(dp), intent(inout)  :: tl1(4)
      real(dp), intent(out)    :: t(3,3)
      integer(is)    :: k, s, po, nzs, y, m, blk
      integer(c_int) :: dims(3), shls(3), nz
      real(dp)       :: v(9), w0, w1

      w0 = wall_time()
      blk = d1*d2
      dims(1) = d1; dims(2) = d2; dims(3) = nP
      shls(1) = s1 - 1; shls(2) = s2 - 1
      nzs = 0
      po = 0
      do k = t_s0(tT1), t_s1(tT1)
         s = cn_ao + k
         shls(3) = s - 1
         nz = fn(c_loc(buf1(po*blk+1)), dims, shls, catm, cn_atm, cbas, cn_bas, cenv, opt, c_loc(cache1))
         if (nz == 0) then
            do y = 0, 8
               buf1(y*n+po*blk+1:y*n+(po+shn(s))*blk) = 0.0_dp
            enddo
         endif
         nzs = nzs + nz
         po = po + shn(s)
      enddo
      w1 = wall_time()
      tl1(1) = tl1(1) + w1 - w0
      tl1(4) = tl1(4) + 9.0_dp*real(n,dp)
      t = 0.0_dp
      if (nzs == 0) return
      call dgemv('T', n, 9, f, buf1, n, g, 1, 0.0_dp, v, 1)
      do m = 1, 3
         do y = 1, 3
            t(m,y) = v(3*(m-1)+y)
         enddo
      enddo
      tl1(3) = tl1(3) + wall_time() - w1
    end subroutine values

  end subroutine hess_3c

!######################################################################
! hess_2c: -1/2 sum (P|Q)^xy gpq(P,Q), gpq symmetric, from (grad grad
! P|Q) over the unordered aux shell pairs on different atoms
!######################################################################
  subroutine hess_2c(naux, gpq, natm, H)

    integer(is), intent(in) :: naux, natm
    real(dp), intent(in)    :: gpq(naux,naux)
    real(dp), intent(out)   :: H(3,natm,3,natm)

    real(dp), allocatable         :: hl(:,:,:,:)
    real(dp), allocatable, target :: buf(:), cache(:)
    integer(is)    :: p, q, sp, sq, np, nq, op, oq, ap, aq, x, y, b, k
    integer(c_int) :: dims(2), shls(2), nz
    real(dp)       :: t(3,3), val

    H = 0.0_dp
    !$omp parallel private(hl, buf, cache, p, q, sp, sq, np, nq, op, oq, ap, aq, x, y, b, k, dims, shls, nz, t, val)
    call blas_sequential()
    allocate(hl(3,natm,3,natm), buf(9*shmax_ax*shmax_ax), cache(ncache2))
    hl = 0.0_dp
    !$omp do schedule(dynamic)
    do p = cn_ax, 2, -1
       sp = cn_ao + p
       np = shn(sp); op = sho(sp); ap = sha(sp)
       do q = 1, p-1
          sq = cn_ao + q
          aq = sha(sq)
          if (aq == ap) cycle
          nq = shn(sq); oq = sho(sq)
          dims(1) = np; dims(2) = nq
          shls(1) = sp - 1; shls(2) = sq - 1
          nz = f2c_ii(c_loc(buf), dims, shls, catm, cn_atm, cbas, cn_bas, cenv, c_null_ptr, c_loc(cache))
          if (nz == 0) cycle
          do x = 1, 3
             do y = 1, 3
                k = 3*(x-1) + y - 1
                val = 0.0_dp
                do b = 1, nq
                   val = val + ddot(np, buf(k*np*nq+(b-1)*np+1), 1, gpq(op+1,oq+b), 1)
                enddo
                t(x,y) = -val
             enddo
          enddo
          call hess_add2(natm, hl, ap, aq, t)
       enddo
    enddo
    !$omp end do
    !$omp critical (hess2c_sum)
    H = H + hl
    !$omp end critical (hess2c_sum)
    deallocate(hl, buf, cache)
    call blas_restore()
    !$omp end parallel

  end subroutine hess_2c

end module scf_hess_df
