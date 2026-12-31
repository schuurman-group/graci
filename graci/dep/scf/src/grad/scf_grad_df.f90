!**********************************************************************
! scf_grad_df: the two-electron part of density-fitted nuclear gradients
!   E_2 = sum (mn|P) Gamma^P_mn - 1/2 sum (P|Q) gamma_PQ
! from libcint integrals that are contracted as they are made and never
! stored.
!
! 3-centre term (grad_3c). Translational invariance,
!   (mn|grad P) = -(grad m n|P) - (m grad n|P),
! leaves only (grad m n|P): every call with the derivative on shell j
! gives v = sum (grad m n|P) Gamma^P_mn (m in j) and
!   g(atom of j) -= s v,   g(atom of P) += s v      (s = 2 for the SCF);
! calls with both on one atom are skipped (their terms cancel).
! Gamma^P is symmetric in the AOs and is given per vector in one of the
! forms
!   1  occupied form   Gamma^P = X gamma^P X^T, gamma^P (ka,ka) symmetric
!   2  rank one        Gamma^P = D c_P
!   3  factor families Gamma^P = L^P R^T + R L^P^T, L(nao,k,naux), R(nao,k)
! Work is split into tasks (aux tile T, AO block A): shells of one atom,
! a few tens of functions each. A task makes, for every AO block B <= A,
! the tile Gamma(n in B, m in A, P in T) of every vector by dgemm, then
! runs over the shell pairs (j in B, i in A): libcint writes (grad j i|T)
! and (grad i j|T) for the whole tile into a small buffer, and every
! vector takes three dot products with its gathered tile. One OpenMP
! region over the tasks (largest first within a tile), sequential BLAS in
! the threads, thread-private gradients. The tile size keeps the working
! set of a thread near tile_bytes.
!
! Petite list (grad_3c with the images of the atoms under a group of
! operations, for densities that are totally symmetric under it). The
! AO blocks and aux tiles are sets of shells of one atom, so a block
! pair of a task belongs to one atom triple (aux atom; unordered pair of
! AO atoms). libsym gives every task the weights of its triples: the
! size of the orbit for the representative of an orbit, 0 for the
! others, which are skipped. The aux atom is the first key of the
! order of the triples, so the tiles on atoms that are not the first of
! their orbit are dropped before the tasks are made. The result is the
! weighted sum over the representatives; its projection onto the
! totally symmetric vectors of the group (by the caller) is the sum
! over all triples.
!
! 2-centre term (grad_2c): (grad P|Q) is antisymmetric, so an unordered
! pair of aux shells on different atoms gives v = sum (grad P|Q) g_PQ,
!   g(atom of P) += v,   g(atom of Q) -= v          (g_PQ symmetric).
!
! For the SCF (grad_df_prepare) the occupied form comes from the slab
! Y^Q = B^Q X and j^Q that the last Fock build left in scf_df:
!   Z^Q = X^T Y^Q, c = L^-T j, d^P = sum_Q (L^-T)_PQ Z^Q,
!   gamma^P_kl = c_P n_k delta_kl - c_x w_kl d^P_kl,
!   gamma_PQ   = c_P c_Q - c_x sum_kl w_kl d^P_kl d^Q_kl,
! (with the tensor in the SO basis c and d come from scf_df_sym)
! with X = [closed | open], n_k = 2/1, w_kl = 2 for two closed orbitals,
! else 1, and L the Cholesky factor of (P|Q) used for the tensor B.
!**********************************************************************
module scf_grad_df

  use scf_constants
  use scf_io
  use scf_cint
  use scf_df, only: Yslab, Xy, jq_last, ky_a, ky_b, y_valid, df_half, bptr, npair_d
  use scf_df_sym, only: dfs_ready, dfs_fitted
  use scf_sym, only: sym_lead_atoms, sym_triple_weights, sym_abort
  use iso_c_binding
  !$ use omp_lib

  implicit none

  ! target size (bytes) of the Gamma tiles of one thread
  real(dp) :: tile_bytes = 5.0e5_dp

  external :: dgemm, dtrsm, dtrsv, dtrmv, dsyrk, dsyr
  real(dp), external :: ddot
  private  :: dgemm, dtrsm, dtrsv, dtrmv, dsyrk, dsyr, ddot

contains

!######################################################################
! grad_3c: g(3,natm,nvec) for nvec vectors; vform(v) = 1, 2 or 3 and
!   form 1: X(nao,ka), gam(ka,ka,naux,i) for the i-th vector of form 1
!   form 2: Dm(nao,nao,i), cv(naux,i) for the i-th vector of form 2
!   form 3: the columns kptr(v)+1..kptr(v+1) of Lf(nao,ktot,naux) and
!           Rf(nao,ktot), ktot = kptr(nvec+1)
! sc(v): the factor s. stat: libcint, tile and contraction times
! (averages over the threads), integral values made, tasks, tiles,
! largest tile, wall time, integral values of the full list, operations
! of the petite list (1: full list)
! nsym, simg(natm,nsym) (optional): petite list for the operations with
! the atom images simg (a table that libsym's sym_check_images accepts);
! g is then the weighted sum over the representative atom triples, to be
! projected by the caller onto the vectors that are totally symmetric
! under the operations. Of the aux index only the functions on atoms
! that are the smallest of their images are read (gam, cv, Lf).
!######################################################################
  subroutine grad_3c(nvec, vform, sc, nao, naux, ka, X, gam, Dm, cv, kptr, Lf, Rf, natm, g, stat, nsym, simg)

    integer(is), intent(in) :: nvec, vform(nvec), nao, naux, ka, kptr(nvec+1), natm
    real(dp), intent(in)    :: sc(nvec)
    real(dp), intent(in)    :: X(nao,*), gam(ka,ka,naux,*), Dm(nao,nao,*), cv(naux,*)
    real(dp), intent(in)    :: Lf(nao,max(kptr(nvec+1),1),*), Rf(nao,*)
    real(dp), intent(out)   :: g(3,natm,nvec), stat(10)
    integer(is), intent(in), optional :: nsym, simg(natm,*)

    integer(is), allocatable :: t_s0(:), t_s1(:), t_off(:), t_n(:), t_atm(:), vi(:)
    integer(is), allocatable :: sg(:,:), lead(:), nfa(:)
    real(dp), allocatable    :: gl(:,:,:), Gt(:), Ht(:), gg(:)
    real(dp), allocatable, target :: buf(:), cache(:)
    integer(is) :: n1, n2, v, nptmax, ntile, ntmax, ntask, it, tT, tA, nt, ns, ie, n
    real(dp)    :: per, tl(4), tsum(4), t0, vall
    logical     :: petite

    t0 = wall_time()
    g = 0.0_dp
    stat = 0.0_dp

    ! petite list: images of the atoms, atoms that lead representatives
    petite = .false.
    ns = 1
    if (present(nsym) .and. present(simg)) then
       if (nsym > 1) then
          petite = .true.
          ns = nsym
          allocate(sg(natm,ns), lead(natm))
          sg = simg(:,1:ns)
          call sym_lead_atoms(natm, ns, sg, lead, ie)
          if (ie /= 0) call sym_abort('sym_lead_atoms', ie)
       endif
    endif
    allocate(vi(nvec))
    n1 = 0; n2 = 0
    do v = 1, nvec
       vi(v) = 0
       if (vform(v) == 1) then
          n1 = n1 + 1
          vi(v) = n1
       else if (vform(v) == 2) then
          n2 = n2 + 1
          vi(v) = n2
       endif
    enddo
    ! tile size from the bytes of the Gamma and half-transformed tiles
    per = 8.0_dp*real(ab_nmax,dp)*(real(nvec,dp)*real(ab_nmax,dp) + real(n1,dp)*real(ka,dp))
    nptmax = max(1, int(tile_bytes/per))
    call cint_tiles(nptmax, ntile, ntmax, t_s0, t_s1, t_off, t_n, t_atm)

    ! integral values of the full list: a tile of nP functions on an atom
    ! with nfa AO functions takes 3 nP nao (nao - nfa) of them
    allocate(nfa(natm))
    nfa = 0
    do it = 1, nab
       nfa(ab_atm(it)) = nfa(ab_atm(it)) + ab_n(it)
    enddo
    vall = 0.0_dp
    do it = 1, ntile
       vall = vall + 3.0_dp*real(t_n(it),dp)*real(nao,dp)*real(nao - nfa(t_atm(it)),dp)
    enddo
    deallocate(nfa)

    ! petite list: only the tiles on lead atoms have representatives
    if (petite) then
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
    endif
    ntask = ntile*nab
    nt = 1
    !$ nt = omp_get_max_threads()
    tsum = 0.0_dp

    !$omp parallel private(it, tT, tA, gl, buf, cache, Gt, Ht, gg, tl)
    call blas_sequential()
    allocate(gl(3,natm,nvec), buf(3*shmax_ao*shmax_ao*ntmax), cache(ncache3), &
         Gt(ab_nmax*ab_nmax*ntmax*nvec), Ht(ka*ab_nmax*ntmax*max(n1,1)), gg(shmax_ao*shmax_ao*ntmax))
    gl = 0.0_dp
    tl = 0.0_dp
    !$omp do schedule(dynamic,1)
    do it = 1, ntask
       tT = (it-1)/nab + 1
       tA = nab - mod(it-1, nab)
       call task(tT, tA, Gt, Ht, buf, cache, gg, gl, tl)
    enddo
    !$omp end do
    !$omp critical (grad3c_sum)
    g = g + gl
    tsum = tsum + tl
    !$omp end critical (grad3c_sum)
    deallocate(gl, buf, cache, Gt, Ht, gg)
    call blas_restore()
    !$omp end parallel

    stat(1:3) = tsum(1:3)/real(nt,dp)
    stat(4) = tsum(4)
    stat(5) = real(ntask,dp)
    stat(6) = real(ntile,dp)
    stat(7) = real(ntmax,dp)
    stat(8) = wall_time() - t0
    stat(9) = vall
    stat(10) = real(ns,dp)
    deallocate(vi, t_s0, t_s1, t_off, t_n, t_atm)
    if (petite) deallocate(sg, lead)

  contains

    ! one task: aux tile tT, AO block tA, all AO blocks tB <= tA
    subroutine task(tT1, tA1, Gt1, Ht1, buf1, cache1, gg1, gl1, tl1)
      integer(is), intent(in) :: tT1, tA1
      real(dp), intent(inout) :: Gt1(*), Ht1(*), gg1(*), gl1(3,natm,nvec), tl1(4)
      real(dp), intent(inout), target :: buf1(*), cache1(*)
      integer(is) :: nA, nP, a0, p0, atA, atT, tB, nB, b0, atB, w, wb(nab), ie1
      real(dp)    :: w0, wt

      nA = ab_n(tA1); a0 = ab_off(tA1); atA = ab_atm(tA1)
      nP = t_n(tT1); p0 = t_off(tT1); atT = t_atm(tT1)
      ! petite list: weights of the atom triples (atT; {atA, atB}) of the
      ! blocks tB <= tA; nothing to do if none represents its orbit
      if (petite) then
         call sym_triple_weights(natm, ns, sg, 0_is, atT, atA, tA1, ab_atm, wb, ie1)
         if (ie1 /= 0) call sym_abort('sym_triple_weights', ie1)
         if (all(wb(1:tA1) == 0)) return
      endif
      w0 = wall_time()
      do w = 1, nvec
         if (vform(w) == 1) call half_occ(nA, nP, a0, p0, vi(w), Ht1((vi(w)-1)*ka*nA*nP+1))
      enddo
      tl1(2) = tl1(2) + wall_time() - w0
      do tB = 1, tA1
         atB = ab_atm(tB)
         if (atA == atT .and. atB == atT) cycle
         wt = 1.0_dp
         if (petite) then
            if (wb(tB) == 0) cycle
            wt = real(wb(tB),dp)
         endif
         nB = ab_n(tB); b0 = ab_off(tB)
         w0 = wall_time()
         do w = 1, nvec
            select case (vform(w))
            case (1)
               call tile_occ(nB, nA, nP, b0, Ht1((vi(w)-1)*ka*nA*nP+1), Gt1((w-1)*nB*nA*nP+1))
            case (2)
               call tile_r1(nB, nA, nP, b0, a0, p0, vi(w), Gt1((w-1)*nB*nA*nP+1))
            case default
               call tile_fam(nB, nA, nP, b0, a0, p0, kptr(w), kptr(w+1)-kptr(w), Gt1((w-1)*nB*nA*nP+1))
            end select
         enddo
         tl1(2) = tl1(2) + wall_time() - w0
         call pairs(tA1, tB, tT1, nA, nB, nP, wt, Gt1, buf1, cache1, gg1, gl1, tl1)
      enddo
    end subroutine task

    ! H(l, m, P) = sum_k gamma^P_lk X(m,k), m in the AO block
    subroutine half_occ(nA, nP, a0, p0, i1, H)
      integer(is), intent(in) :: nA, nP, a0, p0, i1
      real(dp), intent(out)   :: H(ka,nA,nP)
      integer(is) :: p
      do p = 1, nP
         call dgemm('N', 'T', ka, nA, ka, 1.0_dp, gam(1,1,p0+p,i1), ka, X(a0+1,1), nao, 0.0_dp, H(1,1,p), ka)
      enddo
    end subroutine half_occ

    ! Gamma(n, m, P) = sum_l X(n,l) H(l, m, P)
    subroutine tile_occ(nB, nA, nP, b0, H, Gm)
      integer(is), intent(in) :: nB, nA, nP, b0
      real(dp), intent(in)    :: H(ka,nA*nP)
      real(dp), intent(out)   :: Gm(nB,nA*nP)
      call dgemm('N', 'N', nB, nA*nP, ka, 1.0_dp, X(b0+1,1), nao, H, ka, 0.0_dp, Gm, nB)
    end subroutine tile_occ

    ! Gamma(n, m, P) = D(n,m) c_P
    subroutine tile_r1(nB, nA, nP, b0, a0, p0, i2, Gm)
      integer(is), intent(in) :: nB, nA, nP, b0, a0, p0, i2
      real(dp), intent(out)   :: Gm(nB,nA,nP)
      integer(is) :: p, a, b
      real(dp)    :: c
      do p = 1, nP
         c = cv(p0+p,i2)
         do a = 1, nA
            do b = 1, nB
               Gm(b,a,p) = c*Dm(b0+b,a0+a,i2)
            enddo
         enddo
      enddo
    end subroutine tile_r1

    ! Gamma(n, m, P) = sum_k L(n,k,P) R(m,k) + R(n,k) L(m,k,P)
    subroutine tile_fam(nB, nA, nP, b0, a0, p0, k0, kn, Gm)
      integer(is), intent(in) :: nB, nA, nP, b0, a0, p0, k0, kn
      real(dp), intent(out)   :: Gm(nB,nA,nP)
      integer(is) :: p
      if (kn == 0) then
         Gm = 0.0_dp
         return
      endif
      do p = 1, nP
         call dgemm('N', 'T', nB, nA, kn, 1.0_dp, Lf(b0+1,k0+1,p0+p), nao, Rf(a0+1,k0+1), nao, 0.0_dp, &
              Gm(1,1,p), nB)
         call dgemm('N', 'T', nB, nA, kn, 1.0_dp, Rf(b0+1,k0+1), nao, Lf(a0+1,k0+1,p0+p), nao, 1.0_dp, &
              Gm(1,1,p), nB)
      enddo
    end subroutine tile_fam

    ! shell pairs (j in tB, i in tA): integrals for the tile, dots; wt:
    ! the weight of the atom triple
    subroutine pairs(tA1, tB, tT1, nA, nB, nP, wt, Gm, buf1, cache1, gg1, gl1, tl1)
      integer(is), intent(in) :: tA1, tB, tT1, nA, nB, nP
      real(dp), intent(in)    :: wt
      real(dp), intent(in)    :: Gm(nB,nA,nP,nvec)
      real(dp), intent(inout), target :: buf1(*), cache1(*)
      real(dp), intent(inout) :: gg1(*), gl1(3,natm,nvec), tl1(4)
      integer(is)    :: i, j, jend, di, dj, io, jo, k, s, po, n, w, x, p, a, b, q, atA, atB, atT, nzs, blk
      integer(c_int) :: dims(3), shls(3), nz
      real(dp)       :: val, w0, w1
      logical        :: do1, do2

      atA = ab_atm(tA1); atB = ab_atm(tB); atT = t_atm(tT1)
      do1 = atB /= atT
      do2 = atA /= atT
      do i = ab_s0(tA1), ab_s1(tA1)
         di = shn(i)
         io = sho(i) - ab_off(tA1)
         jend = ab_s1(tB)
         if (tA1 == tB) jend = i
         do j = ab_s0(tB), jend
            dj = shn(j)
            jo = sho(j) - ab_off(tB)
            n  = dj*di*nP
            blk = dj*di

            ! derivative on j: (grad j i|P), layout (j, i, P)
            if (do1) then
               w0 = wall_time()
               dims(1) = dj; dims(2) = di; dims(3) = nP
               shls(1) = j - 1; shls(2) = i - 1
               nzs = 0
               po = 0
               do k = t_s0(tT1), t_s1(tT1)
                  s = cn_ao + k
                  shls(3) = s - 1
                  nz = f3c_ip1(c_loc(buf1(po*blk+1)), dims, shls, catm, cn_atm, cbas, cn_bas, cenv, opt3, &
                       c_loc(cache1))
                  if (nz == 0) then
                     do x = 0, 2
                        buf1(x*n+po*blk+1:x*n+(po+shn(s))*blk) = 0.0_dp
                     enddo
                  endif
                  nzs = nzs + nz
                  po = po + shn(s)
               enddo
               w1 = wall_time()
               tl1(1) = tl1(1) + w1 - w0
               tl1(4) = tl1(4) + 3.0_dp*real(n,dp)
               if (nzs /= 0) then
                  do w = 1, nvec
                     q = 0
                     do p = 1, nP
                        do a = 1, di
                           do b = 1, dj
                              q = q + 1
                              gg1(q) = Gm(jo+b,io+a,p,w)
                           enddo
                        enddo
                     enddo
                     do x = 1, 3
                        val = wt*sc(w)*ddot(n, buf1((x-1)*n+1), 1, gg1, 1)
                        gl1(x,atB,w) = gl1(x,atB,w) - val
                        gl1(x,atT,w) = gl1(x,atT,w) + val
                     enddo
                  enddo
                  tl1(3) = tl1(3) + wall_time() - w1
               endif
            endif

            ! derivative on i: (grad i j|P), layout (i, j, P)
            if (do2 .and. i /= j) then
               w0 = wall_time()
               dims(1) = di; dims(2) = dj; dims(3) = nP
               shls(1) = i - 1; shls(2) = j - 1
               nzs = 0
               po = 0
               do k = t_s0(tT1), t_s1(tT1)
                  s = cn_ao + k
                  shls(3) = s - 1
                  nz = f3c_ip1(c_loc(buf1(po*blk+1)), dims, shls, catm, cn_atm, cbas, cn_bas, cenv, opt3, &
                       c_loc(cache1))
                  if (nz == 0) then
                     do x = 0, 2
                        buf1(x*n+po*blk+1:x*n+(po+shn(s))*blk) = 0.0_dp
                     enddo
                  endif
                  nzs = nzs + nz
                  po = po + shn(s)
               enddo
               w1 = wall_time()
               tl1(1) = tl1(1) + w1 - w0
               tl1(4) = tl1(4) + 3.0_dp*real(n,dp)
               if (nzs /= 0) then
                  do w = 1, nvec
                     q = 0
                     do p = 1, nP
                        do b = 1, dj
                           do a = 1, di
                              q = q + 1
                              gg1(q) = Gm(jo+b,io+a,p,w)
                           enddo
                        enddo
                     enddo
                     do x = 1, 3
                        val = wt*sc(w)*ddot(n, buf1((x-1)*n+1), 1, gg1, 1)
                        gl1(x,atA,w) = gl1(x,atA,w) - val
                        gl1(x,atT,w) = gl1(x,atT,w) + val
                     enddo
                  enddo
                  tl1(3) = tl1(3) + wall_time() - w1
               endif
            endif
         enddo
      enddo
    end subroutine pairs

  end subroutine grad_3c

!######################################################################
! grad_2c: g(atom of P) += sum_Q (grad P|Q) gpq(P,Q) for nvec symmetric
! matrices gpq(naux,naux,nvec), from unordered aux shell pairs on
! different atoms
!######################################################################
  subroutine grad_2c(nvec, naux, gpq, natm, g)

    integer(is), intent(in) :: nvec, naux, natm
    real(dp), intent(in)    :: gpq(naux,naux,nvec)
    real(dp), intent(out)   :: g(3,natm,nvec)

    real(dp), allocatable         :: gl(:,:,:)
    real(dp), allocatable, target :: buf(:), cache(:)
    integer(is)    :: p, q, sp, sq, np, nq, op, oq, ap, aq, v, x, b
    integer(c_int) :: dims(2), shls(2), nz
    real(dp)       :: val

    g = 0.0_dp
    !$omp parallel private(gl, buf, cache, p, q, sp, sq, np, nq, op, oq, ap, aq, v, x, b, dims, shls, nz, val)
    call blas_sequential()
    allocate(gl(3,natm,nvec), buf(3*shmax_ax*shmax_ax), cache(ncache2))
    gl = 0.0_dp
    !$omp do schedule(dynamic)
    do p = 2, cn_ax
       sp = cn_ao + p
       np = shn(sp); op = sho(sp); ap = sha(sp)
       do q = 1, p-1
          sq = cn_ao + q
          aq = sha(sq)
          if (aq == ap) cycle
          nq = shn(sq); oq = sho(sq)
          dims(1) = np; dims(2) = nq
          shls(1) = sp - 1; shls(2) = sq - 1
          nz = f2c_ip1(c_loc(buf), dims, shls, catm, cn_atm, cbas, cn_bas, cenv, c_null_ptr, c_loc(cache))
          if (nz == 0) cycle
          do v = 1, nvec
             do x = 1, 3
                val = 0.0_dp
                do b = 1, nq
                   val = val + ddot(np, buf((x-1)*np*nq+(b-1)*np+1), 1, gpq(op+1,oq+b,v), 1)
                enddo
                gl(x,ap,v) = gl(x,ap,v) + val
                gl(x,aq,v) = gl(x,aq,v) - val
             enddo
          enddo
       enddo
    enddo
    !$omp end do
    !$omp critical (grad2c_sum)
    g = g + gl
    !$omp end critical (grad2c_sum)
    deallocate(gl, buf, cache)
    call blas_restore()
    !$omp end parallel

  end subroutine grad_2c

!######################################################################
! grad_df_prepare: occupied form of the SCF state kept in scf_df (factor
! Xy(nao,ka), kb closed columns). Lc: lower Cholesky factor of (P|Q).
!   cx /= 0: gam(ka,ka,naux), gpq(naux,naux), cvec = c
!   cx  = 0: cvec = c, gpq = c c^T (gam is not allocated)
! e2: Coulomb and exchange energies from Z (checked against the Fock
! build by the caller); dj: max |j from Z - j of the Fock build|
!######################################################################
  subroutine grad_df_prepare(nao, naux, Lc, cx, gam, cvec, gpq, e2, dj)

    integer(is), intent(in)            :: nao, naux
    real(dp), intent(in)               :: Lc(naux,naux), cx
    real(dp), allocatable, intent(out) :: gam(:,:,:), cvec(:), gpq(:,:)
    real(dp), intent(out)              :: e2(2), dj

    real(dp), allocatable :: Zt(:,:,:), sw(:,:), exq(:)
    integer(is) :: ka, kb, q, k, l, p
    real(dp)    :: acc, ex

    ka = ky_a
    kb = ky_b
    allocate(cvec(naux), gpq(naux,naux))
    e2 = 0.0_dp
    dj = 0.0_dp
    if (cx == 0.0_dp) then
       if (dfs_ready) then
          allocate(Zt(ka,ka,1))
          call dfs_fitted(.false., ka, naux, cvec, Zt, e2(1), ex, dj)
          deallocate(Zt)
          e2(1) = 0.5_dp*e2(1)
       else
          cvec = jq_last
          e2(1) = 0.5_dp*sum(cvec*cvec)
          call dtrsv('L', 'T', 'N', naux, Lc, naux, cvec, 1)
       endif
       gpq = 0.0_dp
       call dsyr('L', naux, 1.0_dp, cvec, 1, gpq, naux)
    else
       allocate(gam(ka,ka,naux), sw(ka,ka), exq(naux))
       ! sqrt(w)
       sw = 1.0_dp
       sw(1:kb,1:kb) = sqrt(2.0_dp)
       if (dfs_ready) then
          call dfs_fitted(.true., ka, naux, cvec, gam, e2(1), ex, dj)
          e2(1) = 0.5_dp*e2(1)
          e2(2) = -0.5_dp*cx*ex
       else
          if (.not. y_valid) call df_half()
          allocate(Zt(ka,naux,ka))
          ! Z(k, Q, l) = sum_m X(m,k) Y(m, Q, l)
          call dgemm('T', 'N', ka, naux*ka, nao, 1.0_dp, Xy, nao, Yslab, nao, 0.0_dp, Zt, ka)
          !$omp parallel do private(q, k, l, acc)
          do q = 1, naux
             acc = 0.0_dp
             do l = 1, ka
                do k = 1, ka
                   gam(k,l,q) = Zt(k,q,l)
                   acc = acc + (sw(k,l)*Zt(k,q,l))**2
                enddo
             enddo
             exq(q) = acc
             acc = 0.0_dp
             do k = 1, kb
                acc = acc + 2.0_dp*Zt(k,q,k)
             enddo
             do k = kb+1, ka
                acc = acc + Zt(k,q,k)
             enddo
             cvec(q) = acc
          enddo
          !$omp end parallel do
          deallocate(Zt)
          ex = sum(exq)
          dj = maxval(abs(cvec - jq_last))
          e2(1) = 0.5_dp*sum(cvec*cvec)
          e2(2) = -0.5_dp*cx*ex
          ! c = L^-T j, d = Z L^-1
          call dtrsv('L', 'T', 'N', naux, Lc, naux, cvec, 1)
          call dtrsm('R', 'L', 'N', 'N', ka*ka, naux, 1.0_dp, Lc, naux, gam, ka*ka)
       endif
       ! gamma_PQ = c c^T - cx (sqrt(w) d)^T (sqrt(w) d)
       !$omp parallel do private(q, k, l)
       do q = 1, naux
          do l = 1, ka
             do k = 1, ka
                gam(k,l,q) = sw(k,l)*gam(k,l,q)
             enddo
          enddo
       enddo
       !$omp end parallel do
       call dsyrk('L', 'T', naux, ka*ka, -cx, gam, ka*ka, 0.0_dp, gpq, naux)
       call dsyr('L', naux, 1.0_dp, cvec, 1, gpq, naux)
       ! gamma^P = c_P n delta - cx w d^P
       !$omp parallel do private(q, k, l)
       do q = 1, naux
          do l = 1, ka
             do k = 1, ka
                gam(k,l,q) = -cx*sw(k,l)*gam(k,l,q)
             enddo
          enddo
          do k = 1, kb
             gam(k,k,q) = gam(k,k,q) + 2.0_dp*cvec(q)
          enddo
          do k = kb+1, ka
             gam(k,k,q) = gam(k,k,q) + cvec(q)
          enddo
       enddo
       !$omp end parallel do
       deallocate(sw, exq)
    endif
    !$omp parallel do private(q, p)
    do q = 2, naux
       do p = 1, q-1
          gpq(p,q) = gpq(q,p)
       enddo
    enddo
    !$omp end parallel do

  end subroutine grad_df_prepare

!######################################################################
! grad_dw: total density D = X n X^T and energy-weighted density
! W = D_a F_a D_a + D_b F_b D_b = X Omega X^T,
! Omega = X^T F_a X + pad(X_c^T F_b X_c), of the kept factor
!######################################################################
  subroutine grad_dw(nao, Fa, Fb, D, W)

    integer(is), intent(in) :: nao
    real(dp), intent(in)    :: Fa(nao,nao), Fb(nao,nao)
    real(dp), intent(out)   :: D(nao,nao), W(nao,nao)

    real(dp), allocatable :: T(:,:), Om(:,:)
    integer(is) :: ka, kb, i, j
    real(dp)    :: s

    ka = ky_a
    kb = ky_b
    allocate(T(nao,ka), Om(ka,ka))
    D = 0.0_dp
    if (kb > 0) call dsyrk('U', 'N', nao, kb, 2.0_dp, Xy, nao, 0.0_dp, D, nao)
    if (ka > kb) call dsyrk('U', 'N', nao, ka-kb, 1.0_dp, Xy(1,kb+1), nao, 1.0_dp, D, nao)
    do j = 1, nao
       do i = j+1, nao
          D(i,j) = D(j,i)
       enddo
    enddo
    call dgemm('N', 'N', nao, ka, nao, 1.0_dp, Fa, nao, Xy, nao, 0.0_dp, T, nao)
    call dgemm('T', 'N', ka, ka, nao, 1.0_dp, Xy, nao, T, nao, 0.0_dp, Om, ka)
    if (kb > 0) then
       call dgemm('N', 'N', nao, kb, nao, 1.0_dp, Fb, nao, Xy, nao, 0.0_dp, T, nao)
       call dgemm('T', 'N', kb, kb, nao, 1.0_dp, Xy, nao, T, nao, 1.0_dp, Om, ka)
    endif
    call dgemm('N', 'N', nao, ka, ka, 1.0_dp, Xy, nao, Om, ka, 0.0_dp, T, nao)
    call dgemm('N', 'T', nao, nao, ka, 1.0_dp, T, nao, Xy, nao, 0.0_dp, W, nao)
    do j = 1, nao
       do i = 1, j-1
          s = 0.5_dp*(W(i,j) + W(j,i))
          W(i,j) = s
          W(j,i) = s
       enddo
    enddo
    deallocate(T, Om)

  end subroutine grad_dw

!######################################################################
! df_probe: checks that Lc is the factor of the tensor B kept in scf_df,
! sum_Q Lc(P,Q) B^Q_mn = (mn|P), on two AO shell pairs; err: the largest
! deviation
!######################################################################
  subroutine df_probe(naux, Lc, err)

    integer(is), intent(in) :: naux
    real(dp), intent(in)    :: Lc(naux,naux)
    real(dp), intent(out)   :: err

    real(dp), pointer             :: Bt(:,:)
    real(dp), allocatable         :: t(:)
    real(dp), allocatable, target :: buf(:), cache(:)
    integer(is)    :: ip, i, j, di, dj, k, s, a, b, m, n, r, c, pr, q
    integer(c_int) :: dims(3), shls(3), nz

    call c_f_pointer(bptr, Bt, [npair_d, naux])
    allocate(buf(shmax_ao*shmax_ao*naux), cache(ncache3), t(naux))
    err = 0.0_dp
    do ip = 1, 2
       if (ip == 1) then
          i = 1; j = 1
       else
          i = cn_ao; j = (cn_ao + 1)/2
       endif
       di = shn(i); dj = shn(j)
       dims(1) = di; dims(2) = dj; dims(3) = naux
       shls(1) = i - 1; shls(2) = j - 1
       do k = 1, cn_ax
          s = cn_ao + k
          shls(3) = s - 1
          nz = f3c(c_loc(buf(sho(s)*di*dj+1)), dims, shls, catm, cn_atm, cbas, cn_bas, cenv, c_null_ptr, &
               c_loc(cache))
          if (nz == 0) buf(sho(s)*di*dj+1:(sho(s)+shn(s))*di*dj) = 0.0_dp
       enddo
       do b = 1, dj
          do a = 1, di
             m = sho(i) + a
             n = sho(j) + b
             r = min(m, n)
             c = max(m, n)
             pr = c*(c-1)/2 + r
             do q = 1, naux
                t(q) = Bt(pr,q)
             enddo
             call dtrmv('L', 'N', 'N', naux, Lc, naux, t, 1)
             do q = 1, naux
                err = max(err, abs(t(q) - buf((q-1)*di*dj+(b-1)*di+a)))
             enddo
          enddo
       enddo
    enddo
    deallocate(buf, cache, t)

  end subroutine df_probe

end module scf_grad_df
