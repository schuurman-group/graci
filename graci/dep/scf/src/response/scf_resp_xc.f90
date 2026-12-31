!**********************************************************************
! scf_resp_xc: exchange-correlation kernel in the first-order Fock
! matrices of scf_response: for first-order orbitals z of the closed and
! open orbitals (psi = phi X, psi^z = phi z, class potentials u = w f
! r^z with the first-order density r^z)
!   b_k += 2 [ phi_0^T (sum_c u_c psi_c,k) + (sum_{c>0} u_c phi_c)^T psi_0,k ]
! c = 0: value, 1-3: gradient. Vectors of all irreps G are treated in one
! pass over the grid of scf_grid; its integrands are totally symmetric,
! so that the unique points are enough.
!
! For a GGA the gradient of r^z is made without grad psi^z:
!   sum_k psi_0,k grad psi^z_k = sum_m grad phi_m Y_m,  Y = psi_0 z^T ,
! so a vector costs two matrix products (phi z and psi z^T) for the
! density and two for the potential, 8 np n_k flops per function, besides
! 12 np for the gradients.
!
! Per grid block (np points): the functions come from the cache of the
! SCF or are made once; densities and second derivatives of the
! functional are cheap compared with the products and are not stored.
! Batches of vectors (psi^z of a batch about batch_kb kB) and chunks of
! nchunk functions keep the operands of the products in the second-level
! cache. First-order orbitals are columns (vector, orbital), grouped by
! the irrep of their functions (rb_columns): one product per group.
!**********************************************************************
module scf_resp_xc

  use scf_constants
  use scf_io
  use scf_gto
  use scf_xc
  use scf_df, only: Xy
  use scf_grid
  use scf_resp_blocks

  implicit none

  integer(is), parameter :: nchunk = 96, nsub = 6
  real(dp), parameter    :: batch_kb = 500.0_dp
  ! flops of the matrix products since rx_reset
  real(dp)               :: rx_flops = 0.0_dp

  private :: dgemm

contains

!######################################################################
! resp_xc: z(g,G)%a(function of G x g, vector, orbital of g), nv(G)
! vectors of irrep G; b in the same form, added to. ts (thread sums): 1
! functions, orbitals and densities of the state, 2 first-order
! densities, 3 kernel, 4 potential
!######################################################################
  subroutine resp_xc(nv, z, b, ts)

    integer(is), intent(in)   :: nv(8)
    type(r3_t), intent(in)    :: z(8,8)
    type(r3_t), intent(inout) :: b(8,8)
    real(dp), intent(inout)   :: ts(4)

    logical     :: gga, pol
    integer(is) :: nao, ka, nc, nvb, nbat, mcol, mvec, ibt, G, gk, i, v, iblk, np, nsg, g0, nt, t, io(9), nq
    integer(ib) :: bo(8,8), nbt, o, j0
    integer(is), allocatable :: pm(:), so(:,:,:,:), sn(:,:,:), sm(:,:), nvi(:,:), vo(:,:)
    logical, allocatable     :: cl(:)
    real(dp), allocatable    :: btt(:,:)
    ! private to the threads
    integer(is) :: tid
    integer(is), allocatable :: lst(:), pos(:)
    real(dp), allocatable    :: aob(:), Xi(:), psi(:), fs(:), P1(:), zs(:), Yw(:), d(:), u(:), Vl(:)
    real(dp)    :: tl(4), fl, tb

    if (sum(nv(1:nir)) == 0) return
    nao = rb_nao
    ka = rb_ka
    gga = xc_fam == 2
    pol = xc_nspin == 2
    nc = 1
    if (gga) nc = 4
    allocate(pm(ka), cl(ka))
    call rb_sequence(io, pm, cl)

    ! batches of vectors: nvi(G,batch) vectors after vo(G,batch)
    nvb = max(4, int(batch_kb*1000.0_dp/(8.0_dp*real(nbk,dp)*real(ka,dp))))
    nbat = (maxval(nv(1:nir)) + nvb - 1)/nvb
    allocate(so(8,8,2,nbat), sn(8,2,nbat), sm(9,nbat), nvi(8,nbat), vo(8,nbat))
    nvi = 0
    vo = 0
    mcol = 0
    mvec = 0
    do ibt = 1, nbat
       do G = 1, nir
          vo(G,ibt) = min(nv(G), (ibt-1)*nvb)
          nvi(G,ibt) = min(nv(G), ibt*nvb) - vo(G,ibt)
       enddo
       call rb_columns(nvi(1,ibt), so(1,1,1,ibt), sn(1,1,ibt), sm(1,ibt))
       mcol = max(mcol, sm(9,ibt))
       mvec = max(mvec, sum(nvi(:,ibt)))
    enddo
    nbt = 0
    do gk = 1, nir
       do G = 1, nir
          bo(G,gk) = nbt
          nbt = nbt + int(rb_fn(prd(G,gk)),ib)*int(nv(G),ib)*int(rb_no(gk),ib)
       enddo
    enddo
    if (nbt == 0) return
    nt = 1
    !$ nt = omp_get_max_threads()
    allocate(btt(nbt,nt))
    nq = nao
    if (nir == 1) nq = 1
    fl = 0.0_dp

    !$omp parallel private(tid, iblk, np, nsg, g0, lst, pos, aob, Xi, psi, fs, P1, zs, Yw, d, u, Vl, tl, tb, t) &
    !$omp&         reduction(+:fl)
    !$omp single
    nt = 1
    !$ nt = omp_get_num_threads()
    !$omp end single
    tid = 1
    !$ tid = omp_get_thread_num() + 1
    call blas_sequential()
    allocate(lst(nq), pos(nq), aob(merge(1, nbk*nsigmax*nc, cached)), Xi(nsigmax*ka), psi(nbk*ka*nc), fs(nbk*nq*nc), &
         P1(nbk*mcol), zs(nchunk*mcol), Yw(nbk*nchunk*nsub), d(nbk*nc*2*mvec), u(nbk*nc*2*mvec), Vl(nchunk*mcol))
    btt(:,tid) = 0.0_dp
    tl = 0.0_dp
    !$omp do schedule(dynamic)
    do iblk = 1, nblk
       g0 = bbeg(iblk)
       np = bend(iblk) - g0 + 1
       nsg = aop(iblk+1) - aop(iblk)
       if (nsg == 0) cycle
       if (cached) then
          call block(np, nsg, aol(aop(iblk)), cache(coff(iblk)+1), gw(g0), lst, pos, Xi, psi, fs, P1, zs, Yw, d, u, Vl, &
               btt(1,tid), tl, fl)
       else
          tb = wall_time()
          call gto_eval2(np, gx(g0), gy(g0), gz(g0), shp(iblk+1)-shp(iblk), shl(shp(iblk)), merge(1_is, 0_is, gga), &
               np, nsg, aob)
          tl(1) = tl(1) + wall_time() - tb
          call block(np, nsg, aol(aop(iblk)), aob, gw(g0), lst, pos, Xi, psi, fs, P1, zs, Yw, d, u, Vl, &
               btt(1,tid), tl, fl)
       endif
    enddo
    !$omp end do
    !$omp critical (respxc_sum)
    ts = ts + tl
    !$omp end critical (respxc_sum)
    deallocate(lst, pos, aob, Xi, psi, fs, P1, zs, Yw, d, u, Vl)
    call blas_restore()
    !$omp do schedule(static)
    do j0 = 1, nbt, 4096
       do t = 2, nt
          btt(j0:min(nbt,j0+4095),1) = btt(j0:min(nbt,j0+4095),1) + btt(j0:min(nbt,j0+4095),t)
       enddo
    enddo
    !$omp end do
    !$omp end parallel
    rx_flops = rx_flops + fl

    do gk = 1, nir
       do G = 1, nir
          np = rb_fn(prd(G,gk))
          if (np == 0) cycle
          do i = 1, rb_no(gk)
             do v = 1, nv(G)
                o = bo(G,gk) + int(np,ib)*(int(v-1,ib) + int(nv(G),ib)*int(i-1,ib))
                b(gk,G)%a(1:np,v,i) = b(gk,G)%a(1:np,v,i) + 2.0_dp*btt(o+1:o+np,1)
             enddo
          enddo
       enddo
    enddo
    deallocate(btt, pm, cl, so, sn, sm, nvi, vo)

  contains

    ! orbitals, densities and second derivatives on a block of points,
    ! functions of the irreps
    subroutine block(np1, ns1, idx, ao, w, lst1, pos1, Xi1, psi1, fs1, P11, zs1, Yw1, d1, u1, Vl1, bt1, tl1, fl1)
      integer(is), intent(in)    :: np1, ns1, idx(ns1)
      real(dp), intent(in)       :: ao(np1,ns1,nc), w(np1)
      integer(is), intent(inout) :: lst1(*), pos1(*)
      real(dp), intent(inout)    :: Xi1(ns1,ka), psi1(np1,ka,nc), fs1(*), P11(*), zs1(*), Yw1(*), d1(*), u1(*), Vl1(*)
      real(dp), intent(inout)    :: bt1(nbt), tl1(4), fl1
      real(dp)    :: ra(np1,4), rb(np1,4), fx(np1,18), t1
      integer(is) :: i1, c, j, k, gm, nf(8), fo(8), nft, ib1
      t1 = wall_time()
      do i1 = 1, ka
         do j = 1, ns1
            Xi1(j,i1) = Xy(idx(j),pm(i1))
         enddo
      enddo
      do c = 1, nc
         call dgemm('N', 'N', np1, ka, ns1, 1.0_dp, ao(1,1,c), np1, Xi1, ns1, 0.0_dp, psi1(1,1,c), np1)
      enddo
      ra = 0.0_dp
      rb = 0.0_dp
      do c = 1, nc
         do i1 = 1, ka
            if (cl(i1)) then
               rb(:,c) = rb(:,c) + psi1(:,i1,1)*psi1(:,i1,c)
            else
               ra(:,c) = ra(:,c) + psi1(:,i1,1)*psi1(:,i1,c)
            endif
         enddo
      enddo
      ra(:,2:4) = 2.0_dp*ra(:,2:4)
      rb(:,2:4) = 2.0_dp*rb(:,2:4)
      ra = ra + rb
      if (.not. pol) ra = 2.0_dp*ra
      call xc_second(np1, ra, rb, fx)

      if (nir == 1) then
         nf = 0
         fo = 0
         nf(1) = ns1
         tl1(1) = tl1(1) + wall_time() - t1
         do ib1 = 1, nbat
            call vectors(np1, ib1, w, ra, rb, fx, psi1, ns1, nf, fo, idx, ao, P11, zs1, Yw1, d1, u1, Vl1, bt1, tl1, fl1)
         enddo
         return
      endif
      ! symmetry-adapted functions, irrep after irrep
      nft = 0
      do gm = 1, nir
         fo(gm) = nft
         pos1(1:rb_fn(gm)) = 0
         do j = 1, ns1
            k = rb_fidx(idx(j),gm)
            if (k == 0) cycle
            if (pos1(k) > 0) cycle
            nft = nft + 1
            pos1(k) = nft
            lst1(nft) = k
         enddo
         nf(gm) = nft - fo(gm)
      enddo
      call adapt(np1, ns1, nft, idx, ao, fo, nf, lst1, pos1, fs1)
      tl1(1) = tl1(1) + wall_time() - t1
      do ib1 = 1, nbat
         call vectors(np1, ib1, w, ra, rb, fx, psi1, nft, nf, fo, lst1, fs1, P11, zs1, Yw1, d1, u1, Vl1, bt1, tl1, fl1)
      enddo
    end subroutine block

    subroutine adapt(np1, ns1, nft, idx, ao, fo, nf, lst1, pos1, f)
      integer(is), intent(in)    :: np1, ns1, nft, idx(ns1), fo(8), nf(8), lst1(nft)
      real(dp), intent(in)       :: ao(np1,ns1,nc)
      integer(is), intent(inout) :: pos1(*)
      real(dp), intent(out)      :: f(np1,nft,nc)
      integer(is) :: gm, j, k, c
      f = 0.0_dp
      do gm = 1, nir
         do j = fo(gm)+1, fo(gm)+nf(gm)
            pos1(lst1(j)) = j
         enddo
         do c = 1, nc
            do j = 1, ns1
               k = rb_fidx(idx(j),gm)
               if (k == 0) cycle
               f(:,pos1(k),c) = f(:,pos1(k),c) + rb_fcoef(idx(j),gm)*ao(:,j,c)
            enddo
         enddo
      enddo
    end subroutine adapt

    ! one batch of vectors on one block of points
    subroutine vectors(np1, ib1, w, ra, rb, fx, psi1, nft, nf, fo, lst1, f, P11, zs1, Yw1, d1, u1, Vl1, bt1, tl1, fl1)
      integer(is), intent(in) :: np1, ib1, nft, nf(8), fo(8), lst1(nft)
      real(dp), intent(in)    :: w(np1), ra(np1,4), rb(np1,4), fx(np1,18), psi1(np1,ka,nc), f(np1,nft,nc)
      real(dp), intent(inout) :: P11(np1,*), zs1(*), Yw1(np1,nchunk*nsub), d1(np1,nc,2,mvec), u1(np1,nc,2,mvec), Vl1(*)
      real(dp), intent(inout) :: bt1(nbt), tl1(4), fl1
      real(dp)    :: da(np1,nc), db(np1,nc), ua(np1,nc), ub(np1,nc), beta, t1
      integer(is) :: gm, GG, g1, j0, n, ncl, c, i0, ni, v1, iv, col, i1, k, q, vb(9), kc, nvs

      ! numbers of the vectors of the irreps in d and u
      vb = 0
      do GG = 1, nir
         vb(GG+1) = vb(GG) + nvi(GG,ib1)
      enddo
      kc = 1
      if (any(.not. cl)) kc = 2

      ! psi^z, and the part of the gradient of the density with grad phi
      t1 = wall_time()
      d1(:,:,1:kc,1:vb(nir+1)) = 0.0_dp
      do gm = 1, nir
         ncl = sn(gm,1,ib1) + sn(gm,2,ib1)
         if (ncl == 0) cycle
         if (nf(gm) == 0) then
            P11(:,sm(gm,ib1)+1:sm(gm,ib1)+ncl) = 0.0_dp
            cycle
         endif
         beta = 0.0_dp
         do j0 = fo(gm), fo(gm)+nf(gm)-1, nchunk
            n = min(nchunk, fo(gm)+nf(gm)-j0)
            call gather(ib1, gm, n, lst1(j0+1), zs1)
            call dgemm('N', 'N', np1, ncl, n, 1.0_dp, f(1,j0+1,1), np1, zs1, n, beta, P11(1,sm(gm,ib1)+1), np1)
            fl1 = fl1 + 2.0_dp*real(np1,dp)*real(ncl,dp)*real(n,dp)
            beta = 1.0_dp
            if (.not. gga) cycle
            do GG = 1, nir
               g1 = prd(GG,gm)
               do c = 1, kc
                  call class_range(g1, c, i0, ni)
                  if (ni == 0) cycle
                  ! (one product for nsub vectors: rows (function, vector) of z)
                  do v1 = 1, nvi(GG,ib1), nsub
                     nvs = min(nsub, nvi(GG,ib1)-v1+1)
                     col = so(GG,g1,c,ib1) - sm(gm,ib1) + v1
                     call dgemm('N', 'T', np1, n*nvs, ni, 1.0_dp, psi1(1,i0+1,1), np1, zs1(n*(col-1)+1), &
                          n*nvi(GG,ib1), 0.0_dp, Yw1, np1)
                     fl1 = fl1 + 2.0_dp*real(np1,dp)*real(n*nvs,dp)*real(ni,dp)
                     call grad_sum(np1, n, nvs, nft, f(1,j0+1,2), Yw1, 2*nc, d1(1,2,c,vb(GG)+v1))
                  enddo
               enddo
            enddo
         enddo
      enddo
      do GG = 1, nir
         do g1 = 1, nir
            do c = 1, kc
               call class_range(g1, c, i0, ni)
               do i1 = 1, ni
                  do v1 = 1, nvi(GG,ib1)
                     col = so(GG,g1,c,ib1) + nvi(GG,ib1)*(i1-1) + v1
                     iv = vb(GG) + v1
                     do k = 1, nc
                        do q = 1, np1
                           d1(q,k,c,iv) = d1(q,k,c,iv) + psi1(q,i0+i1,k)*P11(q,col)
                        enddo
                     enddo
                  enddo
               enddo
            enddo
         enddo
      enddo
      tl1(2) = tl1(2) + wall_time() - t1

      ! class potentials
      t1 = wall_time()
      do iv = 1, vb(nir+1)
         db = 2.0_dp*d1(:,:,1,iv)
         da = db
         if (kc == 2) da = da + 2.0_dp*d1(:,:,2,iv)
         if (.not. pol) da = 2.0_dp*da
         call xc_kernel(np1, nc, fx, ra, rb, da, db, ua, ub)
         do k = 1, nc
            if (pol) then
               u1(:,k,1,iv) = w*(ua(:,k) + ub(:,k))
               u1(:,k,2,iv) = w*ua(:,k)
            else
               u1(:,k,1,iv) = 2.0_dp*w*ua(:,k)
            endif
         enddo
      enddo
      do GG = 1, nir
         do g1 = 1, nir
            do c = 1, kc
               call class_range(g1, c, i0, ni)
               do i1 = 1, ni
                  do v1 = 1, nvi(GG,ib1)
                     col = so(GG,g1,c,ib1) + nvi(GG,ib1)*(i1-1) + v1
                     iv = vb(GG) + v1
                     if (gga) then
                        do q = 1, np1
                           P11(q,col) = u1(q,1,c,iv)*psi1(q,i0+i1,1) + u1(q,2,c,iv)*psi1(q,i0+i1,2) &
                                + u1(q,3,c,iv)*psi1(q,i0+i1,3) + u1(q,4,c,iv)*psi1(q,i0+i1,4)
                        enddo
                     else
                        do q = 1, np1
                           P11(q,col) = u1(q,1,c,iv)*psi1(q,i0+i1,1)
                        enddo
                     endif
                  enddo
               enddo
            enddo
         enddo
      enddo
      tl1(3) = tl1(3) + wall_time() - t1

      ! potential
      t1 = wall_time()
      do gm = 1, nir
         ncl = sn(gm,1,ib1) + sn(gm,2,ib1)
         if (ncl == 0 .or. nf(gm) == 0) cycle
         do j0 = fo(gm), fo(gm)+nf(gm)-1, nchunk
            n = min(nchunk, fo(gm)+nf(gm)-j0)
            call dgemm('T', 'N', n, ncl, np1, 1.0_dp, f(1,j0+1,1), np1, P11(1,sm(gm,ib1)+1), np1, 0.0_dp, Vl1, n)
            fl1 = fl1 + 2.0_dp*real(np1,dp)*real(ncl,dp)*real(n,dp)
            if (gga) then
               do GG = 1, nir
                  g1 = prd(GG,gm)
                  do c = 1, kc
                     call class_range(g1, c, i0, ni)
                     if (ni == 0) cycle
                     do v1 = 1, nvi(GG,ib1), nsub
                        nvs = min(nsub, nvi(GG,ib1)-v1+1)
                        col = so(GG,g1,c,ib1) - sm(gm,ib1) + v1
                        call weighted(np1, n, nvs, nft, f(1,j0+1,2), 2*nc, u1(1,2,c,vb(GG)+v1), Yw1)
                        call dgemm('T', 'N', n*nvs, ni, np1, 1.0_dp, Yw1, np1, psi1(1,i0+1,1), np1, 1.0_dp, &
                             Vl1(n*(col-1)+1), n*nvi(GG,ib1))
                        fl1 = fl1 + 2.0_dp*real(np1,dp)*real(n*nvs,dp)*real(ni,dp)
                     enddo
                  enddo
               enddo
            endif
            call scatter(ib1, gm, n, lst1(j0+1), Vl1, bt1)
         enddo
      enddo
      tl1(4) = tl1(4) + wall_time() - t1
    end subroutine vectors

    ! orbitals of irrep g and class c: positions i0+1..i0+ni
    pure subroutine class_range(g1, c, i0, ni)
      integer(is), intent(in)  :: g1, c
      integer(is), intent(out) :: i0, ni
      if (c == 1) then
         i0 = io(g1)
         ni = rb_nc(g1)
      else
         i0 = io(g1) + rb_nc(g1)
         ni = rb_no(g1) - rb_nc(g1)
      endif
    end subroutine class_range

    ! rows lst1 of the vectors with functions of irrep gm
    subroutine gather(ib1, gm, n, lst1, zs1)
      integer(is), intent(in) :: ib1, gm, n, lst1(n)
      real(dp), intent(out)   :: zs1(n,*)
      integer(is) :: GG, g1, c, i0, ni, i1, v1, col, j, off
      do GG = 1, nir
         g1 = prd(GG,gm)
         do c = 1, 2
            call class_range(g1, c, i0, ni)
            off = i0 - io(g1)
            do i1 = 1, ni
               do v1 = 1, nvi(GG,ib1)
                  col = so(GG,g1,c,ib1) - sm(gm,ib1) + nvi(GG,ib1)*(i1-1) + v1
                  do j = 1, n
                     zs1(j,col) = z(g1,GG)%a(lst1(j),vo(GG,ib1)+v1,off+i1)
                  enddo
               enddo
            enddo
         enddo
      enddo
    end subroutine gather

    subroutine scatter(ib1, gm, n, lst1, Vs1, bt1)
      integer(is), intent(in) :: ib1, gm, n, lst1(n)
      real(dp), intent(in)    :: Vs1(n,*)
      real(dp), intent(inout) :: bt1(nbt)
      integer(is) :: GG, g1, c, i0, ni, i1, v1, col, j
      integer(ib) :: o1
      do GG = 1, nir
         g1 = prd(GG,gm)
         do c = 1, 2
            call class_range(g1, c, i0, ni)
            do i1 = 1, ni
               do v1 = 1, nvi(GG,ib1)
                  col = so(GG,g1,c,ib1) - sm(gm,ib1) + nvi(GG,ib1)*(i1-1) + v1
                  o1 = bo(GG,g1) + int(rb_fn(gm),ib)*(int(vo(GG,ib1)+v1-1,ib) + int(nv(GG),ib)*int(i0-io(g1)+i1-1,ib))
                  do j = 1, n
                     bt1(o1+lst1(j)) = bt1(o1+lst1(j)) + Vs1(j,col)
                  enddo
               enddo
            enddo
         enddo
      enddo
    end subroutine scatter

  end subroutine resp_xc

  ! d(:,k,v) += sum_m f(:,m,k) Y(:,m,v), k = x, y, z (ld2: from vector to
  ! vector in d); a function meets all vectors while it is in the cache
  pure subroutine grad_sum(np, n, nv, ld, f, Y, ld2, d)
    integer(is), intent(in) :: np, n, nv, ld, ld2
    real(dp), intent(in)    :: f(np,ld,3), Y(np,n,nv)
    real(dp), intent(inout) :: d(np,ld2,nv)
    integer(is) :: m, q, v
    do m = 1, n
       do v = 1, nv
          do q = 1, np
             d(q,1,v) = d(q,1,v) + f(q,m,1)*Y(q,m,v)
             d(q,2,v) = d(q,2,v) + f(q,m,2)*Y(q,m,v)
             d(q,3,v) = d(q,3,v) + f(q,m,3)*Y(q,m,v)
          enddo
       enddo
    enddo
  end subroutine grad_sum

  ! Y(:,m,v) = sum_k u(:,k,v) f(:,m,k)
  pure subroutine weighted(np, n, nv, ld, f, ld2, u, Y)
    integer(is), intent(in) :: np, n, nv, ld, ld2
    real(dp), intent(in)    :: f(np,ld,3), u(np,ld2,nv)
    real(dp), intent(out)   :: Y(np,n,nv)
    integer(is) :: m, q, v
    do m = 1, n
       do v = 1, nv
          do q = 1, np
             Y(q,m,v) = u(q,1,v)*f(q,m,1) + u(q,2,v)*f(q,m,2) + u(q,3,v)*f(q,m,3)
          enddo
       enddo
    enddo
  end subroutine weighted

end module scf_resp_xc
