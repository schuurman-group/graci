!**********************************************************************
! grid_wderiv_second: first derivatives of the partition weights at
! every point and second derivatives contracted with an integrand,
!   w1(x,p) = vol_p dW_i(r_p)/dx,
!   H(x,y)  = sum_p q_p vol_p d2W_i(r_p)/dxdy,   x = 3(G-1) + direction,
! the point moving rigidly with its parent atom i. For the cell functions
! c_l = prod_m s(nu_lm) and S = sum_l c_l, W = c_i/S,
!   c_l^x  = c_l g_l^x,        g_l^x = sum_m (ln s)^x_lm
!   c_l^xy = c_l (g_l^x g_l^y + sum_m (ln s)^xy_lm)
!   W^x    = (c_i^x - W S^x)/S
!   W^xy   = sum_l k_l c_l^xy - (W^x S^y + S^x W^y)/S,
!            k_l = (delta_li - W)/S .
! The derivatives of mu_lm are taken at fixed r with respect to the
! atoms G /= i; those with respect to the parent atom follow from
! translational invariance (minus the sum over the others), for a vector
! and for both indices of a matrix. Cells below cell_cut contribute
! nothing (as in grid_partition), so a point near an atom needs few
! cells.
!**********************************************************************
module grid_wderiv_second

  use grid_constants
  use grid_tables
  use grid_step
  use grid_partition

  implicit none

contains

!######################################################################
! wderiv_second: mode 1: w1(3 natm,npts); 2: H(3 natm,3 natm) for q; 3:
! both (the array that is not asked for is not touched). ierr as
! wderiv_contract; 47: mode
!######################################################################
  subroutine wderiv_second(natm, R, Z, adjust, step, mu, cells, weights, npts, xyz, iatom, vol, &
       nnb, nb, mode, q, w1, H, ierr)

    integer(is), intent(in)  :: natm, Z(natm), adjust, step, cells, weights, npts, mode
    integer(is), intent(in)  :: iatom(npts), nnb(natm), nb(max(natm-1,1),natm)
    real(dp), intent(in)     :: R(3,natm), mu, xyz(3,npts), vol(npts), q(*)
    real(dp), intent(out)    :: w1(3*natm,*), H(3*natm,*)
    integer(is), intent(out) :: ierr

    real(dp), allocatable    :: a(:,:), dinv(:,:), dist(:), hv(:,:), hf(:,:,:,:), cl(:), gl(:,:), sx(:), wx(:)
    integer(is), allocatable :: stamp(:)
    integer(is) :: ld, n3, p, i, k, ip, l, ll, nl, m, mm, nm, x, y
    real(dp)    :: px, py, pz, ssum, ci, W, kl, lam, rl, rm, muv, d1, nu, sv, ds, d2, f1, f2, nu1, c1, c2, cm
    real(dp)    :: ul(3), um(3), e(3), pl(3), pm(3), bll(3,3), blm(3,3), bmm(3,3), qv
    logical     :: local, first, second

    ierr = 0
    first = mode == 1 .or. mode == 3
    second = mode == 2 .or. mode == 3
    if (.not. first .and. .not. second) then
       ierr = 47
       return
    endif
    n3 = 3*natm
    if (second) H(:,1:n3) = 0.0_dp
    call step_check(step, mu, ierr)
    if (ierr /= 0) return
    if ((cells /= mode_becke .and. cells /= mode_delaunay) .or. &
        (weights /= mode_becke .and. weights /= mode_delaunay)) then
       ierr = 45
       return
    endif
    if (natm == 1) then
       if (first) w1(:,1:npts) = 0.0_dp
       return
    endif
    ld = max(natm-1, 1)
    local = (cells == mode_delaunay .or. weights == mode_delaunay)
    if (local) then
       if (any(nnb < 0) .or. any(nnb > natm-1)) then
          ierr = 46
          return
       endif
    endif
    allocate(a(natm,natm), dinv(natm,natm))
    call partition_tables(natm, R, Z, adjust, a, dinv, ierr)
    if (ierr /= 0) return

    !$omp parallel private(dist, stamp, hv, hf, cl, gl, sx, wx, ip, p, i, k, l, ll, nl, m, mm, nm, x, y, px, py, pz, &
    !$omp   ssum, ci, W, kl, lam, rl, rm, muv, d1, nu, sv, ds, d2, f1, f2, nu1, c1, c2, cm, ul, um, e, pl, pm, &
    !$omp   bll, blm, bmm, qv)
    allocate(dist(natm), stamp(natm), cl(natm), gl(3,natm), sx(n3), wx(n3))
    if (second) then
       allocate(hv(n3,n3), hf(3,natm,3,natm))
       hv = 0.0_dp
       hf = 0.0_dp
    endif
    stamp = 0
    ip = 0
    !$omp do schedule(dynamic, 128)
    do p = 1, npts
       if (first) w1(:,p) = 0.0_dp
       i = iatom(p)
       if (i < 1 .or. i > natm) cycle
       qv = 0.0_dp
       if (second) qv = q(p)*vol(p)
       if (.not. first .and. qv == 0.0_dp) cycle
       ip = ip + 1
       px = xyz(1,p); py = xyz(2,p); pz = xyz(3,p)
       k = i
       if (local) k = nearest_walk(natm, R, ld, nnb, nb, px, py, pz, i, dist, stamp, ip)
       if (weights == mode_delaunay) then
          if (k /= i) then
             if (.not. in_list(i, nnb(k), nb(1,k))) cycle
          endif
          nl = nnb(k) + 1
       else
          nl = natm
       endif
       ssum = 0.0_dp
       ci = 0.0_dp
       do ll = 1, nl
          l = cell_atom(ll, k)
          cl(ll) = cell_value(l, natm, R, a, dinv, step, mu, cells, ld, nnb, nb, px, py, pz, dist, stamp, ip)
          ssum = ssum + cl(ll)
          if (l == i) ci = cl(ll)
       enddo
       if (ssum <= 0.0_dp) cycle
       W = ci/ssum
       sx = 0.0_dp
       wx = 0.0_dp

       do ll = 1, nl
          if (cl(ll) <= 0.0_dp) cycle
          l = cell_atom(ll, k)
          kl = -W/ssum
          if (l == i) kl = kl + 1.0_dp/ssum
          lam = qv*kl*cl(ll)
          gl = 0.0_dp
          rl = point_dist(l, natm, R, px, py, pz, dist, stamp, ip)
          ul = ((/ px, py, pz /) - R(:,l))/rl
          nm = natm
          if (cells == mode_delaunay) nm = nnb(l)
          do mm = 1, nm
             m = mm
             if (cells == mode_delaunay) m = nb(mm,l)
             if (m == l) cycle
             rm = point_dist(m, natm, R, px, py, pz, dist, stamp, ip)
             d1 = dinv(m,l)
             muv = (rl - rm)*d1
             nu = muv + a(l,m)*(1.0_dp - muv*muv)
             call step_eval_der2(step, mu, nu, sv, ds, d2)
             if (ds == 0.0_dp .and. d2 == 0.0_dp) cycle
             ! ln s and its derivatives with respect to mu
             f1 = ds/sv
             f2 = d2/sv - f1*f1
             nu1 = 1.0_dp - 2.0_dp*a(l,m)*muv
             c1 = f1*nu1
             c2 = f2*nu1*nu1 - 2.0_dp*a(l,m)*f1
             ! d mu/dR_l and d mu/dR_m at fixed r
             e = (R(:,l) - R(:,m))*d1
             um = ((/ px, py, pz /) - R(:,m))/rm
             pl = -(ul + muv*e)*d1
             pm = (um + muv*e)*d1
             if (l /= i) gl(:,l) = gl(:,l) + c1*pl
             if (m /= i) gl(:,m) = gl(:,m) + c1*pm
             if (lam == 0.0_dp) cycle
             c1 = lam*c1
             c2 = lam*c2
             cm = c1*muv*d1*d1
             if (l /= i) then
                do y = 1, 3
                   do x = 1, 3
                      bll(x,y) = c2*pl(x)*pl(y) - c1*(d1/rl*ul(x)*ul(y) + d1*(pl(x)*e(y) + e(x)*pl(y))) + cm*e(x)*e(y)
                   enddo
                   bll(y,y) = bll(y,y) + c1*d1/rl - cm
                enddo
             endif
             if (m /= i) then
                do y = 1, 3
                   do x = 1, 3
                      bmm(x,y) = c2*pm(x)*pm(y) + c1*(d1/rm*um(x)*um(y) + d1*(pm(x)*e(y) + e(x)*pm(y))) + cm*e(x)*e(y)
                   enddo
                   bmm(y,y) = bmm(y,y) - c1*d1/rm - cm
                enddo
             endif
             if (l == i) then
                call add_pair(hf, i, m, bmm)
             else if (m == i) then
                call add_pair(hf, i, l, bll)
             else
                do y = 1, 3
                   do x = 1, 3
                      blm(x,y) = c2*pl(x)*pm(y) + c1*d1*(pl(x)*e(y) - e(x)*pm(y)) - cm*e(x)*e(y)
                   enddo
                   blm(y,y) = blm(y,y) + cm
                enddo
                call add_triple(hf, i, l, m, bll, blm, bmm)
             endif
          enddo
          ! the parent atom
          gl(:,i) = 0.0_dp
          gl(:,i) = -sum(gl, dim=2)
          if (lam /= 0.0_dp) call add_square(hv, lam, gl)
          call add_vector(sx, cl(ll)/ssum, gl)
          if (l == i) call add_vector(wx, cl(ll)/ssum, gl)
       enddo
       ! W^x = (c_i^x - W S^x)/S; sx holds S^x/S
       do x = 1, n3
          wx(x) = wx(x) - W*sx(x)
       enddo
       if (first) then
          do x = 1, n3
             w1(x,p) = vol(p)*wx(x)
          enddo
       endif
       if (second) then
          do y = 1, n3
             c1 = -qv*sx(y)
             c2 = -qv*wx(y)
             do x = 1, y
                hv(x,y) = hv(x,y) + c1*wx(x) + c2*sx(x)
             enddo
          enddo
       endif
    enddo
    !$omp end do
    if (second) then
       !$omp critical (wderiv2_sum)
       do y = 1, n3
          do x = 1, n3
             H(x,y) = H(x,y) + hv(min(x,y),max(x,y)) + hf(mod(x-1,3)+1,(x-1)/3+1,mod(y-1,3)+1,(y-1)/3+1)
          enddo
       enddo
       !$omp end critical (wderiv2_sum)
       deallocate(hv, hf)
    endif
    deallocate(dist, stamp, cl, gl, sx, wx)
    !$omp end parallel
    deallocate(a, dinv)

  contains

    ! the atom of the cell number ll in the sum of the weights
    pure integer(is) function cell_atom(ll1, k1)
      integer(is), intent(in) :: ll1, k1
      if (weights /= mode_delaunay) then
         cell_atom = ll1
      else if (ll1 == 1) then
         cell_atom = k1
      else
         cell_atom = nb(ll1-1,k1)
      endif
    end function cell_atom

    subroutine add_vector(v, f, g)
      real(dp), intent(inout) :: v(n3)
      real(dp), intent(in)    :: f, g(n3)
      v = v + f*g
    end subroutine add_vector

    subroutine add_square(h1, f, g)
      real(dp), intent(inout) :: h1(n3,n3)
      real(dp), intent(in)    :: f, g(n3)
      integer(is) :: x1, y1
      real(dp)    :: t
      do y1 = 1, n3
         t = f*g(y1)
         if (t == 0.0_dp) cycle
         do x1 = 1, y1
            h1(x1,y1) = h1(x1,y1) + t*g(x1)
         enddo
      enddo
    end subroutine add_square

    ! second derivatives b with respect to the atom g, the parent i moves
    ! the other way
    subroutine add_pair(h1, i1, g, b)
      real(dp), intent(inout) :: h1(3,natm,3,natm)
      integer(is), intent(in) :: i1, g
      real(dp), intent(in)    :: b(3,3)
      h1(:,g,:,g) = h1(:,g,:,g) + b
      h1(:,i1,:,i1) = h1(:,i1,:,i1) + b
      h1(:,g,:,i1) = h1(:,g,:,i1) - b
      h1(:,i1,:,g) = h1(:,i1,:,g) - b
    end subroutine add_pair

    subroutine add_triple(h1, i1, l1, m1, bl, bx, bm)
      real(dp), intent(inout) :: h1(3,natm,3,natm)
      integer(is), intent(in) :: i1, l1, m1
      real(dp), intent(in)    :: bl(3,3), bx(3,3), bm(3,3)
      real(dp) :: bt(3,3), li(3,3), mi(3,3)
      bt = transpose(bx)
      li = bl + bx
      mi = bm + bt
      h1(:,l1,:,l1) = h1(:,l1,:,l1) + bl
      h1(:,m1,:,m1) = h1(:,m1,:,m1) + bm
      h1(:,l1,:,m1) = h1(:,l1,:,m1) + bx
      h1(:,m1,:,l1) = h1(:,m1,:,l1) + bt
      h1(:,l1,:,i1) = h1(:,l1,:,i1) - li
      h1(:,i1,:,l1) = h1(:,i1,:,l1) - transpose(li)
      h1(:,m1,:,i1) = h1(:,m1,:,i1) - mi
      h1(:,i1,:,m1) = h1(:,i1,:,m1) - transpose(mi)
      h1(:,i1,:,i1) = h1(:,i1,:,i1) + li + mi
    end subroutine add_triple

  end subroutine wderiv_second

end module grid_wderiv_second
