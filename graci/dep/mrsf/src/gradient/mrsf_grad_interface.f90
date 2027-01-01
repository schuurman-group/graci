!**********************************************************************
! mrsf_grad_interface: C-bound entry points of the gradient kernels.
! All arrays are passed by address in Fortran (column-major) order with
! the dimensions of the loaded MRSF space (nocca, nvirb, naux, nmo).
!**********************************************************************
module mrsf_grad_interface

  use iso_c_binding
  use mrsf_constants
  use mrsf_global
  use mrsf_io
  use mrsf_gradient
  use mrsf_sgrad, only: sg_rotate

  implicit none

contains

  subroutine mrsf_grad_init_c(erifile1, ierr1) bind(c, name='mrsf_grad_init')
    character(kind=c_char), intent(in) :: erifile1(*)
    integer(is), intent(out)           :: ierr1
    character(len=255)                 :: fname
    call c2fstr(erifile1, fname)
    call grad_init(fname, ierr1)
  end subroutine mrsf_grad_init_c

  subroutine mrsf_grad_free_c() bind(c, name='mrsf_grad_free')
    call grad_free()
  end subroutine mrsf_grad_free_c

  subroutine mrsf_grad_bso_c(bso1) bind(c, name='mrsf_grad_bso')
    real(dp), intent(out) :: bso1(naux,nmo,2)
    call grad_bso(bso1)
  end subroutine mrsf_grad_bso_c

  subroutine mrsf_gfock_c(nvec1, cx1, flags1, Ahh1, Za1, Zb1, jq1, Ghpa1, Ghpb1, &
       Ghha1, Ghhb1) bind(c, name='mrsf_gfock')
    integer(is), intent(in) :: nvec1, flags1
    real(dp), intent(in)    :: cx1
    real(dp), intent(in)    :: Ahh1(nocca,nocca,nvec1), Za1(nvirb,nocca,nvec1), &
                               Zb1(nvirb,nocca,nvec1), jq1(naux,nvec1)
    real(dp), intent(out)   :: Ghpa1(nocca,nvirb,nvec1), Ghpb1(nocca,nvirb,nvec1), &
                               Ghha1(nocca,nocca,nvec1), Ghhb1(nocca,nocca,nvec1)
    call gfock(nvec1, cx1, flags1, Ahh1, Za1, Zb1, jq1, Ghpa1, Ghpb1, Ghha1, Ghhb1)
  end subroutine mrsf_gfock_c

  subroutine mrsf_jblocks_c(nvec1, jq1, JHH1, JHP1, JPP1) bind(c, name='mrsf_jblocks')
    integer(is), intent(in) :: nvec1
    real(dp), intent(in)    :: jq1(naux,nvec1)
    real(dp), intent(out)   :: JHH1(nocca,nocca,nvec1), JHP1(nocca,nvirb,nvec1), &
                               JPP1(nvirb,nvirb,nvec1)
    call jblocks(nvec1, jq1, JHH1, JHP1, JPP1)
  end subroutine mrsf_jblocks_c

  subroutine mrsf_grad_state_c(nset1, cx1, dqf1, Xt1, LaH1, LaP1, LbH1, LbP1, Ghh1, Fhp1, Yf1, &
       Sq1, gpp1, KTHP1, KTHH1, jC1, jO1, dq1) bind(c, name='mrsf_grad_state')
    integer(is), intent(in) :: nset1
    real(dp), intent(in)  :: cx1, dqf1(naux), Xt1(nvirb,nocca,nset1)
    real(dp), intent(out) :: dq1(naux)
    real(dp), intent(out) :: LaH1(nocca,nocca), LaP1(nvirb,nocca), LbH1(nocca,nvirb), &
                             LbP1(nvirb,nvirb)
    real(dp), intent(out) :: Ghh1(nocca,nocca,naux), Fhp1(nocca,nvirb,naux), &
                             Yf1(nvirb,nocca,naux,nset1), Sq1(nocca,nocca,naux,nset1), gpp1(naux,naux)
    real(dp), intent(out) :: KTHP1(nocca,nvirb,2), KTHH1(nocca,nocca,2), jC1(naux,nset1,nset1), &
                             jO1(naux,2,2,nset1)
    call grad_state(nset1, cx1, dqf1, Xt1, LaH1, LaP1, LbH1, LbP1, Ghh1, Fhp1, Yf1, Sq1, gpp1, &
         KTHP1, KTHH1, jC1, jO1, dq1)
  end subroutine mrsf_grad_state_c

  subroutine mrsf_grad_dq_c(occ1, dq1) bind(c, name='mrsf_grad_dq')
    real(dp), intent(in)  :: occ1(nmo)
    real(dp), intent(out) :: dq1(naux)
    call grad_dq(occ1, dq1)
  end subroutine mrsf_grad_dq_c

  subroutine mrsf_grad_booq_c(B1) bind(c, name='mrsf_grad_booq')
    real(dp), intent(out) :: B1(nocca,nocca,naux)
    call grad_booq(B1)
  end subroutine mrsf_grad_booq_c

  subroutine mrsf_grad_jq_c(nvec1, Ahh1, Ahp1, jq1) bind(c, name='mrsf_grad_jq')
    integer(is), intent(in) :: nvec1
    real(dp), intent(in)    :: Ahh1(nocca,nocca,nvec1), Ahp1(nvirb,nocca,nvec1)
    real(dp), intent(out)   :: jq1(naux,nvec1)
    call grad_jq(nvec1, Ahh1, Ahp1, jq1)
  end subroutine mrsf_grad_jq_c

  subroutine mrsf_grad_bvec_c(nv1, cls1, U1, out1) bind(c, name='mrsf_grad_bvec')
    integer(is), intent(in) :: nv1, cls1
    real(dp), intent(in)    :: U1(*)
    real(dp), intent(out)   :: out1(naux,nmo,nv1)
    call grad_bvec(nv1, cls1, U1, out1)
  end subroutine mrsf_grad_bvec_c

  subroutine mrsf_grad_bdot_c(nw1, cls1, W1, out1) bind(c, name='mrsf_grad_bdot')
    integer(is), intent(in) :: nw1, cls1
    real(dp), intent(in)    :: W1(*)
    real(dp), intent(out)   :: out1(nmo,nw1)
    call grad_bdot(nw1, cls1, W1, out1)
  end subroutine mrsf_grad_bdot_c

  subroutine mrsf_grad_finish_c(nset1, cx1, dq1, jT1, Ta1, Xt1, wpp1, Za1, Zb1, Sq1, occH1, Ghh1, Fhp1, &
       gpp1, g1, pq1) bind(c, name='mrsf_grad_finish')
    integer(is), intent(in) :: nset1
    real(dp), intent(in)    :: cx1, dq1(naux), jT1(naux), Ta1(nocca,nocca), Xt1(nvirb,nocca,nset1), wpp1(2,2)
    real(dp), intent(in)    :: Za1(nvirb,nocca), Zb1(nvirb,nocca), Sq1(nocca,nocca,naux,nset1)
    real(dp), intent(in)    :: occH1(nocca)
    real(dp), intent(inout) :: Ghh1(nocca,nocca,naux), Fhp1(nocca,nvirb,naux)
    real(dp), intent(in)    :: gpp1(naux,naux)
    real(dp), intent(out)   :: g1(naux,naux), pq1(naux)
    call grad_finish(nset1, cx1, dq1, jT1, Ta1, Xt1, wpp1, Za1, Zb1, Sq1, occH1, Ghh1, Fhp1, gpp1, g1, pq1)
  end subroutine mrsf_grad_finish_c

  subroutine mrsf_grad_reffam_c(cx1, dq1, occH1, Ghh1, g1) bind(c, name='mrsf_grad_reffam')
    real(dp), intent(in)  :: cx1, dq1(naux), occH1(nocca)
    real(dp), intent(out) :: Ghh1(nocca,nocca,naux), g1(naux,naux)
    call grad_reffam(cx1, dq1, occH1, Ghh1, g1)
  end subroutine mrsf_grad_reffam_c

  ! families in the symmetry-adapted auxiliary basis -> B = A L^-1 (sg_rotate)
  subroutine mrsf_metric_rotate_c(n, nq, nso, LG, idx, cf, A, B) bind(c, name='mrsf_metric_rotate')
    integer(is), intent(in) :: n, nq, nso(8), idx(nq,8)
    real(dp), intent(in)    :: LG(*), cf(nq,8), A(n,nq)
    real(dp), intent(out)   :: B(n,nq)
    call sg_rotate(n, nq, nso, LG, idx, cf, A, B)
  end subroutine mrsf_metric_rotate_c

  subroutine mrsf_grad_fam_outer_c(nt1, n11, n21, nq1, i01, i11, j01, j11, Mats1, vecs1, F1) &
       bind(c, name='mrsf_grad_fam_outer')
    integer(is), intent(in) :: nt1, n11, n21, nq1, i01, i11, j01, j11
    real(dp), intent(in)    :: Mats1(*), vecs1(*)
    real(dp), intent(inout) :: F1(*)
    call grad_fam_outer(nt1, n11, n21, nq1, i01, i11, j01, j11, Mats1, vecs1, F1)
  end subroutine mrsf_grad_fam_outer_c

end module mrsf_grad_interface
