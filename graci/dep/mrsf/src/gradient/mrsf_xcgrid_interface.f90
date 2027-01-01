!**********************************************************************
! mrsf_xcgrid_interface: C-bound entry points of the grid module
!**********************************************************************
module mrsf_xcgrid_interface

  use iso_c_binding
  use mrsf_constants
  use mrsf_global
  use mrsf_io
  use mrsf_xcgrid

  implicit none

contains

  subroutine mrsf_xc_add_block_c(ib1, ao1) bind(c, name='mrsf_xc_add_block')
    integer(is), intent(in) :: ib1
    real(dp), intent(in)    :: ao1(*)
    call xc_add_block(ib1, ao1)
  end subroutine mrsf_xc_add_block_c

  subroutine mrsf_xc_free_c() bind(c, name='mrsf_xc_free')
    call xc_free()
  end subroutine mrsf_xc_free_c

  subroutine mrsf_xc_begin_c(nvec1, k1, Lfac1, Rfac1, rch1) bind(c, name='mrsf_xc_begin')
    integer(is), intent(in) :: nvec1, k1, rch1(2,nvec1)
    real(dp), intent(in)    :: Lfac1(nao_g,k1,2,nvec1), Rfac1(nao_g,k1,2,nvec1)
    call xc_begin(nvec1, k1, Lfac1, Rfac1, rch1)
  end subroutine mrsf_xc_begin_c

  subroutine mrsf_xc_block_c(ib1, ao1) bind(c, name='mrsf_xc_block')
    integer(is), intent(in) :: ib1
    real(dp), intent(in)    :: ao1(*)
    call xc_block(ib1, ao1)
  end subroutine mrsf_xc_block_c

  subroutine mrsf_xc_cached_c() bind(c, name='mrsf_xc_cached')
    call xc_cached()
  end subroutine mrsf_xc_cached_c

  subroutine mrsf_xc_end_c(wanthp1, wanthh1, VHP1, VHH1) bind(c, name='mrsf_xc_end')
    logical(c_bool), intent(in) :: wanthp1, wanthh1
    real(dp), intent(out)       :: VHP1(nocca,nvirb,2,nvcur), VHH1(nocca,nocca,2,nvcur)
    call xc_end(logical(wanthp1), logical(wanthh1), VHP1, VHH1)
  end subroutine mrsf_xc_end_c

  subroutine mrsf_xc_probe_end_c(t1) bind(c, name='mrsf_xc_probe_end')
    real(dp), intent(out) :: t1(nao_g,3,nvcur+1)
    call xc_probe_end(t1)
  end subroutine mrsf_xc_probe_end_c

  subroutine mrsf_xc_init_grid_c(nao1, ngrid1, ncomp1, nv1, nblocks1, gbeg1, gend1, wgt1, CH1, CP1, cache1) &
       bind(c, name='mrsf_xc_init_grid')
    integer(is), intent(in) :: nao1, ngrid1, ncomp1, nv1, nblocks1
    integer(is), intent(in) :: gbeg1(nblocks1), gend1(nblocks1)
    real(dp), intent(in)    :: wgt1(ngrid1)
    real(dp), intent(in)    :: CH1(nao1,nocca), CP1(nao1,nvirb)
    logical(c_bool), intent(in) :: cache1
    call xc_init_grid(nao1, ngrid1, ncomp1, nv1, nblocks1, gbeg1, gend1, wgt1, CH1, CP1, logical(cache1))
  end subroutine mrsf_xc_init_grid_c

  subroutine mrsf_xc_set_symmetry_c(irrH1, irrP1) bind(c, name='mrsf_xc_set_symmetry')
    integer(is), intent(in) :: irrH1(nocca), irrP1(nvirb)
    call xc_set_symmetry(irrH1, irrP1)
  end subroutine mrsf_xc_set_symmetry_c

  subroutine mrsf_xc_set_ref_kernel_c(ngrid1, nv1, vxc1, fxc1) bind(c, name='mrsf_xc_set_ref_kernel')
    integer(is), intent(in) :: ngrid1, nv1
    real(dp), intent(in)    :: vxc1(ngrid1,nv1,2), fxc1(ngrid1,nv1,2,nv1,2)
    call xc_set_ref_kernel(ngrid1, nv1, vxc1, fxc1)
  end subroutine mrsf_xc_set_ref_kernel_c

  subroutine mrsf_xc_probe_begin_q_c(nst1, nexp1, Bexp1, maxnb1, nb1, idx1, S1) bind(c, name='mrsf_xc_probe_begin_q')
    integer(is), intent(in) :: nst1, nexp1, maxnb1, nb1(2,nst1), idx1(maxnb1,2,nst1)
    real(dp), intent(in)    :: Bexp1(nao_g,max(nexp1,1)), S1(maxnb1,maxnb1,2,nst1)
    call xc_probe_begin_q(nst1, nexp1, Bexp1, maxnb1, nb1, idx1, S1)
  end subroutine mrsf_xc_probe_begin_q_c

  subroutine mrsf_xc_probe_super_c(ib01, nsub1, ng1, nc21, ao1) bind(c, name='mrsf_xc_probe_super')
    integer(is), intent(in) :: ib01, nsub1, ng1, nc21
    real(dp), intent(in)    :: ao1(*)
    call xc_probe_super(ib01, nsub1, ng1, nc21, ao1)
  end subroutine mrsf_xc_probe_super_c

  subroutine mrsf_xc_timings_c() bind(c, name='mrsf_xc_timings')
    call xc_timings()
  end subroutine mrsf_xc_timings_c

end module mrsf_xcgrid_interface
