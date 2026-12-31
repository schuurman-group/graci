!**********************************************************************
! scf_hess_field: a uniform electric field as three more perturbations
! next to the displacements of the nuclei. H' = r_F gives the vectors
!   b^F_k = 2 n_k r_F X_k ,
! which join the displacements of their irrep in the linear equations
! (columns behind the hx_n(G) displacements in hx_b; the irrep of r_F has
! a translation, so its block exists). With the second-order energies
! e2 of cphf_solve, stationary in all first-order orbitals:
!   dmu_F/dx = Z_A delta_(F,a) + 2 sum_(m; n on A) D_mn <m|r_F d_a n>
!              - b^F.(X U^x) - e2(x,F)            (x: direction a of A)
!   alpha_FG = -e2(F,G) .
!**********************************************************************
module scf_hess_field

  use scf_constants
  use scf_cint
  use scf_sym
  use scf_df, only: Xy
  use scf_resp_blocks
  use scf_hess

  implicit none

  ! vectors of the linear equations per irrep; irrep and column of the
  ! field components
  integer(is) :: hf_n(8) = 0, hf_g(3) = 1, hf_c(3) = 0

  external :: dgemm
  private  :: dgemm

contains

!######################################################################
! field_none: only the displacements
!######################################################################
  subroutine field_none()
    hf_n = hx_n
  end subroutine field_none

!######################################################################
! field_add: b^F behind the displacements in hx_b (after hess_first);
! dip(nao,nao,3): integrals of x, y, z
!######################################################################
  subroutine field_add(dip)

    real(dp), intent(in)  :: dip(rb_nao,rb_nao,3)
    real(dp), allocatable :: bf(:,:,:), T(:,:,:)
    integer(is) :: F, G, gk, gm, i, k

    hf_n = hx_n
    do F = 1, 3
       hf_g(F) = 1
       do G = 1, nir
          if (nir > 1 .and. all(sym_chi(1:sym_nop,G) == sym_ops(F,1:sym_nop))) hf_g(F) = G
       enddo
       hf_n(hf_g(F)) = hf_n(hf_g(F)) + 1
       hf_c(F) = hf_n(hf_g(F))
    enddo

    allocate(bf(rb_nao,rb_ka,3))
    do F = 1, 3
       call dgemm('N', 'N', rb_nao, rb_ka, rb_nao, 2.0_dp, dip(1,1,F), rb_nao, Xy, rb_nao, 0.0_dp, bf(1,1,F), rb_nao)
       do k = 1, rb_ka
          bf(:,k,F) = rb_occ(k)*bf(:,k,F)
       enddo
    enddo
    do G = 1, nir
       if (hf_n(G) == hx_n(G)) cycle
       do gk = 1, nir
          gm = prd(G,gk)
          allocate(T(max(rb_fn(gm),1),max(rb_no(gk),1),hf_n(G)))
          T = 0.0_dp
          if (hx_n(G) > 0) T(:,:,1:hx_n(G)) = hx_b(G,gk)%a(:,:,1:hx_n(G))
          do F = 1, 3
             if (hf_g(F) /= G) cycle
             do i = 1, rb_no(gk)
                call rb_rows(gm, 1_is, bf(1,rb_col(i,gk),F), T(1,i,hf_c(F)))
             enddo
          enddo
          call move_alloc(T, hx_b(G,gk)%a)
       enddo
    enddo
    deallocate(bf)

  end subroutine field_add

!######################################################################
! field_results: derivatives of the dipole moment dmu(F,x) and
! polarizability, from the second-order energies e2 (cphf_solve), the
! density D and the integrals dn(n,m,a,F) = <m|r_F d_a n>
!######################################################################
  subroutine field_results(natm, zc, D, dn, e2, dmu, polar)

    integer(is), intent(in) :: natm
    real(dp), intent(in)    :: zc(natm), D(rb_nao,rb_nao), dn(rb_nao,rb_nao,3,3)
    type(r2_t), intent(in)  :: e2(8)
    real(dp), intent(out)   :: dmu(3,3*natm), polar(3,3)

    real(dp), allocatable :: P(:,:), w(:)
    integer(is) :: F, F2, G, gk, gm, A, k, s, n, m, x, xs, nm, no1, nf
    real(dp)    :: t

    dmu = 0.0_dp
    polar = 0.0_dp
    ! nuclei and moving basis functions
    do F = 1, 3
       do A = 1, natm
          dmu(F,3*(A-1)+F) = zc(A)
       enddo
       do k = 1, 3
          do s = 1, cn_ao
             x = 3*(sha(s)-1) + k
             t = 0.0_dp
             do m = 1, rb_nao
                do n = sho(s)+1, sho(s)+shn(s)
                   t = t + D(n,m)*dn(n,m,k,F)
                enddo
             enddo
             dmu(F,x) = dmu(F,x) + 2.0_dp*t
          enddo
       enddo
    enddo

    ! orbitals: overlap response (X U^x) and rotations
    do F = 1, 3
       G = hf_g(F)
       allocate(w(max(hx_n(G),1)))
       w = 0.0_dp
       do gk = 1, nir
          gm = prd(G,gk)
          nm = rb_no(gm); no1 = rb_no(gk); nf = rb_fn(gm)
          if (nm == 0 .or. no1 == 0 .or. nf == 0) cycle
          allocate(P(nm,no1))
          call dgemm('T', 'N', nm, no1, nf, 1.0_dp, rb_x(gm)%a, nf, hx_b(G,gk)%a(1,1,hf_c(F)), nf, 0.0_dp, P, nm)
          do xs = 1, hx_n(G)
             w(xs) = w(xs) + sum(P*hx_u(G,gk)%a(:,:,xs))
          enddo
          deallocate(P)
       enddo
       do xs = 1, hx_n(G)
          w(xs) = w(xs) + e2(G)%a(xs,hf_c(F))
       enddo
       do x = 1, 3*natm
          if (hx_idx(x,G) > 0) dmu(F,x) = dmu(F,x) - hx_coef(x,G)*w(hx_idx(x,G))
       enddo
       deallocate(w)
       do F2 = 1, 3
          if (hf_g(F2) == G) polar(F,F2) = -e2(G)%a(hf_c(F),hf_c(F2))
       enddo
    enddo

  end subroutine field_results

end module scf_hess_field
