!**********************************************************************
! sym_interface: bind(C) entry points of libsym (stateless)
!
!   sym_group_info       tables of a group
!   sym_atom_images      images of the atoms, orbits of the atoms
!   sym_symmetric_coords a geometry made symmetric to the last bit
!   sym_function_tables  images and signs of the basis functions
!   sym_project_matrix   projection of a matrix onto an irrep
!   sym_project_columns  projection of columns onto an irrep
!   sym_column_irreps    irreps of columns
!   sym_project_vectors  projection of Cartesian vectors on the atoms
!   sym_project_fitted   symmetric projection of fitted three-index
!                        quantities at the representative functions
!   sym_so_tables        symmetry-adapted functions of a basis
!   sym_so_layout        layout of the blocks of a matrix in that basis
!   sym_to_blocks        matrix -> blocks of an irrep
!   sym_from_blocks      blocks -> totally symmetric matrix
!   sym_unique_points    symmetry-unique points and orbit sizes
!   sym_check_images     a table of atom images can serve a petite list
!   sym_lead_atoms       atoms that lead representative triples
!   sym_triple_weights   petite-list weights of triples of atoms
!   sym_pair_weights     petite-list weights of pairs of atoms
!
! The library holds no session: every routine receives the group code
! and the tables it needs, so the callers (Python, libscf, ...) keep
! the tables of their own molecules.
!
! Conventions: group codes of sym_constants (PySCF's order of the point
! groups); irreps by PySCF's irrep ids (0, 1, ...); atoms, functions
! and points are numbered from 1 in all tables. Arrays are passed by
! address in Fortran (column-major) order: float64 ('dptr') and int32
! ('iptr') from Python with no copy. ierr = 0 on success.
!**********************************************************************
module sym_interface

  use iso_c_binding
  use sym_constants
  use sym_group
  use sym_atoms
  use sym_basis
  use sym_so
  use sym_project
  use sym_points

  implicit none

contains

  !--------------------------------------------------------------------
  ! sym_group_info
  !   ops(3,8)      signs of x, y, z under the operations
  !   chi(8,8)      chi(operation, irrep)
  !   prod(8,8)     irrep id of the product of two irreps
  !   opname(3,8), irrname(3,8)   names as character codes
  !--------------------------------------------------------------------
  subroutine sym_group_info_c(code, nop, ops, chi, prod, opname, irrname, ierr) &
       bind(c, name='sym_group_info')

    integer(is), intent(in)  :: code
    integer(is), intent(out) :: nop, ops(3,maxop), chi(maxop,maxop), prod(maxop,maxop)
    integer(is), intent(out) :: opname(3,maxop), irrname(3,maxop), ierr

    type(sym_group_t) :: g
    integer(is)       :: i, c

    nop = 0
    ops = 0
    chi = 0
    prod = 0
    opname = 32
    irrname = 32

    call group_tables(code, g, ierr)
    if (ierr /= 0) return

    nop = g%nop
    ops = g%ops
    chi = g%chi
    prod(1:g%nirr,1:g%nirr) = g%prod(1:g%nirr,1:g%nirr) - 1
    do i = 1, g%nop
       do c = 1, 3
          opname(c,i)  = ichar(g%opname(i)(c:c))
          irrname(c,i) = ichar(g%irrname(i)(c:c))
       end do
    end do

  end subroutine sym_group_info_c

  !--------------------------------------------------------------------
  ! sym_atom_images
  !   R(3,natm)      coordinates in the standard orientation
  !   kind(natm)     labels of the atoms (same element and basis)
  !   tol            largest distance of an image from an atom
  !   img(natm,nop)  images of the atoms
  !   nuniq, uniq, mult, orbit   orbits (sym_atoms)
  !   dev            largest distance of an image from its atom
  !   ierr           1: unknown group; 11: the geometry does not have
  !                  the group; 12: two atoms with the same image
  !--------------------------------------------------------------------
  subroutine sym_atom_images_c(code, natm, R, kind, tol, img, nuniq, uniq, mult, orbit, dev, ierr) &
       bind(c, name='sym_atom_images')

    integer(is), intent(in)  :: code, natm, kind(natm)
    real(dp), intent(in)     :: R(3,natm), tol
    integer(is), intent(out) :: img(natm,*), nuniq, uniq(natm), mult(natm), orbit(natm), ierr
    real(dp), intent(out)    :: dev

    type(sym_group_t) :: g

    nuniq = 0
    dev = 0.0_dp
    call group_tables(code, g, ierr)
    if (ierr /= 0) return

    call atom_images(g, natm, R, kind, tol, img, dev, ierr)
    if (ierr /= 0) then
       ierr = ierr + 10
       return
    end if

    call atom_orbits(natm, g%nop, img, nuniq, uniq, mult, orbit)

  end subroutine sym_atom_images_c

  !--------------------------------------------------------------------
  ! sym_symmetric_coords: the coordinates R(3,natm) (standard
  ! orientation, symmetric within the tolerance of sym_atom_images) are
  ! replaced by a geometry that has the group to the last bit
  !   img(natm,nop)   images of the atoms
  !--------------------------------------------------------------------
  subroutine sym_symmetric_coords_c(code, natm, img, R, ierr) bind(c, name='sym_symmetric_coords')

    integer(is), intent(in)  :: code, natm, img(natm,*)
    real(dp), intent(inout)  :: R(3,natm)
    integer(is), intent(out) :: ierr

    type(sym_group_t) :: g

    call group_tables(code, g, ierr)
    if (ierr /= 0) return

    call symmetric_geometry(g, natm, img, R)

  end subroutine sym_symmetric_coords_c

  !--------------------------------------------------------------------
  ! sym_function_tables
  !   img(natm,nop)   images of the atoms
  !   fatom(nfn)      atom of every function
  !   par(3,nfn)      parities of every function in x, y, z
  !   fimg(nfn,nop), fsgn(nfn,nop)   images and signs
  !   ierr            1: unknown group; 11, 12, 13: see sym_basis
  !--------------------------------------------------------------------
  subroutine sym_function_tables_c(code, natm, img, nfn, fatom, par, fimg, fsgn, ierr) &
       bind(c, name='sym_function_tables')

    integer(is), intent(in)  :: code, natm, img(natm,*), nfn, fatom(nfn), par(3,nfn)
    integer(is), intent(out) :: fimg(nfn,*), fsgn(nfn,*), ierr

    type(sym_group_t) :: g

    call group_tables(code, g, ierr)
    if (ierr /= 0) return

    call function_tables(g, natm, img, nfn, fatom, par, fimg, fsgn, ierr)
    if (ierr /= 0) ierr = ierr + 10

  end subroutine sym_function_tables_c

  !--------------------------------------------------------------------
  ! sym_project_matrix: B = projection of A onto the irrep (B is not A)
  !   ierr   1: unknown group; 2: unknown irrep
  !--------------------------------------------------------------------
  subroutine sym_project_matrix_c(code, irrep, n, fimg, fsgn, A, B, ierr) &
       bind(c, name='sym_project_matrix')

    integer(is), intent(in)  :: code, irrep, n, fimg(n,*), fsgn(n,*)
    real(dp), intent(in)     :: A(n,n)
    real(dp), intent(out)    :: B(n,n)
    integer(is), intent(out) :: ierr

    type(sym_group_t) :: g

    call checked_group(code, irrep, g, ierr)
    if (ierr /= 0) return

    call project_matrix(g%nop, g%chi(1:g%nop,irrep+1), n, fimg, fsgn, A, B)

  end subroutine sym_project_matrix_c

  !--------------------------------------------------------------------
  ! sym_project_columns: the columns of Y are replaced by their
  ! projections onto the irrep
  !--------------------------------------------------------------------
  subroutine sym_project_columns_c(code, irrep, n, fimg, fsgn, ncol, Y, ierr) &
       bind(c, name='sym_project_columns')

    integer(is), intent(in)  :: code, irrep, n, fimg(n,*), fsgn(n,*), ncol
    real(dp), intent(inout)  :: Y(n,ncol)
    integer(is), intent(out) :: ierr

    type(sym_group_t) :: g

    call checked_group(code, irrep, g, ierr)
    if (ierr /= 0) return

    call project_columns(g%nop, g%chi(1:g%nop,irrep+1), n, fimg, fsgn, ncol, Y)

  end subroutine sym_project_columns_c

  !--------------------------------------------------------------------
  ! sym_column_irreps: irrep id of every column of Y and the norm of
  ! the part of the column outside that irrep
  !--------------------------------------------------------------------
  subroutine sym_column_irreps_c(code, n, fimg, fsgn, ncol, Y, irr, resid, ierr) &
       bind(c, name='sym_column_irreps')

    integer(is), intent(in)  :: code, n, fimg(n,*), fsgn(n,*), ncol
    real(dp), intent(in)     :: Y(n,ncol)
    integer(is), intent(out) :: irr(ncol), ierr
    real(dp), intent(out)    :: resid(ncol)

    type(sym_group_t) :: g

    call group_tables(code, g, ierr)
    if (ierr /= 0) return

    call column_irreps(g%nop, g%chi, n, fimg, fsgn, ncol, Y, irr, resid)
    irr = irr - 1

  end subroutine sym_column_irreps_c

  !--------------------------------------------------------------------
  ! sym_project_vectors: Cartesian vectors on the atoms, v(3,natm,nvec),
  ! are replaced by their projections onto the irrep
  !--------------------------------------------------------------------
  subroutine sym_project_vectors_c(code, irrep, natm, img, nvec, v, ierr) &
       bind(c, name='sym_project_vectors')

    integer(is), intent(in)  :: code, irrep, natm, img(natm,*), nvec
    real(dp), intent(inout)  :: v(3,natm,nvec)
    integer(is), intent(out) :: ierr

    type(sym_group_t) :: g

    call checked_group(code, irrep, g, ierr)
    if (ierr /= 0) return

    call project_vectors(g%nop, g%ops(:,1:g%nop), g%chi(1:g%nop,irrep+1), natm, img, nvec, v)

  end subroutine sym_project_vectors_c

  !--------------------------------------------------------------------
  ! sym_project_fitted: totally symmetric projection of the slices
  ! A(:,:,Q) of a fitted quantity at the functions Q that are the
  ! smallest of their images (for petite lists, see project_fitted)
  !   pimg(naux,nsym), psgn(naux,nsym)  images and signs of the
  !       functions under a group of operations (columns of the tables of
  !       sym_function_tables)
  !   ch1(n1,nsym), ch2(n2,nsym)  characters (+-1) of the indices 1, 2
  !   ierr   1: sizes; 2: an image outside 1..naux or a sign or
  !          character that is not +-1
  !--------------------------------------------------------------------
  subroutine sym_project_fitted_c(nsym, naux, pimg, psgn, n1, ch1, n2, ch2, A, ierr) &
       bind(c, name='sym_project_fitted')

    integer(is), intent(in)  :: nsym, naux, n1, n2
    integer(is), intent(in)  :: pimg(naux,*), psgn(naux,*), ch1(n1,*), ch2(n2,*)
    real(dp), intent(inout)  :: A(n1,n2,*)
    integer(is), intent(out) :: ierr

    ierr = 1
    if (min(nsym, naux, n1, n2) < 1) return
    ierr = 2
    if (minval(pimg(:,1:nsym)) < 1 .or. maxval(pimg(:,1:nsym)) > naux) return
    if (any(abs(psgn(:,1:nsym)) /= 1) .or. any(abs(ch1(:,1:nsym)) /= 1) .or. &
         any(abs(ch2(:,1:nsym)) /= 1)) return
    ierr = 0

    call project_fitted(nsym, naux, pimg, psgn, n1, ch1, n2, ch2, A)

  end subroutine sym_project_fitted_c

  !--------------------------------------------------------------------
  ! sym_so_tables: symmetry-adapted functions (sym_so) of a basis with
  ! the images fimg(n,nop) and signs fsgn(n,nop)
  !   nso(8)      functions of every irrep
  !   idx(n,8)    the SO of every irrep that contains a function (0: none)
  !   coef(n,8)   its coefficient
  !   ln(n)       length of the orbit of a function
  !   ierr        1: unknown group; 2: an image outside 1..n or a sign
  !               that is not +-1; 3: the SOs are not a complete basis
  !               (the tables are not those of a group)
  !--------------------------------------------------------------------
  subroutine sym_so_tables_c(code, n, fimg, fsgn, nso, idx, coef, ln, ierr) &
       bind(c, name='sym_so_tables')

    integer(is), intent(in)  :: code, n, fimg(n,*), fsgn(n,*)
    integer(is), intent(out) :: nso(maxop), idx(n,maxop), ln(n), ierr
    real(dp), intent(out)    :: coef(n,maxop)

    type(sym_group_t) :: g

    call group_tables(code, g, ierr)
    if (ierr /= 0) return
    ierr = 2
    if (n < 1) return
    if (minval(fimg(:,1:g%nop)) < 1 .or. maxval(fimg(:,1:g%nop)) > n) return
    if (any(abs(fsgn(:,1:g%nop)) /= 1)) return
    ierr = 0

    call so_tables(g%nop, g%chi, n, fimg, fsgn, nso, idx, coef, ln)
    if (sum(nso) /= n) ierr = 3

  end subroutine sym_so_tables_c

  !--------------------------------------------------------------------
  ! sym_so_layout: offsets off(8,8) of the blocks (g,h), g >= h, of a
  ! matrix of the given irrep (-1: no such block) and their total size
  !--------------------------------------------------------------------
  subroutine sym_so_layout_c(code, irrep, nso, off, ntot, ierr) bind(c, name='sym_so_layout')

    integer(is), intent(in)  :: code, irrep, nso(maxop)
    integer(is), intent(out) :: off(maxop,maxop), ntot, ierr

    type(sym_group_t) :: g

    call checked_group(code, irrep, g, ierr)
    if (ierr /= 0) return
    call so_layout(g%nirr, g%prod, nso, irrep+1_is, off, ntot)

  end subroutine sym_so_layout_c

  !--------------------------------------------------------------------
  ! sym_to_blocks: the blocks (g,h), g >= h, g x h = irrep, of the
  ! matrix A(n,n) in the SO basis; ntot from sym_so_layout
  !--------------------------------------------------------------------
  subroutine sym_to_blocks_c(code, irrep, n, nso, idx, coef, A, ntot, blocks, ierr) &
       bind(c, name='sym_to_blocks')

    integer(is), intent(in)  :: code, irrep, n, nso(maxop), idx(n,maxop), ntot
    real(dp), intent(in)     :: coef(n,maxop), A(n,n)
    real(dp), intent(out)    :: blocks(ntot)
    integer(is), intent(out) :: ierr

    type(sym_group_t) :: g

    call checked_group(code, irrep, g, ierr)
    if (ierr /= 0) return
    call matrix_to_blocks(g%nirr, g%prod, n, nso, idx, coef, irrep+1_is, A, ntot, blocks)

  end subroutine sym_to_blocks_c

  !--------------------------------------------------------------------
  ! sym_from_blocks: the matrix A(n,n) from the blocks of a totally
  ! symmetric matrix in the SO basis
  !--------------------------------------------------------------------
  subroutine sym_from_blocks_c(code, n, nso, idx, coef, ntot, blocks, A, ierr) &
       bind(c, name='sym_from_blocks')

    integer(is), intent(in)  :: code, n, nso(maxop), idx(n,maxop), ntot
    real(dp), intent(in)     :: coef(n,maxop), blocks(ntot)
    real(dp), intent(out)    :: A(n,n)
    integer(is), intent(out) :: ierr

    type(sym_group_t) :: g

    call group_tables(code, g, ierr)
    if (ierr /= 0) return
    call blocks_to_matrix(g%nirr, g%prod, n, nso, idx, coef, ntot, blocks, A)

  end subroutine sym_from_blocks_c

  !--------------------------------------------------------------------
  ! sym_unique_points
  !   xyz(3,npts)     points in the standard orientation
  !   tol             coordinates below tol in magnitude count as 0
  !   nuniq           number of symmetry-unique points
  !   index(npts)     the unique points (first nuniq entries)
  !   mult(npts)      sizes of their orbits (first nuniq entries)
  !   ierr            1: unknown group; 2: the orbit sizes do not add up
  !                   to npts (the point set is not invariant)
  !--------------------------------------------------------------------
  subroutine sym_unique_points_c(code, npts, xyz, tol, nuniq, index, mult, ierr) &
       bind(c, name='sym_unique_points')

    integer(is), intent(in)  :: code, npts
    real(dp), intent(in)     :: xyz(3,npts), tol
    integer(is), intent(out) :: nuniq, index(npts), mult(npts), ierr

    type(sym_group_t) :: g
    integer(ib)       :: ntot

    nuniq = 0
    call group_tables(code, g, ierr)
    if (ierr /= 0) return

    call unique_points(g%nop, g%ops(:,1:g%nop), npts, xyz, tol, nuniq, index, mult, ntot)
    if (ntot /= int(npts, ib)) ierr = 2

  end subroutine sym_unique_points_c

  !--------------------------------------------------------------------
  ! sym_check_images: the table simg(natm,nsym) of atom images under a
  ! set of operations (columns of the table of sym_atom_images: a group
  ! or one of its subgroups) can serve the petite-list routines below,
  ! which do not test it again
  !   ierr   1: a column is not a permutation of the atoms; 2: the first
  !          column is not the identity; 3: the set is not closed;
  !          4: the permutations are not repeated equally often
  !--------------------------------------------------------------------
  subroutine sym_check_images_c(natm, nsym, simg, ierr) bind(c, name='sym_check_images')

    integer(is), intent(in)  :: natm, nsym, simg(natm,*)
    integer(is), intent(out) :: ierr

    ierr = 1
    if (natm < 1 .or. nsym < 1) return
    call images_check(natm, nsym, simg, ierr)

  end subroutine sym_check_images_c

  !--------------------------------------------------------------------
  ! sym_lead_atoms: lead(c) = 1 if the atom c is the smallest of its
  ! images, that is, if triples with the lead atom c can be
  ! representatives; 0 otherwise
  !--------------------------------------------------------------------
  subroutine sym_lead_atoms_c(natm, nsym, simg, lead, ierr) bind(c, name='sym_lead_atoms')

    integer(is), intent(in)  :: natm, nsym, simg(natm,*)
    integer(is), intent(out) :: lead(natm), ierr

    ierr = 1
    if (natm < 1 .or. nsym < 1) return
    ierr = 0
    call lead_atoms(natm, nsym, simg, lead)

  end subroutine sym_lead_atoms_c

  !--------------------------------------------------------------------
  ! sym_triple_weights: petite-list weights w(i) of the triples of the
  ! lead atom c with the atoms a and b(i), i = 1..nb: the size of the
  ! orbit if the triple is the representative of its orbit, else 0
  !   simg(natm,nsym)  images of the atoms (sym_check_images)
  !   ordered          1: triples (c; a, b) with an ordered pair (a, b)
  !                    0: triples (c; {a, b}) with an unordered pair
  !   ierr             1: an atom outside 1..natm
  ! No saved state: may be called from several threads at once.
  !--------------------------------------------------------------------
  subroutine sym_triple_weights_c(natm, nsym, simg, ordered, c, a, nb, b, w, ierr) &
       bind(c, name='sym_triple_weights')

    integer(is), intent(in)  :: natm, nsym, simg(natm,*), ordered, c, a, nb, b(*)
    integer(is), intent(out) :: w(*), ierr

    ierr = 1
    if (min(c, a) < 1 .or. max(c, a) > natm .or. nsym < 1) return
    ierr = 0
    if (nb < 1) return
    if (minval(b(1:nb)) < 1 .or. maxval(b(1:nb)) > natm) then
       ierr = 1
       return
    end if
    call triple_weights(natm, nsym, simg, ordered /= 0, c, a, nb, b, w)

  end subroutine sym_triple_weights_c

  !--------------------------------------------------------------------
  ! sym_pair_weights: petite-list weights w(i) of the unordered pairs
  ! {a, b(i)}, i = 1..nb (arguments as sym_triple_weights)
  !--------------------------------------------------------------------
  subroutine sym_pair_weights_c(natm, nsym, simg, a, nb, b, w, ierr) bind(c, name='sym_pair_weights')

    integer(is), intent(in)  :: natm, nsym, simg(natm,*), a, nb, b(*)
    integer(is), intent(out) :: w(*), ierr

    ierr = 1
    if (a < 1 .or. a > natm .or. nsym < 1) return
    ierr = 0
    if (nb < 1) return
    if (minval(b(1:nb)) < 1 .or. maxval(b(1:nb)) > natm) then
       ierr = 1
       return
    end if
    call pair_weights(natm, nsym, simg, a, nb, b, w)

  end subroutine sym_pair_weights_c

  !--------------------------------------------------------------------
  ! checked_group: tables of the group, with a check of the irrep id
  !--------------------------------------------------------------------
  subroutine checked_group(code, irrep, g, ierr)

    integer(is), intent(in)        :: code, irrep
    type(sym_group_t), intent(out) :: g
    integer(is), intent(out)       :: ierr

    call group_tables(code, g, ierr)
    if (ierr /= 0) return
    if (irrep < 0 .or. irrep >= g%nirr) ierr = 2

  end subroutine checked_group

end module sym_interface
