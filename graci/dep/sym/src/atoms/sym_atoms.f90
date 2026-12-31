!**********************************************************************
! sym_atoms: images of the atoms under the operations of the group,
! orbits of symmetry-equivalent atoms, and the petite list over pairs
! and triples of atoms.
!
! Petite list (Dupuis and King). A sum over all pairs or triples of
! atoms of terms that an operation R turns into the terms of the image
! (integrals contracted with a totally symmetric density) is the
! projection onto the totally symmetric irrep of the sum over one
! representative t of every orbit, each with the weight
!   m_t = (number of operations) / (operations that leave t unchanged).
! The representative is the smallest image of t:
!   pair {a, b}        images (max(Ra,Rb), min(Ra,Rb))
!   triple (c; {a,b})  images (Rc, max(Ra,Rb), min(Ra,Rb))
!   triple (c; a, b)   images (Rc, Ra, Rb)
! compared entry by entry from the left. The lead atom c of a triple
! is the first key, so that a lead atom that is not the smallest of its
! images has no representatives at all (lead_atoms).
!
! The routines of the petite list take the images of the atoms under a
! set of operations, simg(natm,nsym), and nothing else of the group:
! any subgroup is served by handing over its columns of the table
! (images_check tells whether a table qualifies). They keep no state
! and are called from the threads of the integral kernels, once per
! batch of pairs or triples.
!**********************************************************************
module sym_atoms

  use sym_constants
  use sym_group

  implicit none

contains

  !--------------------------------------------------------------------
  ! atom_images: img(a,k) = the atom onto which operation k maps atom a
  !
  !   R     coordinates in the standard orientation
  !   kind  label of every atom; an atom maps onto an atom of its kind
  !         (same element and basis)
  !   tol   largest distance between an image and the atom it falls on
  !   dev   largest such distance found
  !   ierr  1: an image falls on no atom of the same kind (the geometry
  !            does not have the group)
  !         2: two atoms have the same image
  !--------------------------------------------------------------------
  subroutine atom_images(g, natm, R, kind, tol, img, dev, ierr)

    type(sym_group_t), intent(in) :: g
    integer(is), intent(in)       :: natm, kind(natm)
    real(dp), intent(in)          :: R(3,natm), tol
    integer(is), intent(out)      :: img(natm,g%nop), ierr
    real(dp), intent(out)         :: dev

    integer(is) :: k, a, b, best
    real(dp)    :: x(3), d2, dmin
    logical     :: hit(natm)

    ierr = 0
    dev = 0.0_dp
    img = 0

    do k = 1, g%nop
       hit = .false.
       do a = 1, natm
          x = real(g%ops(:,k), dp)*R(:,a)
          best = 0
          dmin = huge(1.0_dp)
          do b = 1, natm
             if (kind(b) /= kind(a)) cycle
             d2 = sum((R(:,b) - x)**2)
             if (d2 < dmin) then
                dmin = d2
                best = b
             end if
          end do
          dmin = sqrt(dmin)
          if (best == 0 .or. dmin > tol) then
             ierr = 1
             return
          end if
          if (hit(best)) then
             ierr = 2
             return
          end if
          hit(best) = .true.
          img(a,k) = best
          dev = max(dev, dmin)
       end do
    end do

  end subroutine atom_images

  !--------------------------------------------------------------------
  ! atom_orbits: orbits of the atoms under the group
  !
  !   nuniq     number of orbits (symmetry-unique atoms)
  !   uniq(i)   first atom of orbit i
  !   mult(i)   number of atoms in orbit i
  !   orbit(a)  orbit of atom a
  !--------------------------------------------------------------------
  subroutine atom_orbits(natm, nop, img, nuniq, uniq, mult, orbit)

    integer(is), intent(in)  :: natm, nop, img(natm,nop)
    integer(is), intent(out) :: nuniq, uniq(natm), mult(natm), orbit(natm)

    integer(is) :: a, k

    nuniq = 0
    uniq = 0
    mult = 0
    orbit = 0

    do a = 1, natm
       if (orbit(a) /= 0) cycle
       nuniq = nuniq + 1
       uniq(nuniq) = a
       do k = 1, nop
          if (orbit(img(a,k)) == 0) then
             orbit(img(a,k)) = nuniq
             mult(nuniq) = mult(nuniq) + 1
          end if
       end do
    end do

  end subroutine atom_orbits

  !--------------------------------------------------------------------
  ! symmetric_geometry: coordinates X (standard orientation, close to
  ! symmetric) are replaced by a geometry that has the group to the
  ! last bit. The coordinates are projected onto the group (average
  ! over the images); then, for the first atom of every orbit, the
  ! coordinates that an operation of its stabiliser flips are set to
  ! zero, and the other atoms of the orbit are its images, made by
  ! exact sign changes.
  !--------------------------------------------------------------------
  subroutine symmetric_geometry(g, natm, img, X)

    type(sym_group_t), intent(in) :: g
    integer(is), intent(in)       :: natm, img(natm,g%nop)
    real(dp), intent(inout)       :: X(3,natm)

    integer(is) :: a, k, c
    real(dp)    :: P(3,natm), y(3)
    logical     :: done(natm)

    ! projection onto the totally symmetric irrep
    P = 0.0_dp
    do k = 1, g%nop
       do a = 1, natm
          do c = 1, 3
             P(c,a) = P(c,a) + real(g%ops(c,k), dp)*X(c,img(a,k))
          end do
       end do
    end do
    P = P/real(g%nop, dp)

    done = .false.
    do a = 1, natm
       if (done(a)) cycle
       y = P(:,a)
       do k = 1, g%nop
          if (img(a,k) /= a) cycle
          do c = 1, 3
             if (g%ops(c,k) < 0) y(c) = 0.0_dp
          end do
       end do
       do k = 1, g%nop
          do c = 1, 3
             X(c,img(a,k)) = real(g%ops(c,k), dp)*y(c)
             ! no negative zeros
             if (X(c,img(a,k)) == 0.0_dp) X(c,img(a,k)) = 0.0_dp
          end do
          done(img(a,k)) = .true.
       end do
    end do

  end subroutine symmetric_geometry

  !--------------------------------------------------------------------
  ! images_check: simg(natm,nsym) can serve a petite list: every column
  ! is a permutation of the atoms, the first one the identity, the set
  ! of permutations is closed under composition and every permutation
  ! occurs equally often (operations that move no atom, as the plane of
  ! a planar molecule, repeat a permutation)
  !   ierr  1: a column is not a permutation of 1..natm
  !         2: the first column is not the identity
  !         3: the set is not closed
  !         4: the permutations are not repeated equally often
  !--------------------------------------------------------------------
  subroutine images_check(natm, nsym, simg, ierr)

    integer(is), intent(in)  :: natm, nsym, simg(natm,nsym)
    integer(is), intent(out) :: ierr

    integer(is) :: k, l, m, a, cnt(nsym)
    logical     :: hit(natm), found

    ierr = 1
    if (natm < 1 .or. nsym < 1) return
    do k = 1, nsym
       hit = .false.
       do a = 1, natm
          if (simg(a,k) < 1 .or. simg(a,k) > natm) return
          if (hit(simg(a,k))) return
          hit(simg(a,k)) = .true.
       end do
    end do

    ierr = 2
    do a = 1, natm
       if (simg(a,1) /= a) return
    end do

    ierr = 3
    do k = 1, nsym
       do l = 1, nsym
          found = .false.
          do m = 1, nsym
             if (all(simg(simg(:,k),l) == simg(:,m))) then
                found = .true.
                exit
             end if
          end do
          if (.not. found) return
       end do
    end do

    ierr = 4
    do k = 1, nsym
       cnt(k) = 0
       do m = 1, nsym
          if (all(simg(:,m) == simg(:,k))) cnt(k) = cnt(k) + 1
       end do
    end do
    if (any(cnt /= cnt(1))) return

    ierr = 0

  end subroutine images_check

  !--------------------------------------------------------------------
  ! lead_atoms: lead(c) = 1 if triples with the lead atom c can be
  ! representatives (c is the smallest of its images), else 0
  !--------------------------------------------------------------------
  pure subroutine lead_atoms(natm, nsym, simg, lead)

    integer(is), intent(in)  :: natm, nsym, simg(natm,nsym)
    integer(is), intent(out) :: lead(natm)

    integer(is) :: c

    do c = 1, natm
       lead(c) = merge(1_is, 0_is, all(simg(c,:) >= c))
    end do

  end subroutine lead_atoms

  !--------------------------------------------------------------------
  ! triple_weights: w(i) = weight of the triple with the lead atom c
  ! and the atoms a, b(i), i = 1..nb, if it is the representative of
  ! its orbit, else 0
  !
  !   ordered  .true.:  triples (c; a, b), the pair (a, b) is ordered
  !            .false.: triples (c; {a, b}), the pair is unordered
  !--------------------------------------------------------------------
  pure subroutine triple_weights(natm, nsym, simg, ordered, c, a, nb, b, w)

    integer(is), intent(in)  :: natm, nsym, simg(natm,nsym), c, a, nb, b(nb)
    logical, intent(in)      :: ordered
    integer(is), intent(out) :: w(nb)

    integer(is) :: k, i, ra, rb, k1, k2, r1, r2

    ! w counts the operations that leave a triple unchanged; -1 marks a
    ! triple with a smaller image
    w = 0
    do k = 1, nsym
       if (simg(c,k) > c) cycle
       if (simg(c,k) < c) then
          w = 0
          return
       end if
       ra = simg(a,k)
       do i = 1, nb
          if (w(i) < 0) cycle
          rb = simg(b(i),k)
          if (ordered) then
             k1 = a
             k2 = b(i)
             r1 = ra
             r2 = rb
          else
             k1 = max(a, b(i))
             k2 = min(a, b(i))
             r1 = max(ra, rb)
             r2 = min(ra, rb)
          end if
          if (r1 < k1 .or. (r1 == k1 .and. r2 < k2)) then
             w(i) = -1
          else if (r1 == k1 .and. r2 == k2) then
             w(i) = w(i) + 1
          end if
       end do
    end do

    do i = 1, nb
       if (w(i) > 0) then
          w(i) = nsym/w(i)
       else
          w(i) = 0
       end if
    end do

  end subroutine triple_weights

  !--------------------------------------------------------------------
  ! pair_weights: w(i) = weight of the unordered pair {a, b(i)},
  ! i = 1..nb, if it is the representative of its orbit, else 0
  !--------------------------------------------------------------------
  pure subroutine pair_weights(natm, nsym, simg, a, nb, b, w)

    integer(is), intent(in)  :: natm, nsym, simg(natm,nsym), a, nb, b(nb)
    integer(is), intent(out) :: w(nb)

    integer(is) :: k, i, ra, rb, k1, k2, r1, r2

    w = 0
    do k = 1, nsym
       ra = simg(a,k)
       do i = 1, nb
          if (w(i) < 0) cycle
          rb = simg(b(i),k)
          k1 = max(a, b(i))
          k2 = min(a, b(i))
          r1 = max(ra, rb)
          r2 = min(ra, rb)
          if (r1 < k1 .or. (r1 == k1 .and. r2 < k2)) then
             w(i) = -1
          else if (r1 == k1 .and. r2 == k2) then
             w(i) = w(i) + 1
          end if
       end do
    end do

    do i = 1, nb
       if (w(i) > 0) then
          w(i) = nsym/w(i)
       else
          w(i) = 0
       end if
    end do

  end subroutine pair_weights

end module sym_atoms
