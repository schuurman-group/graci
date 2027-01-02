# graci
General Reference Configuration Interaction package

# Python dependencies
GRaCI has a fair few Python dependencies. These may most easily be
handled by using the provided graci.yml Anaconda environment
file. Running

conda env create -f graci.yml

will create an Anaconda environment named 'graci' in which GRaCI may be run

Note, however, that this environment does not include the PySCF
dependency, which must be installed separately

# Build and use
In the following, $TOPDIR will refer to the path to the top graci directory

## Other dependencies
CMake v4.0 or higher

PySCF

## Recomendations
Compile using Intel ifort and MKL for optimal performance

Note that both are now freely available through the Intel OneAPI suite

## Build
(1) cd $TOPDIR/graci/dep

(2) export FC=**fname** (**fname** \in {ifort, gfortran})

(3) ./install_all

install_all builds the Fortran libraries sym, grid, overlap, bitci (bitci,
bitsi, bitwf), mrsf and scf into $TOPDIR/graci/dep/lib. libsym holds the
point-group machinery shared by the other libraries (D2h and its
subgroups: group tables, images of the atoms and basis functions under
the operations, projectors onto the irreps, symmetry-unique grid points,
atom pairs and atom triples);
it is built first because libscf links it. libgrid builds
the molecular quadrature grids of every DFT calculation (radial and
Lebedev grids, pruning, the local Delaunay partition weights of Gill &
Tsoukalas (default, two neighbour shells) or Becke weights, and their
nuclear derivatives; $scf keywords grid_level, grid_partition
(delaunay | becke), grid_step, grid_adjust, grid_shells). libscf links the libxc and
libcint shipped with the installed PySCF.

## SCF backend
The SCF of a $scf section runs with GRaCI's own library libscf
(backend = native, the default): RHF/ROHF and RKS/ROKS with LDA, GGA and
global hybrid functionals, density fitting, and DIIS. backend = pyscf
uses the SCF of PySCF instead. It is needed for cosmo, x2c, integrals
without density fitting (use_df = False), chk_stable, lvl_shift,
damp_fac, a diag_method other than cdiis, and meta-GGA, range-separated
or non-local functionals; GRaCI stops with a message that says so if one
of these is used with the native backend. The native backend also keeps
the density-fitting tensor in memory, where PySCF can put it on disk.
Nuclear gradients and Hessians of the SCF energy ($scf gradient, $scf
hessian, $geomopt) need the native backend. The energies of the two agree
to within the convergence threshold of the SCF. A calculation that is
restarted from a checkpoint file keeps the backend that is stored in it.

## MRSF-TDDFT and CV-MRSF-TDDFT
An $mrsftddft section computes singlet (mult = 1) or triplet (mult = 3)
states, the ground state among them, as spin-flip excitations from a
ROKS triplet reference (mult = 3 in the $scf section). The keyword
variant selects the method:

- variant = mrsf (default): mixed-reference spin-flip TDDFT in the
  Tamm-Dancoff approximation;
- variant = cv-mrsf: the excitations from the doubly occupied to the
  virtual orbitals are combined with all states of the two singly
  occupied orbitals (SOMOs) that give the spin of the section, four
  configurations per excitation for singlets and five for triplets,
  instead of one. The Hamiltonian is the form that is invariant to
  rotations among the SOMOs.

With cv-mrsf the energies and gradients do not change when the SOMOs are
rotated among themselves. Its potential energy surfaces stay smooth where
the SOMOs change their character, which makes it the better choice for
conical intersections and dynamics. Both variants are only as continuous
as their reference: if the ROKS triplet converges to another solution at
some geometry, the energies jump. The vertical excitation energies of the
two variants differ by up to about 0.3 eV (valence and Rydberg states of
ethylene, formaldehyde and butadiene).

Available for both variants and both spin manifolds: transition moments,
densities and orbitals ($transition), state overlaps between two
geometries ($overlap), analytic gradients (grad_states = [1 2]),
derivative couplings (nac_pairs = [[1 2]]), and geometry and conical
intersection optimisations ($geomopt, $meciopt). cv-mrsf has these
restrictions:

- the spin-pair couplings and the fraction of exact exchange are those of
  the functional (no keywords spc and hfx);
- precision = double only;
- overlaps are exact only (mrsf_method = exact, the default).

The gradients contain the response of the quadrature grid only for the
reference (grid_response = true; default false). For the excitation part
it is neglected in both variants, which leaves an error of up to 3e-5
Hartree/Bohr.

For dynamics, guess_label in the $scf and in the $mrsftddft section names
the section of the previous geometry: the SCF, the Davidson vectors and
the Z-vectors then start from it. The start orbitals of the SCF are the
old occupied orbitals, moved with the atoms and rotated with the
surroundings of each atom; with a different basis they are projected onto
the new one. The example h2o_cv_mrsf_dynamics shows one time step with
gradients, coupling and overlaps; h2o_cv_mrsf shows the states and their
properties.

## Geometry optimisation
$geomopt optimises the geometry of the SCF ground state of an $scf
section or, with the keyword state, of a state of an $mrsftddft section:

- without state, method_label names the $scf section (native backend);
- with state = n, method_label names the $mrsftddft section (variant =
  mrsf or cv-mrsf), and its n-th state in the order of the energies is
  optimised.

method_label can be left out if there is only one such section. The state
is followed by its number: the output marks a neighbouring state within
0.1 eV and, with point-group symmetry, gives the irrep of the state at
every step. Minimum-energy conical intersections are searched with
$meciopt. The sections of the final geometry are stored in the checkpoint
file as `<label of the section>_<label of the $geomopt section>`. Examples:
h2o_scf_geomopt and ch2o_mrsf_geomopt.

## Nuclear Hessian of the SCF energy
$scf hessian = true computes the analytic second derivatives of the SCF
energy with respect to the nuclear coordinates (native backend: RHF/ROHF
and RKS/ROKS with LDA, GGA and global hybrid functionals, density
fitting, no effective core potentials). The Hessian is the exact
derivative of the energy that the SCF reports: the auxiliary basis and,
with grid_response = true (the default), the quadrature points and their
weights move with the atoms; grid_response = false gives the Hessian for
a fixed grid. It is printed (lower triangle, Hartree/Bohr^2) and stored
in the checkpoint file;

`gextract <checkpoint file> -hess <label of the $scf section>`

writes it to hess/<label>_scf as a square matrix with the coordinates in
the order x1 y1 z1 x2 ... The derivatives of the dipole moment and the
static polarizability are computed with it. Frequencies and normal modes
are made by the $frequencies section (below).

hess_tol (default 1.e-4) is the threshold of the linear equations for the
first-order orbitals, the norm of the residual of a displacement. The
error of the Hessian is quadratic in it, below 1e-7 with the default.
With hessian = true the default of conv_tol_grad is 1e-6, as for
gradients. The output warns if the orbital Hessian has negative
eigenvalues: the SCF has then ended in a saddle point of the energy as a
function of the orbitals. $geomopt and $meciopt do not compute the Hessian
at their steps. Before the calculation the memory it needs is estimated,
and GRaCI stops with a message if it is not free. See
examples/h2o_scf_hessian.

## Harmonic frequencies, normal modes and IR intensities
The $frequencies section computes them for the SCF state from the analytic
Hessian (native backend). method_label names

- an $scf section, whose hessian and gradient are then switched on (not
  needed if there is one $scf section and no $geomopt), or
- the final geometry of a $geomopt section, as `<$scf label>_<$geomopt
  label>`: optimisation and frequencies in one input. The SCF is repeated
  there from its converged orbitals, with the Hessian. If the optimisation
  does not converge, the section is skipped with a message.

Translations and rotations are projected out, and the modes are determined
irrep by irrep; the labels are those of the point group of the calculation
(D2h or a subgroup). The output lists frequencies (imaginary ones with an
i), reduced masses, force constants, IR intensities, the zero-point energy
and the displacements. It also shows the frequencies of the translations
and rotations before their projection and warns if the geometry is not a
stationary point (gradient above 4.5e-4 Hartree/Bohr).

Masses are the average atomic masses. `masses = [[2 2.0141] [3 2.0141]]`
changes them for single atoms (atom number, mass in amu). The Hessian does
not depend on them: with restart = true in the $scf section the stored one
is used. Isotopes that lower the symmetry are labelled in the subgroup
that remains.

freq_<label>.molden (for viewers) and freq_<label>.xyz (one frame per mode,
Angstrom, with the displacements, normalised to one) are written by the run.

`gextract <checkpoint file> -freq <label of the $frequencies section>`

writes both again, and a table of all results, to the directory freq. See
examples/h2o_frequencies.

## Point-group symmetry and the orientation of the molecule
With use_sym = True (or sym_grp) in the $molecule section the molecule is
moved into the standard orientation of its point group before anything
is computed: the centre of charge goes to the origin and the symmetry
axes onto the Cartesian axes (D2h, D2, C2v: the three axes become x, y,
z; C2h, C2, Cs and linear molecules: the one axis is turned onto z by
the smallest rotation), and the coordinates are made exactly symmetric.
Non-Abelian point groups are run in their largest Abelian subgroup.
Geometries, gradients, derivative couplings, orbitals, moments,
checkpoint files and $geomopt trajectories all refer to this
orientation; the rotation and the shift are printed with the
coordinates.

Without symmetry the geometry is used as given. The atomic quadrature
grids are then laid out along the axes that the standard orientation
would use (the grid is turned, not the molecule), so that a DFT energy
is the same with and without use_sym and does not depend on how a
symmetric molecule is oriented in the input (for point groups with one
symmetry axis a dependence on the orientation about that axis remains,
of the size of the grid error, about 1e-6 Hartree).

With a point group and the native SCF backend, the XC quadrature of the
SCF and of its nuclear gradient runs on the symmetry-unique grid points
(one point of every orbit of the group, up to 8 times fewer points).
$scf grid_symmetry = false uses the full grid instead (the results
agree to better than 1e-10 Hartree).

The XC terms of MRSF-TDDFT follow the same keyword: the stability check,
the Z-vector equations, the gradients and the derivative couplings use
the symmetry-unique points (with either SCF backend). The AO values cached on the grid shrink by
the same factor, so that a smaller mem_budget is enough. The densities of
a state need one pass over these points; those of a coupling between
states of different irreps need two, one for the density and one for its
image under an operation that changes the sign of the product of the
two irreps. The number of points and of passes per vector is printed with
the gradients. If an orbital does not belong to one irrep, the full grid
is used and the output says so.

The Coulomb and exchange matrices are then built in the basis of the
symmetry-adapted functions: libscf makes the density-fitting tensor
itself, one block per irrep of the auxiliary functions, from the
integrals over the auxiliary functions on symmetry-unique atoms (about
one eighth of the memory of the full tensor in D2h, and up to 50 times
fewer operations for the exchange). $scf jk_symmetry = false (default
true) uses the full tensor of PySCF instead (the SCF energies agree to
better than 1e-10 Hartree); this also happens, with a note in the output,
if the auxiliary basis is linearly dependent. The remaining matrix
algebra of the SCF is always done irrep by irrep. A start density that
does not have the symmetry of the molecule is projected onto the point
group.

The integrals over molecular orbitals for DFT/MRCI, DFT/MRCI(2) and
MRSF-TDDFT are made from the same blocks and stay blocked, so that only
the integrals allowed by symmetry are stored and contracted:
- DFT/MRCI and DFT/MRCI(2) read them from 2e_eri_<scf label>.h5, which
  then has a compact format and is smaller by about the order of the
  group. GRaCI recognises the format; versions of GRaCI without it cannot
  read such a file.
- MRSF-TDDFT takes them from memory, writes no two-electron file, and
  works irrep by irrep in the sigma vectors, the Z-vector equations and
  the gradient and coupling intermediates. The blocks are always double
  precision and always kept in memory: the $mrsftddft keywords precision
  and vv_storage have no effect on them.
The full tensor is used, as without symmetry, with backend = pyscf, with
jk_symmetry = false, and (with a note in the output) if an orbital does
not belong to one irrep.

In the triplet states of linear molecules the open shells can come from
a degenerate pair of pi orbitals. Which partner is occupied in the first
cycles is then decided by rounding errors, and the SCF can end in
different electronic states (seen for CO2 and HCN, with and without
jk_symmetry); compare the irreps of the open orbitals in the output.

The one-electron and density-fitted 3-centre derivative integrals of the
native SCF gradient and of the MRSF-TDDFT gradients and derivative
couplings are computed for the symmetry-unique atom pairs and triples
only (petite list) and the result is projected onto the group. The
number of 3-centre integrals falls by up to the order of the group (by
at most half of it in planar molecules: the molecular plane leaves every
atom in place). A derivative coupling between states of different irreps
uses the operations under which the product of the two irreps is
symmetric; couplings of several pairs that are computed together use the
operations common to all of them. If the orbitals or the response
vectors do not have the symmetry of the group, all atom pairs and triples
are used and the output says so. $scf grad_symmetry = false (default
true) switches this off for the gradient of the section and for the
$mrsftddft sections that use it (the results agree to better than 1e-10
Hartree/Bohr).

The SCF Hessian uses all of this: symmetry-unique integrals
(grad_symmetry) and grid points (grid_symmetry), and blocks of irreps for
the functions, the orbitals and the displacements, made from the blocked
density-fitting tensor (jk_symmetry). Only displacements of the same
irrep are coupled, and the linear equations are solved irrep by irrep.
Each keyword switches off its part; with jk_symmetry = false there are no
blocks, and the SCF and its Hessian then use the full grid.

## Environment variables
A small number of environment variables need to be
set/appended before graci can be executed.

In bash, this would take the form:

export GRACI=$TOPDIR

export PATH=$PATH:$GRACI/bin

export PYTHONPATH=$GRACI

export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$GRACI/graci/dep/lib

## Running graci
After setting the above environment variables, simply use the command

graci file.inp

to run a graci calculation, where file.inp is a graci input file