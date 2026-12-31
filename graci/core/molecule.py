"""
The Molecule object and its associated functions.
"""
import sys as sys
import numpy as np
import copy as copy
import graci.io.output as output
import graci.utils.basis as basis
import graci.utils.constants as constants
from pyscf.lib import logger, param
from pyscf import gto, df, symm
import graci.interfaces.sym.sym as sym

atom_name = ['Ghost', 'X' ,'H' , 'He', 
             'Li', 'Be', 
             'B' , 'C' , 'N' , 'O' , 'F', 'Ne', 
             'Na', 'Mg', 
             'Al', 'Si', 'P' , 'S' , 'Cl', 'Ar', 
             'K', 'Ca', 
             'Sc', 'Ti', 'V' , 'Cr', 'Mn', 'Fe', 'Co', 'Ni','Cu', 'Zn', 
             'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr', 
             'Rb', 'Sr', 
             'Y', 'Zr', 'Nb', 'Mo', 'Tc', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd',
             'In', 'Sn', 'Sb', 'Te', 'I' , 'Xe', 
             'Cs', 'Ba', 
             'La', 'Ce','Pr', 'Nd', 'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', 
             'Ho', 'Er','Tm', 'Yb', 'Lu', 
             'Hf', 'Ta', 'W' , 'Re', 'Os', 'Ir', 'Pt','Au', 'Hg', 
             'Tl', 'Pb', 'Bi', 'Po', 'At', 'Rn', 
             'Fr', 'Ra',
             'Ac', 'Th', 'Pa', 'U' , 'Np', 'Pu', 'Am', 'Cm', 'Bk', 'Cf',
             'Es', 'Fm', 'Md', 'No', 'Lr', 
             'Rf', 'Db', 'Sg', 'Bh', 'Hs','Mt', 'Ds', 'Rg', 'Cn', 'Nh', 
             'Fl', 'Mc', 'Lv', 'Ts', 'Og']

# Atomic masses taken from PySCF elements.py
atom_mass = [ 0., 0., 1.008, 4.002602, 6.94, 9.0121831, 10.81, 12.011,
              14.007, 15.999, 18.998403163, 20.1797, 22.98976928,
              24.305, 26.9815385, 28.085, 30.973761998, 32.06, 35.45,
              39.948, 39.0983, 40.078, 44.955908, 47.867, 50.9415,
              51.9961, 54.938044, 55.845, 58.933194, 58.6934, 63.546,
              65.38, 69.723, 72.630, 74.921595, 78.971, 79.904,
              83.798, 85.4678, 87.62, 88.90584, 91.224, 92.90637,
              95.95, 97.90721, 101.07, 102.90550, 106.42, 107.8682,
              112.414, 114.818, 118.710, 121.760, 127.60, 126.90447,
              131.293, 132.90545196, 137.327, 138.90547, 140.116,
              140.90766, 144.242, 144.91276, 150.36, 151.964, 157.25,
              158.92535, 162.500, 164.93033, 167.259, 168.93422,
              173.054, 174.9668, 178.49, 180.94788, 183.84, 186.207,
              190.23, 192.217, 195.084, 196.966569, 200.592, 204.38,
              207.2, 208.98040, 208.98243, 209.98715, 222.01758,
              223.01974, 226.02541, 227.02775, 232.0377, 231.03588,
              238.02891, 237.04817, 244.06421, 243.06138, 247.07035,
              247.07031, 251.07959, 252.0830, 257.09511, 258.09843,
              259.1010, 262.110, 267.122, 268.126, 271.134, 270.133,
              269.1338, 278.156, 281.165, 281.166, 285.177, 286.182,
              289.190, 289.194, 293.204, 293.208, 294.214]

# No. core electrons. Incomplete for now: only goes up to Kr
atom_ncore = [0, 0, 0, 0, 2, 2, 2, 2, 2, 2, 2, 2, 10, 10, 10, 10, 10, 10,
              10, 10, 10, 10, 10, 16, 16, 16, 16, 16, 16, 16, 16, 16,
              16, 26, 26, 26, 26, 26]

point_grps = ['c1','ci','c2','cs','c2h','c2v','d2','d2h']
nirrep     = [1, 2, 2, 2, 4, 4, 4, 8]

def axis_to_z(axis):
    """
    Rotation (rows = new axes) that brings an axis onto z by the smallest
    turn: the axis is rotated onto the Cartesian axis nearest to it, and
    the axes are then relabelled cyclically so that this one is called z
    """
    a = np.array(axis, dtype=float)
    a /= np.linalg.norm(a)
    j = int(np.argmax(np.abs(a)))
    v = a if a[j] > 0. else -a
    e = np.zeros(3)
    e[j] = 1.
    w = np.cross(v, e)
    K = np.array([[0., -w[2], w[1]], [w[2], 0., -w[0]], [-w[1], w[0], 0.]])
    R = np.eye(3) + K + K @ K/(1. + v @ e)
    P = {2: np.eye(3),
         0: np.array([[0., 1., 0.], [0., 0., 1.], [1., 0., 0.]]),
         1: np.array([[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]])}[j]
    return P @ R


def standard_axes(topgroup, grp, axes):
    """
    Axes (rows) of the standard orientation of a molecule with the full
    point group topgroup, the computational point group grp and PySCF's
    symmetry axes:
      D2h, D2, C2v                   PySCF's three axes (its irrep labels)
      C2h, C2, Cs, linear molecules  the symmetry axis (C2 axis, normal of
                                     the mirror plane, molecular axis)
                                     becomes z by the smallest rotation;
                                     PySCF's other two axes turn with the
                                     geometry and are not used
      Ci, C1                         no rotation
    """
    grp = str(grp).lower()
    linear = str(topgroup).lower() in ('dooh', 'coov')
    if grp in ('d2h', 'd2', 'c2v') and not linear:
        U = np.array(axes, dtype=float)
        if np.linalg.det(U) < 0.:
            # proper rotation: the direction of an axis has no meaning
            U[0] = -U[0]
    elif grp in ('c2h', 'c2', 'cs') or (linear and grp != 'c1'):
        U = axis_to_z(np.asarray(axes, dtype=float)[2])
    else:
        U = np.eye(3)
    return U


def nearest_cube_frame(U):
    """
    Of the 24 frames that differ from U by a rotation of the cube (the
    same Lebedev grids), the one closest to the identity; the identity
    itself if U is such a rotation
    """
    best, tbest = None, -4.
    for perm in ((0, 1, 2), (1, 2, 0), (2, 0, 1), (0, 2, 1), (2, 1, 0), (1, 0, 2)):
        for sx in (1., -1.):
            for sy in (1., -1.):
                for sz in (1., -1.):
                    O = np.zeros((3, 3))
                    for i, sg in enumerate((sx, sy, sz)):
                        O[i, perm[i]] = sg
                    if np.linalg.det(O) < 0.:
                        continue
                    M = O @ U
                    if np.trace(M) > tbest + 1.e-12:
                        best, tbest = M, np.trace(M)
    if np.abs(best - np.eye(3)).max() < 1.e-10:
        return np.eye(3)
    return best


def default_frame(atoms, basis):
    """
    Point group, origin and axes of the standard orientation that the
    default symmetry detection gives for a geometry (PySCF atom list in
    Bohr): PySCF's detection and its default Abelian subgroup (linear
    molecules: D2h or C2v), with the conventions of standard_axes
    """
    topgroup, orig, axes = symm.detect_symm(atoms, basis)
    sub = {'dooh': 'D2h', 'coov': 'C2v'}.get(str(topgroup).lower(), None)
    grp, axes = symm.as_subgroup(topgroup, axes, sub)
    return grp, np.array(orig, dtype=float), standard_axes(topgroup, grp, axes)


class FrameMole(gto.Mole):
    """
    PySCF molecule with a given symmetry frame: the computational point
    group, its origin and its axes (rows) are taken from _frame instead
    of being detected from the geometry, so that the group, the
    orientation of its elements and the irrep labels are the same for
    every geometry built with one frame (the steps of a geometry
    optimisation). The geometry has to be invariant under the group
    in that frame: PySCF raises PointGroupSymmetryError otherwise
    """
    _frame = None

    def _build_symmetry(self, *args, **kwargs):
        grp, orig, axes = self._frame
        # full point group of this geometry (information only)
        self.topgroup   = symm.detect_symm(self._atom, self._basis)[0]
        self.symmetry   = grp
        self.groupname  = grp
        self._symm_orig = np.array(orig, dtype=float)
        self._symm_axes = np.array(axes, dtype=float)
        self.symm_orb, self.irrep_id = \
            symm.symm_adapted_basis(self, grp, self._symm_orig, self._symm_axes)
        self.irrep_name = [symm.irrep_id2name(grp, ir) for ir in self.irrep_id]
        return self


class Molecule:
    """Class constructor for the Molecule object."""
    def __init__(self):
        # the following is determined from user input 
        # (or subject to user input) -- these are keywords
        # in params module
        self.xyz_file = None
        self.units    = 'Angstrom'
        self.use_sym  = False
        self.sym_grp  = None
        self.basis    = dict() 
        self.ri_basis = None 
        self.ao_cart  = False
        self.use_df   = True
        self.label    = 'default'
        self.add_rydberg = None

        # the following are determined based on user
        # input
        self.multi_geom = False
        self.charge     = None 
        self.mult       = None
        self.asym       = []
        self.crds       = None 
        self.masses     = []
        self.full_sym   = ''
        self.comp_sym   = ''
        self.sym_indx   = -1
        self.irreplbl   = None
        # pinned symmetry frame (set by pin_symmetry): computational
        # point group, origin and axes (rows, Bohr) used in place of the
        # point-group detection
        self.sym_frame_grp  = None
        self.sym_frame_orig = None
        self.sym_frame_axes = None
        # standard orientation (set by orient at the first build): with
        # symmetry the molecule is moved, x_new = (x - orient_shift) @
        # orient_rot.T (Bohr); orient_dev is the largest change of a
        # coordinate when the geometry is then made exactly symmetric
        self.orient_done  = False
        self.oriented     = False
        self.orient_rot   = None
        self.orient_shift = None
        self.orient_dev   = 0.
        # axes (rows) along which the quadrature grids are laid out
        self.grid_axes    = None
        self.enuc       = 0.
        self.mol_obj    = None
        self.nao        = None
        self.basis_obj  = None

    def copy(self):
        """create of deepcopy of self"""
        new = Molecule()

        var_dict = {key:value for key,value in self.__dict__.items()
                   if not key.startswith('__') and not callable(key)}

        for key, value in var_dict.items():
            if key == 'mol_obj':
                setattr(new, key, None)
            else:
                setattr(new, key, copy.deepcopy(value))

        if self.mol_obj is not None:
            new.run()

        return new


    def run(self):
        """return a gto.Molecule object: 
           compute it if one doesn't exist, or force_make=True"""
        
        # if at this point we _still_ don't have a structure, pull
        # the plug
        if len(self.asym) == 0 or self.crds is None:
            print("No geometry found for Molecule section")
            sys.exit(1)

        # set the atom masses
        atm_strip = [atm[:2].strip() for atm in self.asym]
        #if any([atm not in atom_name for atm in atm_strip]) and check:
        #    sys.exit('atom in '+str(atm_strip)+" not recognized...")
        self.asym  = atm_strip
        self.masses = np.array([atom_mass[atom_name.index(atm_strip[i][:2])]
                          for i in range(len(self.asym))], dtype=float)

        # make the basis set objects from the string alias basis names
        self.make_basis_obj()

        # if we're using symmetry, check if pt grp is specified
        if self.sym_grp is not None:
            pt_grp  = self.sym_grp
        else:
            pt_grp  = self.use_sym

        # set the pyscf spin to self.mult-1, if not None
        if self.mult is None:
            spin = None
        else:
            spin = self.mult - 1

        build_args = dict(
                     dump_input = False,
                     parse_arg  = False,
                     verbose    = logger.NOTE,
                     charge     = self.charge,
                     spin       = spin,
                     output     = None,
                     cart       = self.ao_cart,
                     basis      = self.basis_obj,
                     unit       = self.units)

        # first build: standard orientation of the point group (moves
        # the molecule and pins the symmetry frame) and grid frame
        if not self.orient_done:
            self.orient(pt_grp, build_args)

        if self.sym_frame_grp is not None:
            # pinned symmetry frame: no point-group detection
            self.mol_obj = FrameMole()
            # plain lists: PySCF serialises the attributes of the
            # molecule (JSON) when its SCF writes a checkpoint
            self.mol_obj._frame = (str(self.sym_frame_grp),
                                   np.array(self.sym_frame_orig, dtype=float).tolist(),
                                   np.array(self.sym_frame_axes, dtype=float).tolist())
            try:
                self.mol_obj.build(symmetry = str(self.sym_frame_grp),
                                   atom = self.atom_string(), **build_args)
            except symm.geom.PointGroupSymmetryError:
                sys.exit('\n $molecule '+str(self.label)+': the geometry does '
                         'not have the pinned point group '+
                         str(self.sym_frame_grp)+'\n')
        else:
            self.mol_obj = self.detected_mole(pt_grp, build_args)

        # the nuclear repulsion energy
        self.enuc     = self.mol_obj.get_enuc()
        # full point group symmetry of the molecule
        self.full_sym = self.mol_obj.topgroup.lower()
        # point group to be used for computation
        self.comp_sym = self.mol_obj.groupname.lower()
        # number of atomic orbitals
        self.nao      = self.mol_obj.nao_nr()

        if self.mol_obj.symmetry:
            self.sym_indx = point_grps.index(self.comp_sym)
            # labels of all irreps of the point group, indexed by the
            # PySCF irrep id (mol_obj.irrep_name only lists the irreps
            # spanned by the AO basis)
            irrep_table   = symm.param.IRREP_ID_TABLE[self.mol_obj.groupname]
            self.irreplbl = [name for name, iid in
                             sorted(irrep_table.items(), key=lambda t: t[1])]
        else:
            self.sym_indx = -1
            self.irreplbl = ['A']

        return

    #
    def atom_string(self):
        """the geometry in PySCF's string form (the units of the input)"""
        return ';'.join([self.asym[i]+'   '+
                         ' '.join([str(self.crds[i,j]) for j in range(3)])
                         for i in range(len(self.asym))])

    #
    def detected_mole(self, pt_grp, build_args):
        """PySCF molecule with PySCF's detection of the point group (or
        the given group pt_grp); linear molecules: C2v or D2h"""
        mol = gto.M(symmetry = pt_grp, atom = self.atom_string(),
                    **build_args)

        # do a quick check on symmetry: we will convert Coov and
        # Dooh to C2v and D2h, respectively`
        if mol.topgroup.lower() == 'coov':
            mol.symmetry_subgroup = 'C2v'
        if mol.topgroup.lower() == 'dooh':
            mol.symmetry_subgroup = 'D2h'
        mol.build()
        return mol

    #
    def orient(self, pt_grp, build_args):
        """
        First build of the molecule.

        With symmetry (use_sym or sym_grp, and a point group other than
        C1) the molecule is moved to the standard orientation of its
        computational point group: PySCF's origin of the group (the
        centre of charge) goes to the origin and the symmetry axes to x,
        y, z (standard_axes), so that every operation is a sign change
        of coordinates. The geometry is then made symmetric to the last
        bit (projection onto the group, images by exact sign changes),
        and the frame (group, origin 0, axes x y z) is pinned for this
        object and its copies. Everything that follows is computed and
        reported in this orientation.

        Without symmetry the molecule is left where it is.

        In both cases grid_axes is set: the axes along which the atomic
        quadrature grids are laid out. They are those of the standard
        orientation that the default symmetry detection gives for the
        geometry (nearest_cube_frame of it), so that a molecule has the
        same grid, and the same energy, whatever its orientation in the
        input and whether or not symmetry is used.
        """
        self.orient_done = True
        if self.grid_axes is not None:
            return
        self.grid_axes = np.eye(3)

        # a frame pinned before the first build is taken as it is
        if self.sym_frame_grp is not None:
            return

        scale = 1. if str(self.units).lower().startswith(('b', 'au')) \
                else param.BOHR
        trial = self.detected_mole(pt_grp, build_args)
        grp   = str(trial.groupname)

        if trial.symmetry and grp.lower() != 'c1':
            U     = standard_axes(trial.topgroup, grp, trial._symm_axes)
            shift = np.array(trial._symm_orig, dtype=float)
            X     = (trial.atom_coords() - shift) @ U.T
            try:
                S  = sym.Symmetry.from_geometry(grp, X, sym.atom_kinds(trial))
                Xs = S.symmetrise_coords(X)
            except sym.SymmetryError as err:
                sys.exit('\n $molecule '+str(self.label)+': '+str(err)+'\n')
            self.orient_rot   = U
            self.orient_shift = shift
            self.orient_dev   = float(np.abs(Xs - X).max())
            self.oriented     = True
            self.crds         = Xs*scale
            self.pin_symmetry((grp, np.zeros(3), np.eye(3)))
            # a given point group can have its elements elsewhere than
            # the default one: the grid stays with the default frame
            if self.sym_grp is not None:
                atoms = [[trial.atom_symbol(i), Xs[i].tolist()]
                         for i in range(trial.natm)]
                self.grid_axes = nearest_cube_frame(
                    default_frame(atoms, trial._basis)[2])
        else:
            self.grid_axes = nearest_cube_frame(
                default_frame(trial._atom, trial._basis)[2])

        return

    #
    def to_oriented(self, point):
        """a point given in the frame and units of the input, in the
        standard orientation (unchanged if the molecule was not moved)"""
        point = np.array(point, dtype=float)
        if not self.oriented:
            return point
        scale = 1. if str(self.units).lower().startswith(('b', 'au')) \
                else param.BOHR
        return ((point/scale - self.orient_shift) @ self.orient_rot.T)*scale

    # 
    def add_atom(self, atom_obj):
        """add an atom to existing molecule object, which 
           includes coordinates and basis set

        Args:

        Returns:
            None
        """
    
        return

    #
    def make_basis_obj(self):
        """make basis set objects using alias names"""

        # check the basis set exists in pyscf library
        self.basis_obj    = {}
        if self.ri_basis is None:
            self.ri_basis = {}

        # first go through and make sure asym and basis atom
        # labels are consistent
        
        for iasym in self.asym:
            acase = [iasym.lower(), iasym.upper(), iasym.capitalize()]
            for atom, bname in self.basis.items():
                if atom in acase and atom != iasym:
                    self.basis[iasym] = self.basis[atom]
        for atom,bname in self.basis.items():
            if atom not in self.asym:
                del self.basis[atom]

        # now go through and make the basis object
        for atom, bname in self.basis.items():

            # if bname is string, try to format it before
            # passing through if/else ladder
            try:
                alias = bname.lower().replace('-','').replace('_','')
            except:
                alias = 'X' 

            # if basis set is passed as a list, set it and move on
            if isinstance(bname, list):
                self.basis_obj[atom] = bname

            # next highest priority is the user-specified local directory 
            elif alias in basis.local_basis_sets(local_dir=True, 
                                               return_alias=True):
                self.basis_obj[atom] = basis.load_basis(atom, alias,
                                                        local_dir=True)

            # ...next the GRACI source directory basis sets
            elif alias in basis.local_basis_sets(return_alias=True):
                self.basis_obj[atom] = basis.load_basis(atom, alias)

            # next is alias if found in PySCF library, use those
            elif alias in gto.basis.ALIAS.keys():
                self.basis_obj[atom] = gto.basis.load(bname, atom)

            else:
                # lastly, try loading as a basis format string using
                # pyscf basis loader
                try:
                    self.basis_obj[atom] = gto.basis.parse(bname)
                except:
                    sys.exit('Basis: ' + str(bname) +
                             ' for ' + atom + ' not found.')

            # if using density-fitting, set up auxiliary basis
            if self.use_df:

                # if not specified, make a default
                if atom not in self.ri_basis.keys():

                    if alias in df.addons.DEFAULT_AUXBASIS.keys():
                        aux_name = df.addons.DEFAULT_AUXBASIS[alias][0]
                        self.ri_basis[atom] = aux_name
                    else:
                        self.ri_basis[atom] = None

                # else, if specified, make sure it something that is
                # supported
                else:

                    # None is OK -- will result in even-tempered
                    if self.ri_basis[atom] is not None:
                        a_name  = self.ri_basis[atom].lower()
                        a_alias = a_name.replace('-','').replace('_','')

                        # is in pyscf directory
                        if a_alias not in gto.basis.ALIAS.keys():
                            sys.exit('Auxiliay basis: ' + str(a_alias) +
                                     ' for atom '+ atom + ' not found.')

        # if we don't have RI-basis for each atom, use even-tempered 
        # for all atoms -- else PySCF squawks
        if any(b is None for b in self.ri_basis.values()):
            self.ri_basis = None

        return

    #
    def read_xyz(self):
        """
        read the geometry from the xyz_file specified by 'xyz_file'
        """

        # parse contents of xyz file
        try:
            with open(self.xyz_file, 'r') as xyzfile:
                xyz_gm = xyzfile.readlines()
        except:
            output.print_message('xyz_file: '
                  +str(self.xyz_file)+' not found.')
            sys.exit()

        # use the number of atoms rather than number of lines in file
        natm       = int(xyz_gm[0].strip())
        self.asym  = []
        xyz        = []

        # do we have a multi-geometry xyz file?
        ngm = int(len(xyz_gm) / (natm+2))
        if ngm > 1:
            self.multi_geom = True

        # parse the geometry
        for i in range(2, natm+2):
            line = xyz_gm[i].strip().split()
            try:
                name_capitalized = line[0][0].upper()+line[0][1:]                
                atm_indx = atom_name.index(name_capitalized)
                self.asym.append(atom_name[atm_indx])
            except ValueError:
                sys.exit('atom '+str(line.strip()[0])+' not found.')

            try:
                xyz.append([float(line[j]) for j in range(1,4)])
            except:
                sys.exit('Cannot interpret input as a geometry')

        self.crds = np.array(xyz, dtype=float)

        return

    # 
    def set_geometry(self, atms, coords):
        """set the atoms and cartesian coordinates of the 
           Molecule object"""

        # if an xyz file is specified, this is default for reading
        # coordinates
        if self.xyz_file is not None and \
                              (len(atms)==0 and len(coords)==0):
            self.read_xyz()
            return

        # else use the values in atms and coords
        if all([atm.capitalize() in atom_name for atm in atms]):
            self.asym = [atm.capitalize() for atm in atms]
        else:
            print("ATOM list: "+str(atms)+
                  " contains unrecognized atom. Valid atoms are: "+
                  str(atom_name))
            sys.exit(1)

        try:
            self.crds = np.asarray(coords, dtype=float)
        except:
            print("coords need to be interpretable as a numpy array: "+
                    str(coords))
            sys.exit(1)

        if self.crds.shape != (len(self.asym), 3):
            print(" coordinate array needs to dimensions (dim,3): "+
                  str(self.crds.shape))
            sys.exit(1)         
            
        return

    # 
    def coords_updated(self):
        """return false if the pymol coordinates don't matach the 
           graci.molecule coordinates"""

        thrsh = 1.e-6
        pyc   = self.pymol().atom_coords(unit=self.units)

        if pyc.shape != self.crds.shape or \
                        np.linalg.norm(self.crds - pyc) > thrsh:
            return True
        else:
            return False

    #
    def symmetry_frame(self):
        """the symmetry frame of the PySCF molecule: (computational
        point group, origin, axes), or None without symmetry"""
        if self.mol_obj is None or not self.mol_obj.symmetry:
            return None
        return (str(self.mol_obj.groupname),
                np.array(self.mol_obj._symm_orig, dtype=float),
                np.array(self.mol_obj._symm_axes, dtype=float))

    #
    def pin_symmetry(self, frame):
        """pin the symmetry frame (the output of symmetry_frame) for
        the next call of run(); None: no change"""
        if frame is None:
            return
        self.sym_frame_grp  = str(frame[0])
        self.sym_frame_orig = np.array(frame[1], dtype=float)
        self.sym_frame_axes = np.array(frame[2], dtype=float)
        return

    # 
    def pymol(self):
        """return the pymol object"""
        return self.mol_obj

    # 
    def n_irrep(self):
        """return the number of irreps"""
        if self.comp_sym != 'c1':
            return nirrep[self.sym_indx]
        else:
            return 1

    # 
    def cart(self):
        """returns the cartesian geometry as an np array"""
        return self.crds

    #
    def atoms(self):
        """ returns a list of atoms"""
        return self.asym

    #
    def masses(self):
        """return the atomic masses"""
        return self.masses

    # 
    def n_atoms(self):
        """returns the number of atoms in the molecule"""
        return len(self.asym)

    #
    def nuc_charge_center(self):
        """
        determine the center of nuclear charge
        """
        coc_xyz = np.zeros(3, dtype=float)
        coords  = self.mol_obj.atom_coords()
        chg     = self.mol_obj.atom_charges()

        for ixyz in range(len(self.mol_obj.atom_coords())):
            coc_xyz += chg[ixyz]*coords[ixyz]

        if self.units == 'Angstrom':
            coc_xyz *= constants.bohr2ang
 
        return coc_xyz / np.sum(chg)

