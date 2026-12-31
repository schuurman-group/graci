"""
Harmonic frequencies, normal modes and IR intensities of the SCF state,
$frequencies section.

The section names an $scf section (method_label) or, as <scf label>_
<geomopt label>, the final geometry of a $geomopt section. The driver
requests the analytic Hessian ($scf hessian, native backend) from the
$scf section before it runs; at the final geometry of an optimisation the
SCF is repeated here from its converged orbitals, with the Hessian. An
$scf section that is restarted from a checkpoint brings its stored
Hessian, so that other masses need no new calculation.

The analysis is in graci.properties.normal_modes. Masses are the average
atomic masses; the keyword masses changes single atoms.
"""

import sys
import copy as copy
import numpy as np

import graci.utils.timing as timing
import graci.core.params as params
import graci.io.output as output
import graci.io.molden as molden
import graci.interfaces.sym.sym as sym
import graci.properties.normal_modes as normal_modes

# largest component of the gradient (Hartree/Bohr) of a stationary point
# (the default of $geomopt conv_grad_max)
GRAD_MAX = 4.5e-4


def mode_symmetry(pymol):
    """sym.Symmetry object of a PySCF molecule, None without a point group
       (D2h or a subgroup)"""
    grp = str(getattr(pymol, 'groupname', 'C1'))
    if not getattr(pymol, 'symmetry', False) or grp == 'C1' or grp not in sym.GROUPS:
        return None
    try:
        return sym.Symmetry(pymol)
    except sym.SymmetryError:
        return None


class Frequencies:
    """Class constructor for harmonic frequencies of the SCF state"""

    # the section that gives the Hessian is an $scf section
    method_section = 'scf'

    def __init__(self):
        # user defined quantities
        self.label          = 'freq'
        # label of the $scf section, or <scf label>_<geomopt label> for the
        # final geometry of an optimisation; None = the only $scf section
        self.method_label   = None
        # masses (amu) of single atoms: [[atom number, mass], ...]
        self.masses         = None
        self.verbose        = True

        # computed quantities
        # geometry (natm, 3) in Bohr, symbols and masses of the atoms
        self.crds           = None
        self.asym           = None
        self.atom_masses    = None
        # frequencies (cm^-1, imaginary ones as negative numbers), irreps
        # in the point group point_group, reduced masses (amu), force
        # constants (mDyne/Angstrom)
        self.freq           = None
        self.irrep          = None
        self.red_mass       = None
        self.force_const    = None
        self.point_group    = None
        # displacements of the atoms (nmode, natm, 3), normalised to one
        self.modes          = None
        # derivatives of the dipole moment (nmode, 3), e/sqrt(m_e), and IR
        # intensities (km/mol); None if the Hessian has no dipole derivatives
        self.dip_dq         = None
        self.ir_int         = None
        # zero-point energy (Hartree), number of imaginary frequencies, of
        # translations and rotations, and their frequencies without projection
        self.zpe            = None
        self.n_imag         = 0
        self.n_rigid        = 0
        self.freq_raw       = None
        # SCF energy and largest component of the gradient (None: unknown)
        self.energy         = None
        self.grad_max       = None
        # the Scf object with the Hessian
        self.final_method   = None

    def copy(self):
        """create a deepcopy of self"""
        new = Frequencies()
        for key, value in self.__dict__.items():
            if type(value).__name__ in params.valid_objs:
                setattr(new, key, value.copy())
            else:
                setattr(new, key, copy.deepcopy(value))
        return new

    def name(self):
        """the section in messages"""
        return '$frequencies ' + str(self.label)

    def prepare(self, scf, natm, optimised=False):
        """
        checks before the SCF sections run, and the request for the Hessian
        and the gradient of the $scf section scf; natm: number of atoms
        (None: known only after the restart);
        optimised: the section belongs to the final geometry of a $geomopt
        section that starts from scf
        """
        if str(scf.backend).lower() != 'native':
            sys.exit('\n ' + self.name() + ': the $scf section ' + str(scf.label) + ' must use '
                     'backend = native (the backend with analytic Hessians)\n')
        if self.masses is not None:
            # one table, whatever the shape of the input
            try:
                self.masses = np.array(self.masses, dtype=float).reshape(-1, 2)
            except (TypeError, ValueError):
                sys.exit('\n ' + self.name() + ': masses must be pairs of atom number and mass, '
                         'as in masses = [[2 2.0141] [3 2.0141]]\n')
        if natm is not None:
            self.mass_list(np.ones(natm))
        if not optimised:
            scf.hessian = True
            scf.gradient = True
        return

    def mass_list(self, average):
        """the masses (natm,): average, changed for the atoms in masses"""
        mass = np.array(average, dtype=float)
        if self.masses is None:
            return mass
        seen = []
        for atom, m in np.array(self.masses, dtype=float).reshape(-1, 2):
            if atom != round(atom) or not 1 <= atom <= mass.size:
                sys.exit('\n ' + self.name() + ': masses: there is no atom ' + '{:g}'.format(atom) +
                         ' (the molecule has ' + str(mass.size) + ' atoms)\n')
            if m <= 0. or atom in seen:
                sys.exit('\n ' + self.name() + ': masses: ' +
                         ('two masses' if atom in seen else 'the mass must be positive') +
                         ' for atom ' + '{:g}'.format(atom) + '\n')
            seen.append(atom)
            mass[int(atom) - 1] = m
        return mass

    @timing.timed
    def run(self, method, optimised=False):
        """normal modes from the Hessian of the Scf object method; at the
        final geometry of an optimisation (optimised) the Hessian is
        computed first"""

        if self.verbose:
            output.print_frequencies_header(self.label)
        if optimised:
            method = self.run_hessian(method)
        if getattr(method, 'hess', None) is None:
            sys.exit('\n ' + self.name() + ': the $scf section ' + str(method.label) + ' has no Hessian' +
                     (' in the checkpoint file; run it once without restart' if method.restart else '') + '\n')

        pymol = method.mol.pymol()
        self.final_method = method
        self.asym = list(method.mol.asym)
        self.crds = np.array(pymol.atom_coords())
        self.atom_masses = self.mass_list(method.mol.masses)
        self.energy = float(method.energy)
        self.grad_max = None if method.grad is None else float(np.abs(method.grad).max())

        res = normal_modes.normal_modes(method.hess, self.crds, self.atom_masses,
                                        dip_grad=getattr(method, 'dip_grad', None),
                                        symmetry=mode_symmetry(pymol))
        for key, value in res.items():
            setattr(self, 'point_group' if key == 'group' else key, value)

        if self.verbose:
            output.print_frequencies(self, GRAD_MAX)
        self.write_files()
        return

    def run_hessian(self, base):
        """the Scf object base (final geometry of an optimisation) once more
        from its orbitals, with the Hessian; it keeps its label"""
        scf = base.copy()
        scf.hessian = True
        # the gradient at this geometry is known
        scf.gradient = False
        scf.verbose = self.verbose
        scf.print_orbitals = False
        if scf.run(base.mol, base) is None:
            sys.exit('\n ' + self.name() + ': the SCF did not converge at the optimised geometry\n')
        scf.grad, scf.grad_info = base.grad, base.grad_info
        scf.gradient = base.gradient
        return scf

    def write_files(self, path=''):
        """freq_<label>.molden and freq_<label>.xyz"""
        if self.freq.size == 0:
            return
        fname = path + 'freq_' + str(self.label)
        molden.write_modes(fname + '.molden', self.asym, self.final_method.mol.pymol().atom_charges(),
                           self.crds, self.freq, self.modes, self.ir_int)
        output.write_modes_xyz(fname + '.xyz', self.asym, self.crds, self.freq,
                               self.irrep, self.modes)
        return

    def result_objs(self):
        """objects to be written to the checkpoint before this one: the Scf
        object with the Hessian"""
        return [] if self.final_method is None else [self.final_method.mol, self.final_method]
