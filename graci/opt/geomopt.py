"""
Geometry optimisation of the SCF ground state or of a state of MRSF-TDDFT
or CV-MRSF-TDDFT, $geomopt section.

Without the keyword state the section names an $scf section (method_label;
the only one if absent) that runs with the native backend, whose analytic
nuclear gradients drive the optimisation ($scf gradient is switched on for
it). With state = n it names an $mrsftddft section, and its n-th adiabatic
state (in the order of the energies, over all irreps) is optimised. The
step-0 run of the section, at the input geometry, provides the first
energy and gradient (the driver requests it through prepare before the
sections run). From there the solver of graci.opt.meci_step takes steps in
Cartesian or in redundant internal coordinates
(graci.opt.internal_coords): the state is handed to it as a degenerate
pair with a null coupling vector, for which no constraint is active and
the steps are restricted-step rational-function steps (Besalu and Bofill)
on the energy with a damped BFGS update of the model Hessian, accepted or
rejected by the ratio of the actual to the predicted energy change. Each
new geometry is evaluated by the adapter of graci.opt.method_adapter on
copies of the objects of the section, started from the orbitals (and the
Davidson and Z-vectors) of the previous geometry. The step-0 objects are
left unchanged, so other sections that use them see the input geometry.

With point-group symmetry ($molecule use_sym or sym_grp) the search
stays in the point group: the gradient is totally symmetric, and
the computational point group of the input geometry is pinned for all
steps, with its origin and axes (Molecule.pin_symmetry), so that the
group and the irrep labels do not change if a geometry reaches a higher
symmetry. A stationary point found this way is a minimum within the
point group only: it can be a saddle point with respect to
displacements that lower the symmetry.

A state n is followed by its number, not by its character: where it
crosses another state the energy has a kink, and the optimisation cannot
converge if the minimum of state n is at a conical intersection. The
iteration table marks a neighbouring state within 0.1 eV, and with
symmetry it gives the irrep of the state.
"""

import sys
import copy as copy
import numpy as np
from pyscf.lib import param

import graci.utils.timing as timing
import graci.core.params as params
import graci.io.output as output
import graci.opt.meci_step as meci_step
import graci.opt.model_hessian as model_hessian
import graci.opt.internal_coords as internal_coords
import graci.opt.method_adapter as method_adapter


class Geomopt:
    """Class constructor for geometry optimisation objects"""

    # end of the message for a method_label that is not found
    method_hint = ('; a state of an $mrsftddft section is optimised with '
                   'the keyword state')

    def __init__(self):
        # user defined quantities
        self.label          = 'opt'
        # label of the $scf section, with state that of the $mrsftddft
        # section; None = the only one
        self.method_label   = None
        # adiabatic state (1-based) of an $mrsftddft section; None = the
        # SCF ground state
        self.state          = None
        # maximum number of optimisation steps
        self.max_iter       = 50
        # initial, smallest and largest trust radius: norm of the step in
        # the coordinates of the optimisation (Bohr; Bohr and rad for
        # internal coordinates)
        self.trust_radius   = 0.3
        self.trust_min      = 0.01
        self.trust_max      = 0.5
        # convergence: gradient without its rigid-body components
        # (Eh/Bohr, largest and rms Cartesian component), step (Bohr) and
        # change of the energy (Eh), which may replace the step criteria
        self.conv_grad_max  = 4.5e-4
        self.conv_grad_rms  = 3.e-4
        self.conv_step_max  = 1.8e-3
        self.conv_step_rms  = 1.2e-3
        self.conv_energy    = 1.e-6
        # starting Hessian: 'lindh' (model Hessian) or 'unit'
        self.hess_guess     = 'lindh'
        # Hessian update: 'bfgs' or 'none', and the number of secant pairs
        # used (0 = all)
        self.hess_update    = 'bfgs'
        self.hess_window    = 0
        # coordinates of the steps: 'cartesian' or 'internal' (redundant
        # internal coordinates)
        self.coordinates    = 'internal'
        # full SCF output at every step
        self.step_output    = False
        # trajectory file (xyz, Angstrom); None = geomopt_<label>.xyz
        self.traj_file      = None
        self.verbose        = True

        # computed quantities
        # 'converged', 'max_iter', 'rejected' (too many rejected steps)
        # or 'failed' (evaluations failed)
        self.status         = None
        self.converged      = False
        self.niter          = 0
        # history of the accepted geometries (n, natm, 3) in Bohr, the
        # energies (n,), trust radius, ratio of the actual to the
        # predicted energy change, gradient and step norms, wall time per
        # step (SCF + gradient), the gradient part of it, resident memory
        # after each step (MB) and SCF cycles
        self.geoms          = None
        self.energies       = None
        self.trust          = None
        self.rho            = None
        self.grad_max       = None
        self.grad_rms       = None
        self.step_max       = None
        self.step_rms       = None
        self.step_wall      = None
        self.step_grad_wall = None
        self.step_rss       = None
        self.step_scf_cycles = None
        # the accepted step into each geometry: lowest eigenvalue of the
        # Hessian in the space of the steps, number of secant pairs in
        # the Hessian, curvature of the model and of the secant pair
        # along the step (Eh/Bohr^2) and the iterations of the
        # back-transformation from internal coordinates
        self.step_hess_min  = None
        self.step_npairs    = None
        self.step_curv_model = None
        self.step_curv_secant = None
        self.step_bt_iter   = None
        # internal coordinates: number of primitives at the end, rebuilds
        # of the primitives and failed back-transformations; coord_final
        # is 'cartesian' if the run started or ended in Cartesian
        # coordinates
        self.n_prim         = 0
        self.n_rebuild      = 0
        self.n_bt_fail      = 0
        self.coord_final    = None
        # final geometry in the units of the $molecule section, symbols
        self.crds_final     = None
        self.asym           = None
        self.units          = None
        # final energy (Eh) and gradient (natm, 3), Eh/Bohr
        self.energy_final   = None
        self.grad_final     = None
        # wall time of the optimiser itself (s)
        self.opt_wall       = 0.
        # the Scf or Mrsftddft object at the final geometry
        self.final_method   = None
        # computational point group pinned for the steps ('c1' without
        # symmetry)
        self.point_group    = None

    def copy(self):
        """create a deepcopy of self"""
        new = Geomopt()
        for key, value in self.__dict__.items():
            if type(value).__name__ in params.valid_objs:
                setattr(new, key, value.copy())
            else:
                setattr(new, key, copy.deepcopy(value))
        return new

    @property
    def method_section(self):
        """the kind of section among which the driver looks up
        method_label: 'scf' or 'ci' (the sections of excited states)"""
        return 'scf' if self.state is None else 'ci'

    def prepare_scf(self, method, scf):
        """checks and requests for the SCF ground state"""
        if type(method).__name__ != 'Scf':
            sys.exit('$geomopt: method_label must name an $scf section'+
                     self.method_hint)
        if str(scf.backend).lower() != 'native':
            sys.exit('$geomopt: the $scf section '+str(scf.label)+' must use '
                     'backend = native (the backend with analytic gradients)')
        if scf.restart:
            sys.exit('$geomopt: the $scf section '+str(scf.label)+' must not be '
                     'restarted from a checkpoint file (restart = False)')
        # the step-0 run computes the gradient (this also tightens the
        # default orbital-gradient threshold of the SCF to 1e-6)
        method_adapter.ScfAdapter.request(method)
        return

    def prepare_state(self, method, scf):
        """checks and requests for a state of an $mrsftddft section"""
        if type(method).__name__ != 'Mrsftddft':
            sys.exit('$geomopt: with the keyword state, method_label must name an '
                     '$mrsftddft section (the only excited states with analytic '
                     'gradients)')
        st = np.atleast_1d(self.state)
        if st.size != 1 or not np.issubdtype(st.dtype, np.integer) or st[0] < 1:
            sys.exit('$geomopt: state must be one state number, e.g. state = 2')
        self.state = int(st[0])
        if str(method.precision).lower() != 'double':
            sys.exit('$geomopt: the $mrsftddft section must use precision = double')
        nst = int(np.sum(method.nstates))
        if self.state > nst:
            sys.exit('$geomopt: state '+str(self.state)+' does not exist (the '
                     +str(method.label)+' section has '+str(nst)+' states)')
        if nst == self.state:
            output.print_message('$geomopt: no state above '+str(self.state)+' is '
                                 'computed; a state crossing it from above would go '
                                 'unnoticed')
        method_adapter.MrsftddftStateAdapter.request(method, self.state - 1)
        # orbital noise of a loose SCF limits the gradients
        if scf.conv_tol_grad is None:
            scf.conv_tol_grad = 1.e-6
            output.print_message('$geomopt: $scf conv_tol_grad set to 1e-6 (the '
                                 'default leaves ~1e-4 Eh/Bohr of noise in the gradients)')
        return

    def prepare(self, method, scf, mol):
        """
        checks before the SCF and method sections run, and the request of
        the step-0 run: the gradient of the SCF state or of state
        """
        if len(mol.asym) < 2:
            sys.exit('$geomopt: at least two atoms are needed')
        if str(self.hess_guess).lower() not in ('lindh', 'unit'):
            sys.exit('$geomopt: hess_guess must be lindh or unit')
        if str(self.hess_update).lower() not in ('bfgs', 'none'):
            sys.exit('$geomopt: hess_update must be bfgs or none')
        if str(self.coordinates).lower() not in ('cartesian', 'internal'):
            sys.exit('$geomopt: coordinates must be cartesian or internal')
        if self.hess_window < 0:
            sys.exit('$geomopt: hess_window must be 0 (all steps) or positive')
        if not (0. < self.trust_min <= self.trust_radius <= self.trust_max):
            sys.exit('$geomopt: the trust radii must satisfy '
                     '0 < trust_min <= trust_radius <= trust_max')

        if self.state is None:
            self.prepare_scf(method, scf)
        else:
            self.prepare_state(method, scf)
        if scf.conv_tol_grad is not None and scf.conv_tol_grad > 1.e-5:
            output.print_message('$geomopt: $scf conv_tol_grad = '+str(scf.conv_tol_grad)+
                                 ' may limit the accuracy of the gradients (1e-6 advised)')
        return

    @timing.timed
    def run(self, method):
        """optimise the geometry starting from the step-0 run of method
        (the Scf or Mrsftddft object at the input geometry, with the
        gradient)"""
        mol0 = method.mol if self.state is None else method.scf.mol
        Z = mol0.pymol().atom_charges()
        self.asym = list(mol0.asym)
        self.units = str(mol0.units)

        if self.state is None:
            adapter = method_adapter.ScfAdapter(method, self.label,
                                                step_output=self.step_output)
        else:
            adapter = method_adapter.MrsftddftStateAdapter(
                method, self.state - 1, self.label, step_output=self.step_output)
        self.point_group = 'c1' if adapter.frame is None \
            else str(adapter.frame[0]).lower()

        if str(self.hess_guess).lower() == 'lindh':
            hess = lambda x: model_hessian.lindh(x, Z)
        else:
            hess = lambda x: 0.5*np.eye(x.size)
        # the pair is degenerate by construction: the gap criterion of
        # the solver is always met
        conv = {'gap': 1.0, 'grad_max': self.conv_grad_max,
                'grad_rms': self.conv_grad_rms, 'step_max': self.conv_step_max,
                'step_rms': self.conv_step_rms, 'energy': self.conv_energy}

        # coordinates of the steps: the primitives are set up at the
        # input geometry; if they do not span the internal motions the
        # optimisation runs in Cartesian coordinates
        raw0 = adapter.point0()
        coords = None
        if str(self.coordinates).lower() == 'internal':
            coords = internal_coords.RedundantInternals(
                Z, guess=str(self.hess_guess).lower())
            try:
                coords.build(raw0[0])
            except meci_step.CoordinateFailure as err:
                output.print_message('$geomopt: '+str(err)+
                                     '; the optimisation runs in Cartesian coordinates')
                coords = None

        solver = meci_step.MeciSolver(hess, conv, trust=self.trust_radius,
                                      trust_min=self.trust_min,
                                      trust_max=self.trust_max,
                                      hess_update=str(self.hess_update).lower(),
                                      hess_window=self.hess_window,
                                      max_iter=self.max_iter,
                                      approach='newton', gap_correction=False,
                                      coords=coords, algorithm='lagrangian')

        traj = self.traj_file if self.traj_file is not None \
            else 'geomopt_'+str(self.label)+'.xyz'
        last = traj[:-4]+'_last.xyz' if traj.endswith('.xyz') else traj+'_last'
        open(traj, 'w').close()

        if self.verbose:
            output.print_geomopt_header(self.label)
            output.print_geomopt_setup(self, method, coords)
            output.print_geomopt_iter_header()

        rows = []
        nevent = [0]

        def callback(it, pt, stp, flags, rho, nrej, acc):
            # the gradient is the one without rigid-body components; the
            # step statistics are those of the Cartesian displacement;
            # events: messages of the solver since the last row (rebuilt
            # or abandoned internal coordinates)
            row = {'it': it, 'e': pt.e[0],
                   'de': None if not rows else pt.e[0] - rows[-1]['e'],
                   'grad_max': float(np.max(np.abs(pt.gseam))),
                   'grad_rms': float(np.linalg.norm(pt.gseam)/np.sqrt(pt.x.size)),
                   'step_max': float(np.max(np.abs(stp.dx_cart))),
                   'step_rms': float(np.linalg.norm(stp.dx_cart)/np.sqrt(pt.x.size)),
                   'trust': stp.trust, 'rho': rho, 'nrej': nrej, 'flags': flags,
                   'acc': acc, 'events': solver.events[nevent[0]:],
                   'info': pt.info, 'x': pt.x.copy()}
            nevent[0] = len(solver.events)
            irrep = pt.info.get('irrep')
            if rows and irrep != rows[-1]['info'].get('irrep'):
                row['events'] = row['events'] + [
                    'state '+str(self.state)+' changes from '
                    +str(rows[-1]['info'].get('irrep'))+' to '+str(irrep)]
            rows.append(row)
            if self.verbose:
                output.print_geomopt_iter(row)
            comment = 'iteration {:d}  E = {:.10f} Eh'.format(it, pt.e[0])
            X = pt.x.reshape(-1, 3)*param.BOHR
            output.write_xyz(traj, self.asym, X, comment, 'a')
            output.write_xyz(last, self.asym, X, comment, 'w')

        res = solver.run(adapter.evaluate, raw0, callback=callback,
                         on_accept=adapter.accept, on_reject=adapter.reject)

        # results
        pt = res['point']
        self.status = res['status']
        self.converged = self.status == 'converged'
        self.niter = int(res['niter'])
        self.opt_wall = float(solver.wall)
        natm = len(self.asym)
        self.geoms = np.array([r['x'].reshape(natm, 3) for r in rows])
        self.energies = np.array([r['e'] for r in rows])
        self.trust = np.array([r['trust'] for r in rows])
        self.rho = np.array([np.nan if r['rho'] is None else r['rho'] for r in rows])
        self.grad_max = np.array([r['grad_max'] for r in rows])
        self.grad_rms = np.array([r['grad_rms'] for r in rows])
        self.step_max = np.array([r['step_max'] for r in rows])
        self.step_rms = np.array([r['step_rms'] for r in rows])
        self.step_wall = np.array([r['info'].get('eval_wall', 0.) for r in rows])
        self.step_grad_wall = np.array([np.nan if r['info'].get('grad_wall') is None
                                        else r['info']['grad_wall'] for r in rows])
        self.step_rss = np.array([np.nan if r['info'].get('rss_mb') is None
                                  else r['info']['rss_mb'] for r in rows])
        self.step_scf_cycles = np.array([-1 if r['info'].get('scf_cycles') is None
                                         else r['info']['scf_cycles'] for r in rows],
                                        dtype=int)
        # the accepted steps (numbers only: the checkpoint holds no
        # strings or None in arrays)
        acc = [r['acc'] for r in rows]
        self.step_npairs = np.array([-1 if a is None else a['npairs'] for a in acc],
                                    dtype=int)
        self.step_bt_iter = np.array([0 if a is None else a['bt_iter'] for a in acc],
                                     dtype=int)
        for attr, key in (('step_curv_model', 'curv_model'),
                          ('step_curv_secant', 'curv_secant'),
                          ('step_hess_min', 'hess_min')):
            setattr(self, attr, np.array([np.nan if a is None else a[key] for a in acc],
                                         dtype=float))
        self.coord_final = str(solver.coords.name)
        self.n_prim = int(solver.coords.nprim)
        self.n_rebuild = int(solver.coords.nrebuild) if coords is None \
            else int(coords.nrebuild)
        self.n_bt_fail = int(solver.nbt_fail)
        X = pt.x.reshape(natm, 3)
        self.crds_final = X.copy() if self.units.lower().startswith(('b', 'au')) \
            else X*param.BOHR
        self.energy_final = float(pt.e[0])
        self.final_method = adapter.current()
        self.grad_final = adapter.gradient()

        if self.verbose:
            output.print_geomopt_summary(self, pt.info.get('irrep'))

        adapter.finalise()
        return

    def result_objs(self):
        """the Molecule and Scf objects (for a state also the Mrsftddft
        object) at the final geometry, to be written to the checkpoint
        before this object"""
        method = self.final_method
        if method is None:
            return []
        if self.state is None:
            return [method.mol, method]
        return [method.scf.mol, method.scf, method]
