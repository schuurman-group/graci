"""
A set of standard structures to store basis set
of MO information
"""
import os
import numpy as np
from pyscf.tools import molden

def write_orbitals(file_name, mol, orbs, 
                    occ=None, sym_lbl=None, ener=None, cart=None):
    """print the orbitals to molden dat file format. Code assumes
       input orbs are in pyscf format. Default is to output orbitals in
       cartesian AOs"""

    molden.from_mo(mol.pymol(), file_name, orbs, 
            symm=sym_lbl, occ=occ, spin='Alpha', ene=ener, 
            ignore_h=True)

    return

def write_modes(file_name, asym, charges, crds, freq, modes, ir_int=None):
    """normal modes in the molden format: geometry crds (natm, 3) in Bohr,
    frequencies (cm^-1, imaginary ones negative), displacements modes
    (nmode, natm, 3), IR intensities (km/mol)"""

    row = lambda v: ''.join('{:16.8f}'.format(round(x, 8) + 0.) for x in v)
    with open(file_name, 'w') as f:
        f.write('[Molden Format]\n[Atoms] AU\n')
        for A, x in enumerate(crds):
            f.write('{:<3s}{:5d}{:5d}'.format(asym[A], A+1, int(charges[A])) + row(x) + '\n')
        f.write('[FREQ]\n')
        for v in freq:
            f.write('{:14.4f}\n'.format(v))
        if ir_int is not None:
            f.write('[INT]\n')
            for v in ir_int:
                f.write('{:14.4f}\n'.format(v))
        f.write('[FR-COORD]\n')
        for A, x in enumerate(crds):
            f.write('{:<3s}'.format(asym[A]) + row(x) + '\n')
        f.write('[FR-NORM-COORD]\n')
        for k, mode in enumerate(modes):
            f.write('vibration {:6d}\n'.format(k+1))
            for x in mode:
                f.write(row(x) + '\n')

    return
