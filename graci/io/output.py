"""Module for performing file operations"""

import sys
import ctypes
import os as os
import numpy as np
from contextlib import contextmanager
from pyscf.lib import param
import graci.utils.constants as constants
import graci.utils.timing as timing
import graci.core.params as params
import graci.core.hamiltonians as hamiltonians

#
file_names = {'input_file'   : '',
              'out_file'     : None,
              'chkpt_file'   : '',
              'pyscf_out'    : None}

orb_formats = {'molden', 'gamess'}

@contextmanager
def output_file(file_name, mode):
    """return the file handle if file_name string is not None, else
       return stdout"""

    if file_name is None:
        yield sys.stdout
    else:
        with open(file_name, mode) as out_file:
            yield out_file

#
def print_message(message_str):
    """Print a message string to the output file"""

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n\n ATTENTION: '+str(message_str)+'\n')
        outfile.flush()

    return

#
def kword_str(value):
    """keyword value as typed in the input: (nested) lists of arrays
    with whitespace-separated entries, e.g. [[1 2] [1 3]]"""
    if isinstance(value, list) and any(isinstance(v, (list, np.ndarray)) for v in value):
        return '[' + ' '.join(kword_str(v) for v in value) + ']'
    return str(value)


def print_header(run_list):
    """print the output log file header"""
    global file_names

    header =(" -----------------------------------------------------\n"+
             "                                                     \n"+
             " GRaCI                                               \n"+
             " General Reference Configuration Interaction         \n"+
             "                                                     \n"+
             " Authors: Simon Neville and Michael Schuurman        \n"+
             "                                                     \n"+
             " -----------------------------------------------------\n")
    
    inp_key =" Input Parameters \n"
    calc_types = [type(calc_obj).__name__ for calc_obj in run_list]

    # Read input file. Small enough to gulp the whole thing
    with output_file(file_names['out_file'], 'w') as outfile:
        outfile.write(header+'\n\n')
        outfile.write(inp_key+'\n')

        for calc_obj in run_list:

            calc_name = type(calc_obj).__name__
            outfile.write('\n $'+calc_name+' section\n ------------\n')

            # if geometry object, we need to pull out the 
            # geometry
            if calc_name == 'geometry':
                gm  = calc_obj.geom()
                atm = calc_obj.atoms()

                for iatm in range(len(atm)):
                    cstr = '   '.join(['{:12.8f}'.format(gm[iatm,j]) 
                               for j in range(3)])
                    ostr = ' ' + str(atm[iatm]) + cstr
                    outfile.write(ostr+'\n')

            # outfile.write the keyword input
            ostr = '\n'
            for kword in params.kwords[calc_name].keys():
                ostr += ' '+kword.ljust(20,' ')+\
                        ' = '+kword_str(getattr(calc_obj,kword))+'\n'
            outfile.write(ostr)

        if 'Molecule' in calc_types:
            outfile.write('\n Symmetry Information\n ---------------\n')
            for calc_obj in run_list:
                # pull out the molecule objets and print symmetry
                # information for each molecule
                if type(calc_obj).__name__ == 'Molecule':

                    outfile.write(' $molecule '+str(calc_obj.label)+'\n')
                    outfile.write(' Full symmetry:     '+
                             str(calc_obj.full_sym)+'\n')
                    outfile.write(' Abelian sub-group: '+
                           str(calc_obj.comp_sym)+'\n')
                    outfile.write('\n')
                    outfile.flush()
        
    return

def print_rydano_header(rydano):
    """
    print header for Rydberg orbital generation
    """
    global file_names

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'Rydberg Orbital Generation, label = '+str(rydano.label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')                                   
        outfile.write(  '\n '+str('*'*LLEN))

        ostr = '\n\n -- Automatic Construction of an ANO basis for ' + \
               ' Rydberg states using KBJ\n' + \
               '    uncontracted primitives and a density '+ \
               ' constructed from the low-lying\n' + \
               '    virtual orbitals of the corresponding cation.\n'

        ostr+= '\n       See: K. Kaufmann, W. Baumeister, M. Jungen'+\
               '\n            J. Phys. B: At. Mol. Opt. Phys., 22, '+\
               ' 2223-2240, (1989).\n\n'

        outfile.write(ostr)
        outfile.flush()

    return  

def print_rydano_summary(exps, occ, nos, con_str):
    """print the result of the Rydberg ANO basis construction

    Args:
        prims:    the KBJ primitives used in the expansion
        occ:      the 'occupations' of the NOs 
        nos:      the contracted ANOs
        contract: the requested contraction to be added to basis

    Returns:
        None
    """

    with output_file(file_names['out_file'], 'a+') as outfile:
        ostr  = '\n Summary of ANO basis set generation\n'
        ostr += ' '+'-'*35

        ostr += '\n\n Exponents\n ----------\n'
        for l in range(len(exps)):
            ostr += '\n  l = '+str(l)+' | '+ \
                    ''.join(['{:10.6f}'.format(exps[l][i]) \
                      for i in range(len(exps[l]))])        

        ostr += '\n\n Contractions\n ------------'
        for l in range(len(nos)):
            ncon = len(occ[l])
            ostr += '\n\n angular momentum l='+str(l)+'\n'
            ostr += ' occ:'+' '.join(['{:10.4f}'.format(occ[l][i]) 
                                               for i in range(ncon)])
            ostr += '\n '+'-'*(13*ncon+5)+'\n'
            for n in range(nos[l].shape[0]):
                ostr += '\n     '
                ostr += ' '.join(['{:10.4f}'.format(nos[l][n,i]) 
                                                 for i in range(ncon)])
          
        ostr += '\n\n Contractions to be applied: '+str(con_str)

        outfile.write(ostr)
        outfile.flush()

    return
 
#
def print_scf_header(scf):
    """print the SCF header"""
    global file_names

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        if str(getattr(scf, 'backend', 'pyscf')).lower() == 'native':
            title = 'SCF Computation (native backend), label = '+str(scf.label)
        else:
            title = 'SCF Computation with PySCF, label = '+str(scf.label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')                                   
        outfile.write(  '\n '+str('*'*LLEN))

        if scf.restart:
            outfile.write('\n\n **** RESTART ACTIVATED ****\n\n')
            outfile.write(' Extracting SCF result from checkpoint file:'
                          + str(file_names['chkpt_file'])+'\n\n')
        
        outfile.flush()
      
    return

#
def print_scf_summary(scf):
    """print summary of the SCF computation"""
    global file_names

    with output_file(file_names['out_file'], 'a+') as outfile:
        if scf.mol.use_df:
            outfile.write(' density fitting employed, basis: '+
                            str(scf.auxbasis)+'\n')

        info = getattr(scf, 'scf_info', None)
        if str(getattr(scf, 'backend', 'pyscf')).lower() == 'native' and info:
            outfile.write(' native SCF: {:d} cycles ({:d} with the open-shell shortcut), '
                          '|g| = {:.1e}, dE = {:.1e}\n'.format(info['cycles'],
                          info['shortcut_cycles'], info['gradient_norm'], info['delta_e']))
            outfile.write(' time {:.2f} s (J {:.2f}, K {:.2f}, XC {:.2f}; AO values {}),'
                          ' PySCF data {:.2f} s\n'.format(info['time_run'], info['time_j'],
                          info['time_k'], info['time_xc'],
                          'cached' if info['ao_cache'] else 'streamed', info['time_data']))
            if info.get('df_blocked', False):
                outfile.write(' J and K in the symmetry-adapted basis: DF tensor {:.3f} GB, built in {:.2f} s\n'.format(
                              info['df_bytes']/1e9, info['time_df']))
            elif info.get('df_note', ''):
                outfile.write(' J and K with the full DF tensor: {}\n'.format(info['df_note']))
            if info.get('grid_unique', False):
                outfile.write(' XC quadrature on {:d} symmetry-unique grid points of {:d} ({})\n'.format(
                              info['grid_points'], info['grid_points_all'], info['grid_group']))
            elif info.get('grid_note', ''):
                outfile.write(' XC quadrature on the full grid: {}\n'.format(info['grid_note']))
            if info.get('start_projected', 0) > 0:
                outfile.write(' start density not totally symmetric (largest deviation {:.1e}): '
                              'projected onto the point group\n'.format(info['start_dev']))
            if info['min_overlap_eig'] < 1e-7:
                outfile.write(' WARNING: smallest overlap eigenvalue {:.1e} '
                              '(near-linear dependence)\n'.format(info['min_overlap_eig']))
        outfile.write(' REF energy        = {:16.10f}\n'.format(scf.energy))
        outfile.write(' Nuclear Repulsion = {:16.10f}\n\n'.format(scf.mol.enuc))
        outfile.write(' Orbital Energies and Occupations\n')
        outfile.write(' --------------------------------\n')
        outfile.write(' {:>5}  {:>9}  {:>10}  {:>8}\n'.
              format('Index','Symmetry','Energy','Occ'))

        orb_cnt = np.zeros(scf.mol.n_irrep(), dtype=int)

        for iorb in range(scf.nmo):
            sym_indx = scf.orb_sym[iorb]
            orb_cnt[sym_indx] += 1
            outfile.write(' {:5d}  {:>4d}({:>3})  {:10.5f}  {:8.4f}\n'.
                  format(iorb+1,
                         orb_cnt[sym_indx],
                         scf.orb_irrep[iorb],
                         scf.orb_ener[iorb],
                         scf.orb_occ[iorb]))
        outfile.flush()

    return

#
def print_scf_gradient(scf):
    """print the nuclear gradient of the SCF energy"""
    global file_names

    asym = scf.mol.asym
    info = scf.grad_info
    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Nuclear gradient of the REF energy (Hartree/Bohr)')
        if str(scf.xc).lower() != 'hf':
            outfile.write(', grid response included' if info['grid_response']
                          else ', fixed grid (no grid response)')
        outfile.write('\n   Atom          x                y                z')
        for A in range(len(asym)):
            outfile.write('\n   {:3d} {:2s}'.format(A+1, asym[A]) +
                          ''.join(['{:17.10f}'.format(v) for v in scf.grad[A]]))
        outfile.write('\n   max |gradient component|: {:.6e}'.format(np.abs(scf.grad).max()))
        outfile.write('\n   |sum over atoms| {:.1e}'.format(info['sum_rule']))
        outfile.write('\n gradient time {:.2f} s (DF 3-centre {:.2f}, XC {:.2f}, one-electron {:.2f}, '
                      'densities {:.2f}, weight response {:.2f}, set-up {:.2f})\n\n'.format(
                      info['time_total'], info['time_3c'], info['time_xc'], info['time_1e'],
                      info['time_prepare'] + info['time_2c'], info['time_wresp'], info['time_setup']))
        # petite list of the gradient integrals
        if info.get('petite', False):
            outfile.write(' gradient integrals over the symmetry-unique atom pairs and triples '
                          '({:d} operations): {:.3e} of {:.3e} DF 3-centre values\n\n'.format(
                          info['petite_ops'], info['values_3c'], info['values_3c_all']))
        elif info.get('petite_asked', False):
            outfile.write(' gradient integrals over all atom pairs and triples: the occupied orbitals '
                          'do not have the point group (deviation {:.1e})\n\n'.format(
                          max(info['petite_dev'])))
        outfile.flush()

    return

#
def print_scf_hessian(scf):
    """print the nuclear Hessian of the SCF energy (lower triangle)"""
    global file_names

    asym = scf.mol.asym
    info = scf.hess_info
    n    = 3*len(asym)
    ncol = 6
    lbl  = ['{:3d} {:2s} {}'.format(A+1, asym[A], c) for A in range(len(asym)) for c in 'xyz']
    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Nuclear Hessian of the REF energy (Hartree/Bohr^2)')
        if str(scf.xc).lower() != 'hf':
            outfile.write(', grid response included' if info['grid_response']
                          else ', fixed grid (no grid response)')
        for j0 in range(0, n, ncol):
            cols = range(j0, min(j0+ncol, n))
            outfile.write('\n\n' + 12*' ' + ''.join(['{:>13s}'.format(lbl[j]) for j in cols]))
            for i in range(j0, n):
                outfile.write('\n   ' + lbl[i] + ' ' +
                              ''.join(['{:13.7f}'.format(round(scf.hess[i, j], 7) + 0.) for j in cols if j <= i]))
        outfile.write('\n\n   |sum over atoms| {:.1e}, asymmetry {:.1e}'.format(info['sum_rule'], info['asymmetry']))
        if info.get('polarizability') is not None:
            pol = info['polarizability']
            outfile.write('\n   derivatives of the dipole moment: |sum over atoms - charge| {:.1e}'.format(info['dip_sum_rule']))
            outfile.write('\n   static polarizability (a.u.): ' + ', '.join([
                          '{} {:.4f}'.format('xyz'[a]+'xyz'[b], round(pol[a][b], 4) + 0.)
                          for a, b in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))]))
        outfile.write('\n   linear equations: {:d} iterations, {:d} products for {:d} displacements{:s}, '
                      'residual {:.1e} (hess_tol {:.0e})'.format(
                      info['iterations'], info['products'], n,
                      ' and the electric field' if info.get('polarizability') is not None else '',
                      info['residual'], info['hess_tol']))
        if not info['converged']:
            outfile.write('\n   WARNING: linear equations of the Hessian not converged')
        if info['negative'] > 0:
            outfile.write('\n   WARNING: the SCF solution is not a minimum: {:d} negative eigenvalue(s) of the '
                          'orbital Hessian, lowest {:.4f}'.format(info['negative'], info['lowest_eig']))
        outfile.write('\n Hessian time {:.2f} s (second-derivative integrals {:.2f}, first-order quantities {:.2f}, '
                      'XC {:.2f},\n   weights {:.2f}, linear equations {:.2f}, set-up {:.2f})\n'.format(
                      info['time_total'], info['time_second'], info['time_first'], info['time_xc'],
                      info['time_weights'], info['time_products'] + info['time_kernel'] + info['time_solver'],
                      info['time_setup']))
        # symmetry used
        if scf.scf_info.get('grid_group', ''):
            use = []
            if info['blocks']:
                use.append('blocks of irreps')
            if info['petite_ops'] > 1:
                use.append('symmetry-unique integrals ({:d} operations)'.format(info['petite_ops']))
            if info['grid_unique']:
                use.append('symmetry-unique grid points')
            outfile.write(' point group {} in the Hessian: {}\n'.format(
                          scf.scf_info['grid_group'], ', '.join(use) if use else 'not used'))
            if info['petite_asked'] and info['petite_ops'] < 2:
                outfile.write('   integrals over all atom pairs and triples: the occupied orbitals do not have '
                              'the point group\n')
        outfile.write('\n')
        outfile.flush()

    return

#
def print_dftmrci_header(label):
    global file_names

    LLEN = 76
    
    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'DFT/MRCI computation, label = '+str(label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')                                   
        outfile.write(  '\n '+str('*'*LLEN))
        outfile.flush()

    return

#
def print_mrsftddft_header(label):
    global file_names

    LLEN = 76
    
    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'MRSF-TDDFT computation, label = '+str(label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')                                   
        outfile.write(  '\n '+str('*'*LLEN))
        outfile.flush()

    return

#
def print_mrsftddft_states(ci_method):
    """print the MRSF-TDDFT eigenstate report"""
    global file_names

    mult_lbl = {1 : 'singlet', 3 : 'triplet'}[int(ci_method.mult)]
    irrlbl   = ci_method.scf.mol.irreplbl
    n_tot    = ci_method.n_states()
    e_ref    = ci_method.scf.energy
    e0       = ci_method.energies[0] if n_tot > 0 else e_ref

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n MRSF-TDDFT '+mult_lbl+' states\n')
        outfile.write(' -------------------------------\n')
        outfile.write(' Reference (ROKS triplet) energy: '
                      +'{:16.10f}'.format(e_ref)+' Ha\n')
        outfile.write(' HF exchange fraction: {:8.4f}'.format(ci_method.chf_eff)
                      +', spin-pair couplings: '
                      +', '.join('{:6.4f}'.format(x) for x in ci_method.spc_eff)
                      +'\n')
        extended = bool(getattr(ci_method, 'extended', False))
        outfile.write(' Response space: nocc(alpha) = '+str(ci_method.nocca)
                      +', nvirt(beta) = '+str(ci_method.nvirb)
                      +', dimension = '+str(ci_method.xdim)
                      +', naux = '+str(ci_method.naux)+'\n')
        nfc = int(getattr(ci_method, 'frozen_core', 0) or 0)
        if nfc > 0:
            outfile.write(' Frozen core: '+str(nfc)+' doubly occupied MOs '
                          'excluded from the response space\n')
        if extended:
            pi = str(getattr(ci_method, 'ext_space', 'published')).lower() == 'pi'
            outfile.write(' Extended MRSF-TDDFT: '+str(ci_method.ncv)
                          +' core-to-virtual configurations of '
                          +('the invariant lowest pair state (EMRSF-Pi)' if pi
                            else 'the closed-shell configuration G')
                          +' added, c_cp = '+'{:6.4f}'.format(ci_method.ccp_eff)
                          +(', XC kernel in the CV block' if ci_method.use_kernel
                            else ', no XC kernel in the CV block')
                          +(', Coulomb term scaled by kappa' if str(getattr(ci_method, 'ext_model', 'kernel')).lower() == 'kappa' else '')
                          +'\n')
            info = getattr(ci_method, 'pi_info', None)
            if pi and info is not None:
                outfile.write(' EMRSF-Pi parent weights (G, D, S): '
                              +' '.join('{:8.5f}'.format(x) for x in info['w'])
                              +'; pair-block eigenvalues (Ha): '
                              +' '.join('{:10.6f}'.format(x) for x in info['pair'])+'\n')
        for irrep in ci_method.irreps_nonzero():
            niter, iconv = ci_method.diag_info[irrep]
            outfile.write(' irrep '+str(irrlbl[irrep]).ljust(4)+': '
                          +str(ci_method.n_states_sym(irrep))+' roots, '
                          +str(niter)+' Davidson iterations'
                          +('' if iconv == 1 else ' (NOT CONVERGED)')+'\n')

        gcol = '   gamma_CV' if extended else ''
        outfile.write('\n State  Sym      Energy (Ha)    dE_ref (eV)'
                      '   dE_0 (eV)'+gcol+'   Dominant amplitudes\n')
        for i in range(n_tot):
            irr, st = ci_method.state_sym(i)
            e   = ci_method.energies[i]
            amp = ci_method.dominant_amplitudes(i)
            if len(amp) == 0:
                ampstr = ''
            else:
                ampstr = '  '.join('{:7.4f} {}'.format(c, l) for c, l in amp[:3])
            gstr = '   {:8.4f}'.format(ci_method.gamma_cv[i]) if extended else ''
            outfile.write(' {:4d}  {:4s} {:16.10f} {:12.4f} {:12.4f}{}   {}\n'.format(
                i+1, str(irrlbl[irr]), e, (e-e_ref)*constants.au2ev,
                (e-e0)*constants.au2ev, gstr, ampstr))
            for c, l in amp[3:]:
                outfile.write(' '*(55 + (11 if extended else 0))+'{:7.4f} {}\n'.format(c, l))
        outfile.flush()

    return

#
def print_dftmrci2_header(label):
    global file_names

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'DFT/MRCI(2) computation, label = '+str(label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str('*'*LLEN))
        outfile.flush()

    return

#
def print_refdiag_header():
    """print the reference space diagonalisation header"""
    global file_names

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Reference Space Diagonalisation\n')
        outfile.write(' -------------------------------')
        outfile.flush()

    return

#
def print_refdiag_summary(ci_method):
    """print the summary of the reference space diagonalisation"""
    global file_names

    mine = np.amin(ci_method.ref_ener)

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Reference state energies')
        outfile.write('\n -------------------------')

        fmat = '\n {:<3d} {:3} {:10.6f} {:10.6f}'
        
        for i in ci_method.irreps_nonzero():
            outfile.write('\n')
            for n in range(ci_method.n_states_sym(i)):
                outfile.write(fmat.format(n+1,
                                          ci_method.scf.mol.irreplbl[i],
                                          ci_method.ref_ener[i,n],
                                          (ci_method.ref_ener[i,n]-mine)*constants.au2ev))
                outfile.flush()

        outfile.write('\n')
                
    return

#
def print_mrcispace_header():
    """print the MRCI space generation header"""
    global file_names

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n MRCI Configuration Generation\n')
        outfile.write(' -------------------------------')
        outfile.flush()

#
def print_autoras_header():
    """print the automatic RAS space generation header"""
    global file_names

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Automatic RAS Space Generation\n')
        outfile.write(' -------------------------------')
        outfile.flush()

#
def print_dftmrci_states_header(prune):
    """print the DFT/MRCI eigenstate report header"""
    global file_names

    title = 'DFT/MRCI Eigenstates'
    if prune:
        title = 'p-'+title
    
    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n '+title+'\n')
        outfile.write(' -------------------------------')
        outfile.flush()

#
def print_dftmrci2_states_header():
    """print the DFT/MRCI(2) eigenstate report header"""
    global file_names

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n DFT/MRCI(2) Eigenstates\n')
        outfile.write(' -------------------------------')
        outfile.flush()
        
#
def print_cleanup():
    """shutdown the timers and print timing information"""
    global file_names

    ostr = timing.print_timings()

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write(ostr)
        outfile.flush()
        
    return

#
def print_promotion(ref, states, irr, pd, pa):
    """print attachment and detachment numbers for a set of states,
       relative to state 'ref'"""

    with output_file(file_names['out_file'], 'a+') as outfile:
        ostr =      '\n\n --------------------------------------------'
        ostr = ostr + '\n Promotion Numbers'
        ostr = ostr + '\n --------------------------------------------'
        outfile.write(ostr)

        ostr = '\n\n {:8s} -> {:8s}  {:10s}  {:10s}'
        outfile.write(ostr.format('state'.rjust(8), 
                                  'state'.rjust(8),
                                  'P(detach)'.rjust(10), 
                                  'P(attach)'.rjust(10)))

        for ist in range(len(states)):
            st_str1 = str(states[ref]+1)+' ('+str(irr[ref])+')'
            st_str2 = str(states[ist]+1)+' ('+str(irr[ist])+')'
            ostr = '\n {:8s} -> {:8s}  {:10.4f}  {:10.4f}'
            outfile.write(ostr.format(st_str1.rjust(8),
                                      st_str2.rjust(8),
                                      pd[ist], pa[ist]))

    return

#
def print_moments(states, irr, momts):
    """prints out the dipole moment vector"""

    with output_file(file_names['out_file'], 'a+') as outfile:
        ostr =    '\n\n\n --------------------------------------------'
        ostr = ostr + '\n Electronic Moments'
        ostr = ostr + '\n --------------------------------------------'
        outfile.write(ostr)

        ostr =      '\n\n Dipole Moments'
        ostr = ostr + '\n --------------'
        outfile.write(ostr)
        ostr =      '\n\n Dipole moment components are given in a.u.,'+ \
                         ' the total moment is in Debye'
        outfile.write(ostr)
        ostr = '\n\n {:8s} {:10s} {:10s} {:10s}    {:10s}'
        outfile.write(ostr.format('state'.rjust(8), 'x   '.rjust(10),
                                  'y   '.rjust(10), 'z   '.rjust(10),
                                  'total (D)'.rjust(10)))

        for ist in range(len(states)):
            st_str = str(states[ist]+1)+' ('+str(irr[ist])+')'
            mu_vec = momts.dipole(states[ist])
            mu     = np.linalg.norm(mu_vec)*constants.au2debye

            ostr = '\n {:8s} {:10.6f} {:10.6f} {:10.6f}    {:10.6f}'
            outfile.write(ostr.format(st_str.rjust(8), mu_vec[0], 
                                      mu_vec[1], mu_vec[2], mu))

        ostr =      '\n\n Quadrupole Moments'
        ostr = ostr + '\n ------------------'
        outfile.write(ostr)
        ostr =  '\n\n All quadrupole tensor elements are given in a.u.'
        ostr += '\n Qij is traceless: Qij = 3rirj - r^2 * delta[i,j]'
        outfile.write(ostr)
        ostr = '\n\n {:8s} {:9s} {:9s} {:9s} {:9s} {:9s} {:9s} {:9s}' 
        outfile.write(ostr.format('state'.rjust(8), 'xx  '.rjust(9), 
                                  'xy  '.rjust(9),  'xz  '.rjust(9), 
                                  'yy  '.rjust(9),  'yz  '.rjust(9), 
                                  'zz  '.rjust(9),  'r^2 '.rjust(9)))

        for ist in range(len(states)):
            st_str = str(states[ist]+1)+' ('+str(irr[ist])+')'
            q_tens = momts.quadrupole(states[ist])
            q2     = momts.second_moment(states[ist])

            ostr = '\n {:8s} {:9.4f} {:9.4f} {:9.4f} {:9.4f} {:9.4f} {:9.4f} {:9.4f}'
            outfile.write(ostr.format(st_str.rjust(8), q_tens[0,0], 
                                      q_tens[0,1], q_tens[0,2],
                                      q_tens[1,1], q_tens[1,2],
                                      q_tens[2,2], q2))

    outfile.write('\n')
    outfile.flush()
            
    return

#
def print_mrsftddft_gradient_header(label):
    """ print out the header of the MRSF-TDDFT gradients"""

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'MRSF-TDDFT gradient, label = '+str(label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str('*'*LLEN))
        outfile.flush()

    return

#
def print_mrsftddft_gradient_results(ci, states, res):
    """ print the gradients of the MRSF states (Hartree/Bohr)"""

    mol  = ci.scf.mol
    asym = mol.asym
    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n\n MRSF-TDDFT section: '+str(ci.label)+
                      ', manifold: '+('singlets' if ci.mult == 1 else 'triplets'))
        outfile.write('\n Reference (ROKS) energy: '+
                      '{:16.10f}'.format(ci.scf.energy)+' Ha')
        zs = res.get('zvec_stats', {}) or {}
        outfile.write('\n Z-vector solver: '+str(zs.get('solver', ci.zvec_solver))+
                      ', tolerance '+'{:.1e}'.format(ci.zvec_tol))
        if zs.get('solver') == 'native':
            outfile.write('\n Z-vector: shared subspace, minimal residual, preconditioner {:s}; '
                          '{:d} operator products{:s}, basis {:d}{:s}; lowest Ritz value of '
                          'D^-1 H {:.3f}'.format(zs['precond'], zs['products'],
                          ' (+{:d} kernel-free)'.format(zs['inner_products']) if zs['inner_products'] else '',
                          zs['basis'], ', {:d} restart(s)'.format(zs['restarts']) if zs['restarts'] else '',
                          zs['ritz'][0]))
        nfc = int(getattr(ci, 'frozen_core', 0) or 0)
        if nfc > 0:
            outfile.write('\n Frozen core: '+str(nfc)+' doubly occupied MOs; canonical '
                          'multipliers of the frozen-active core rotations, max |zeta| per state: '+
                          ' '.join('{:.2e}'.format(v) for v in res.get('zeta_max', [])))
        if res.get('somo_gap', None) is not None:
            outfile.write('\n Extended method: SOMO gap {:.4f} Ha{:s}; canonical multiplier of the '
                          'O1-O2 rotation, zeta_12 per state: '.format(
                              float(res['somo_gap']),
                              '  (WARNING: small gap, zeta_12 ~ 1/gap)' if res['somo_gap'] < 1.0e-2 else '')+
                          ' '.join('{:.2e}'.format(v) for v in res.get('zeta_12', [])))
        if res.get('pi', None) is not None:
            pi = res['pi']
            outfile.write('\n Extended method, parent Pi: pair-block eigenvalues {:.6f} {:.6f} {:.6f} Ha, '
                          'w = ({:.5f} {:.5f} {:.5f}), gap {:.4f} Ha{:s}'.format(
                              *[float(v) for v in pi['pair']], *[float(v) for v in pi['w']], float(pi['gap']),
                              '  (WARNING: small gap, z_w ~ 1/gap)' if float(pi['gap']) < 1.0e-2 else ''))
            outfile.write('\n   per state: |z_w| '+' '.join('{:.2e}'.format(v) for v in pi['zw_norm'])+
                          ';  Q_12 = F_12 - F_21 (0 by invariance) '+
                          ' '.join('{:.1e}'.format(v) for v in pi['q12']))
        t = res['times']
        outfile.write('\n Timings (s): reference gradient {:.2f}, '
                      'RHS {:.2f}, Z-vector {:.2f}, families {:.2f}, '
                      'AO derivative contraction {:.2f}, 1e/XC {:.2f}'.format(
                          t.get('ref', 0.0), t['rhs'], t['zvec'], t['families'], t['2e_ao'], t['1e_xc']))
        pet = res.get('petite', None)
        if pet is not None and pet['operations'] > 1:
            outfile.write('\n   gradient integrals over the symmetry-unique atom pairs and triples '
                          '({:d} operations): {:.3e} of {:.3e} DF 3-centre values'.format(
                          pet['operations'], pet['values'], pet['values_all']))
        if 'xc_kernel' in t:
            outfile.write('\n   of which XC grid kernel {:.2f} ({:d} calls), XC probe {:.2f}; AO values {:s}'.format(
                          t['xc_kernel'], int(t['xc_calls']), t['xc_probe'],
                          'cached' if t['xc_cached'] else 'streamed (raise mem_budget to cache)'))
        xcp = res.get('xc_points', None)
        if xcp is not None and xcp['group'] is not None:
            outfile.write('\n   XC terms on {:d} symmetry-unique grid points of {:d} ({}), passes per vector: {}'.format(
                          xcp['points'], xcp['all'], xcp['group'], ' '.join(str(n) for n in xcp['passes'])))
        elif xcp is not None and xcp['note']:
            outfile.write('\n   XC terms on the full grid: {}'.format(xcp['note']))
        if ci.verbose and 'detail' in t:
            det = t['detail']
            for grp in ('setup', 'rhs', 'zvec', 'fam', 'ao', '1e'):
                items = [(k, v) for k, v in det.items() if k.startswith(grp + ':')]
                if items:
                    outfile.write('\n   '+grp+' detail (s): '+
                                  ', '.join('{:s} {:.2f}'.format(k.split(':', 1)[1].strip(), v)
                                            for k, v in items))
        outfile.write('\n\n Gradient of the ROKS reference (Hartree/Bohr)')
        outfile.write('\n   Atom          x                y                z')
        for A in range(len(asym)):
            outfile.write('\n   {:3d} {:2s}'.format(A+1, asym[A]) +
                          ''.join(['{:17.10f}'.format(v) for v in res['grad_ref'][A]]))
        for k, st in enumerate(states):
            irr = ci.state_sym(st)[0]
            outfile.write('\n\n State {:3d} ({:s}), E = {:16.10f} Ha, '
                          'Z-vector: {:d} iterations, residual {:.2e}{:s}'.format(
                          st+1, mol.irreplbl[irr], ci.energy(st),
                          int(res['zvec_niter'][k]), float(res['zvec_resid'][k]),
                          '' if res['zvec_converged'][k] else '  (NOT CONVERGED)'))
            outfile.write('\n Gradient (Hartree/Bohr)')
            outfile.write('\n   Atom          x                y                z')
            for A in range(len(asym)):
                outfile.write('\n   {:3d} {:2s}'.format(A+1, asym[A]) +
                              ''.join(['{:17.10f}'.format(v) for v in res['grad'][k][A]]))
            outfile.write('\n   max |gradient component|: {:.6e}'.format(
                          np.abs(res['grad'][k]).max()))
        outfile.write('\n')
        outfile.flush()

    return

#
def print_mrsftddft_gradient_nacs(ci):
    """Print the derivative couplings requested by nac_pairs in an
    $mrsftddft section."""

    if not ci.nac:
        return

    mol = ci.scf.mol
    asym = mol.asym
    with output_file(file_names['out_file'], 'a+') as outfile:
        if any(result['d'] is None for result in ci.nac):
            # couplings not divided by the gap (MECI optimisation): the
            # gap-scaled, translation-invariant coupling vector
            outfile.write('\n\n Interstate coupling vectors <I|dH/dR|J> + (E_J - E_I) dU (Eh/bohr)')
            for result in ci.nac:
                I, J = result['pair']
                h = result['scaled_h_etf']
                outfile.write('\n\n <{:d}|dH/dR|{:d}>, |h| = {:.6f}, '
                              'E_J - E_I = {:.6f} Eh'.format(I + 1, J + 1,
                              np.linalg.norm(h), result['dE']))
                outfile.write('\n   Atom          x                y                z')
                for A, row in enumerate(h):
                    outfile.write('\n   {:3d} {:2s}'.format(A + 1, asym[A]) +
                                  ''.join('{:17.10f}'.format(v) for v in row))
            outfile.write('\n')
            outfile.flush()
            return
        outfile.write('\n\n Derivative couplings (1/bohr)')
        for result in ci.nac:
            I, J = result['pair']
            outfile.write('\n\n <{:d}|d/dR {:d}>, |d| = {:.6f}, '
                          'E_J - E_I = {:.6f} Eh'.format(
                              I + 1, J + 1, np.linalg.norm(result['d']),
                              result['dE']))
            if result.get('sym') is not None:
                outfile.write('\n   symmetry {:s} (projection removed a relative component '
                              '{:.1e})'.format(result['sym'], result['sym_resid']))
            if result.get('zvec_niter') is not None:
                outfile.write('\n   Z-vector of the pair: {:d} iterations, residual {:.2e}{:s}'.format(
                    result['zvec_niter'], result['zvec_resid'],
                    '' if result['zvec_converged'] else '  (NOT CONVERGED)'))
            outfile.write('\n   Atom          x                y                z')
            for A, row in enumerate(result['d']):
                outfile.write('\n   {:3d} {:2s}'.format(A + 1, asym[A]) +
                              ''.join('{:17.10f}'.format(v) for v in row))
            d_etf = result.get('d_etf')
            if d_etf is not None:
                outfile.write('\n\n <{:d}|d/dR {:d}>, ETF-corrected (h/dE + dU, translation '
                              'invariant), |d| = {:.6f}'.format(I + 1, J + 1, np.linalg.norm(d_etf)))
                outfile.write('\n   Atom          x                y                z')
                for A, row in enumerate(d_etf):
                    outfile.write('\n   {:3d} {:2s}'.format(A + 1, asym[A]) +
                                  ''.join('{:17.10f}'.format(v) for v in row))
            d_erf = result.get('d_erf')
            if d_erf is not None:
                outfile.write('\n\n <{:d}|d/dR {:d}>, ETF+ERF-corrected (linear and angular '
                              'momentum conserving), |d| = {:.6f}'.format(I + 1, J + 1, np.linalg.norm(d_erf)))
                outfile.write('\n   Atom          x                y                z')
                for A, row in enumerate(d_erf):
                    outfile.write('\n   {:3d} {:2s}'.format(A + 1, asym[A]) +
                                  ''.join('{:17.10f}'.format(v) for v in row))
        outfile.write('\n')
        outfile.flush()

    return

#
def print_meciopt_header(label):
    """print the header of a MECI optimisation"""

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'MECI optimisation, label = '+str(label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str('*'*LLEN))
        outfile.flush()

    return

#
def print_meciopt_setup(opt, method, I, J, coords=None):
    """print the settings of a MECI optimisation; coords: the redundant
    internal coordinates, None for Cartesian coordinates"""

    projected = str(opt.algorithm).lower() == 'projected'

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n\n Method section:   $'+type(method).__name__.lower()+
                      ' '+str(method.label))
        outfile.write('\n States:           {:d} and {:d} (adiabatic, energy order)'.format(I + 1, J + 1))
        outfile.write('\n Algorithm:        '+('projected gradient, two phases (Sicilia, '
                      'Blancafort, Bearpark, Robb 2008)' if projected
                      else 'Lagrangian (composite steps)'))
        if coords is None:
            outfile.write('\n Coordinates:      Cartesian, translations and rotations '
                          'projected out')
        else:
            outfile.write('\n Coordinates:      redundant internal, '+str(coords.nprim)+
                          ' primitives')
            outfile.write('\n                   ('+coords.summary()+')')
        outfile.write('\n Hessian:          '+str(opt.hess_guess)+' guess, '+
                      str(opt.hess_update)+' update ('+('all steps' if opt.hess_window == 0
                      else 'window '+str(opt.hess_window))+')')
        if projected:
            outfile.write('\n Far phase:        quasi-Newton steps on the composite gradient '
                          'above a gap of {:.1e} Eh'.format(opt.gap_switch))
            outfile.write('\n Near phase:       Newton step of the gap and step on the '
                          'projected gradient')
        else:
            outfile.write('\n Approach:         '+('steps on the penalty function Ebar + mu dE '
                          'far from the seam' if str(opt.approach).lower() == 'penalty'
                          else 'Newton steps of the gap'))
            outfile.write('\n Gap step:         '+('second-order correction from the measured '
                          'seam curvature' if opt.gap_correction else 'first order'))
        outfile.write('\n Trust radius:     {:.3f} {:s} (range {:.3f} - {:.3f})'.format(
                      opt.trust_radius, 'Bohr' if coords is None else '(Bohr, rad)',
                      opt.trust_min, opt.trust_max))
        outfile.write('\n Convergence:      gap {:.1e} Eh, seam gradient max/rms '
                      '{:.1e}/{:.1e} Eh/Bohr,'.format(opt.conv_gap, opt.conv_grad_max,
                                                    opt.conv_grad_rms))
        outfile.write('\n                   step max/rms {:.1e}/{:.1e} Bohr '
                      'or average-energy change {:.1e} Eh'.format(
                      opt.conv_step_max, opt.conv_step_rms, opt.conv_energy))
        outfile.write('\n Warm starts:      '+('on' if opt.warm_start else 'off'))
        outfile.write('\n')
        outfile.flush()

    return

#
def print_meciopt_iter_header():
    """print the header of the MECI iteration table"""

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n iter        E_I (Eh)          E_J (Eh)    gap (eV)  '
                      'seam grad max/rms     step max/rms     trust     rho   conv  notes')
        outfile.write('\n '+'-'*124)
        outfile.flush()

    return

#
def print_meciopt_iter(row):
    """print one row of the MECI iteration table: convergence flags in
    the order gap, seam gradient, step, average-energy change (Y = met);
    notes: the step into this geometry was a step on the penalty
    function (pen) or a far-phase step of the projected algorithm
    (far), rejected trial steps, Davidson (D) or Z-vector (Z) not
    converged, a neighbouring state within 0.1 eV (N), SCF cycles.
    Messages of the optimiser about the coordinates are printed above
    the row"""

    f = row['flags']
    conv = ''.join('Y' if c else '.' for c in
                   (f['gap'], f['grad_max'] and f['grad_rms'],
                    f['step_max'] and f['step_rms'], f['energy']))
    info = row['info']
    notes = []
    if row.get('acc') is not None and row['acc']['kind'] == 'penalty':
        notes.append('pen')
    if row.get('acc') is not None and row['acc']['kind'] == 'far':
        notes.append('far')
    if row['nrej'] > 0:
        notes.append('rejected '+str(row['nrej']))
    if not info.get('davidson_conv', True):
        notes.append('D')
    if not info.get('zvec_conv', True):
        notes.append('Z')
    gaps = [g for g in (info.get('gap_below'), info.get('gap_above')) if g is not None]
    if gaps and min(gaps)*constants.au2ev < 0.1:
        notes.append('N')
    if info.get('scf_cycles') is not None and row['it'] > 0:
        notes.append('scf '+str(info['scf_cycles']))
    rho = '    ---' if row['rho'] is None else '{:7.2f}'.format(row['rho'])

    with output_file(file_names['out_file'], 'a+') as outfile:
        for event in row.get('events', []):
            outfile.write('\n      '+str(event))
        outfile.write('\n {:4d} {:17.10f} {:17.10f} {:10.6f}  {:9.2e} {:9.2e}  {:8.1e} {:8.1e} '
                      '{:7.4f} {:s}  {:s}  {:s}'.format(
                      row['it'], row['e'][0], row['e'][1], row['de']*constants.au2ev,
                      row['grad_max'], row['grad_rms'], row['step_max'], row['step_rms'],
                      row['trust'], rho, conv, ' '.join(notes)))
        outfile.flush()

    return

#
def print_meciopt_summary(opt, I, J, au2ev):
    """print the result of a MECI optimisation"""

    status = {'converged': 'converged',
              'max_iter':  'NOT converged: maximum number of iterations reached',
              'rejected':  'NOT converged: too many rejected steps',
              'failed':    'NOT converged: the electronic structure failed at the trial geometries'}

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n\n MECI optimisation '+status.get(opt.status, str(opt.status))+
                      ' after {:d} steps'.format(opt.niter))
        e = opt.energies[-1]
        outfile.write('\n\n E_{:<3d} = {:17.10f} Eh'.format(I + 1, e[0]))
        outfile.write('\n E_{:<3d} = {:17.10f} Eh'.format(J + 1, e[1]))
        outfile.write('\n gap    = {:17.10f} Eh = {:.6f} eV'.format(e[1] - e[0],
                                                                   (e[1] - e[0])*au2ev))
        outfile.write('\n\n Final geometry ('+str(opt.units)+')')
        for A, row in enumerate(opt.crds_final):
            outfile.write('\n {:<3s}'.format(opt.asym[A]) +
                          ''.join('{:16.10f}'.format(v) for v in row))

        c = opt.ci_char
        if opt.converged:
            outfile.write('\n\n Intersection parameters (first order, Fdez. Galvan et al., '
                          'JCTC 12, 3636 (2016))')
            outfile.write('\n   pitch          {:12.6f} Eh/Bohr'.format(c['pitch']))
            outfile.write('\n   asymmetry      {:12.6f}'.format(c['asymmetry']))
            outfile.write('\n   relative tilt  {:12.6f}'.format(c['rel_tilt']))
            outfile.write('\n   tilt heading   {:12.6f} rad'.format(c['heading']))
            outfile.write('\n   P              {:12.6f}  ({:s})'.format(
                          c['P'], 'peaked' if c['P'] < 1. else 'sloped'))
            outfile.write('\n   B              {:12.6f}  ({:s})'.format(
                          c['B'], 'bifurcating' if c['B'] < 1. else 'single path'))

        if str(opt.coordinates).lower() == 'internal':
            if opt.coord_final == 'internal':
                outfile.write('\n\n Internal coordinates: {:d} primitives, rebuilt {:d} times, '
                              '{:d} failed back-transformations'.format(
                              opt.n_prim, opt.n_rebuild, opt.n_bt_fail))
            else:
                outfile.write('\n\n Internal coordinates were abandoned: the optimisation '
                              'ended in Cartesian coordinates')

        nstep = max(len(opt.step_eval) - 1, 1)
        outfile.write('\n\n Mean wall time per step {:.2f} s (SCF, integrals and method {:.2f} s); '
                      'optimiser {:.3f} s in total'.format(float(np.sum(opt.step_eval))/nstep,
                      float(np.sum(opt.step_wall))/nstep, opt.opt_wall))
        traj = opt.traj_file if opt.traj_file is not None else 'meciopt_'+str(opt.label)+'.xyz'
        outfile.write('\n Trajectory: '+traj+' (Angstrom)\n')
        outfile.flush()

    return

#
def print_geomopt_header(label):
    """print the header of a geometry optimisation"""

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'Geometry optimisation, label = '+str(label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str('*'*LLEN))
        outfile.flush()

    return

#
def print_geomopt_setup(opt, method, coords=None):
    """print the settings of a geometry optimisation; coords: the
    redundant internal coordinates, None for Cartesian coordinates"""

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n\n Method section:   $'+type(method).__name__.lower()+
                      ' '+str(method.label)+' (ground state, analytic gradients)')
        outfile.write('\n Algorithm:        restricted-step rational-function steps, '
                      'trust radius from the')
        outfile.write('\n                   ratio of the actual to the predicted '
                      'energy change')
        if getattr(opt, 'point_group', None) not in (None, 'c1'):
            outfile.write('\n Point group:      '+str(opt.point_group)+
                          ', pinned for all steps (the search stays in this group)')
        else:
            outfile.write('\n Point group:      c1 (no symmetry)')
        if coords is None:
            outfile.write('\n Coordinates:      Cartesian, translations and rotations '
                          'projected out')
        else:
            outfile.write('\n Coordinates:      redundant internal, '+str(coords.nprim)+
                          ' primitives')
            outfile.write('\n                   ('+coords.summary()+')')
        outfile.write('\n Hessian:          '+str(opt.hess_guess)+' guess, '+
                      str(opt.hess_update)+' update ('+('all steps' if opt.hess_window == 0
                      else 'window '+str(opt.hess_window))+')')
        outfile.write('\n Trust radius:     {:.3f} {:s} (range {:.3f} - {:.3f})'.format(
                      opt.trust_radius, 'Bohr' if coords is None else '(Bohr, rad)',
                      opt.trust_min, opt.trust_max))
        outfile.write('\n Convergence:      gradient max/rms {:.1e}/{:.1e} Eh/Bohr,'.format(
                      opt.conv_grad_max, opt.conv_grad_rms))
        outfile.write('\n                   step max/rms {:.1e}/{:.1e} Bohr '
                      'or energy change {:.1e} Eh'.format(
                      opt.conv_step_max, opt.conv_step_rms, opt.conv_energy))
        outfile.write('\n')
        outfile.flush()

    return

#
def print_geomopt_iter_header():
    """print the header of the iteration table of a geometry optimisation"""

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n iter         E (Eh)         dE (Eh)     '
                      'grad max/rms       step max/rms     trust     rho  conv  notes')
        outfile.write('\n '+'-'*106)
        outfile.flush()

    return

#
def print_geomopt_iter(row):
    """print one row of the iteration table of a geometry optimisation:
    convergence flags in the order gradient, step, energy change
    (Y = met); notes: rejected trial steps, SCF cycles. Messages of the
    optimiser about the coordinates are printed above the row"""

    f = row['flags']
    conv = ''.join('Y' if c else '.' for c in
                   (f['grad_max'] and f['grad_rms'],
                    f['step_max'] and f['step_rms'], f['energy']))
    info = row['info']
    notes = []
    if row['nrej'] > 0:
        notes.append('rejected '+str(row['nrej']))
    if info.get('scf_cycles') is not None:
        notes.append('scf '+str(info['scf_cycles']))
    rho = '    ---' if row['rho'] is None else '{:7.2f}'.format(row['rho'])
    de = '       ---  ' if row['de'] is None else '{:12.3e}'.format(row['de'])

    with output_file(file_names['out_file'], 'a+') as outfile:
        for event in row.get('events', []):
            outfile.write('\n      '+str(event))
        outfile.write('\n {:4d} {:17.10f} {:s}  {:9.2e} {:9.2e}  {:8.1e} {:8.1e} '
                      '{:7.4f} {:s}  {:s}  {:s}'.format(
                      row['it'], row['e'], de, row['grad_max'], row['grad_rms'],
                      row['step_max'], row['step_rms'], row['trust'], rho, conv,
                      ' '.join(notes)))
        outfile.flush()

    return

#
def print_geomopt_summary(opt):
    """print the result of a geometry optimisation"""

    status = {'converged': 'converged',
              'max_iter':  'NOT converged: maximum number of iterations reached',
              'rejected':  'NOT converged: too many rejected steps',
              'failed':    'NOT converged: the SCF failed at the trial geometries'}

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n\n Geometry optimisation '+status.get(opt.status, str(opt.status))+
                      ' after {:d} steps'.format(opt.niter))
        outfile.write('\n\n E = {:17.10f} Eh   (change from the input geometry '
                      '{:.3e} Eh)'.format(opt.energy_final,
                                          opt.energy_final - float(opt.energies[0])))
        outfile.write('\n\n Final geometry ('+str(opt.units)+')')
        for A, row in enumerate(opt.crds_final):
            outfile.write('\n {:<3s}'.format(opt.asym[A]) +
                          ''.join('{:16.10f}'.format(v) for v in row))
        outfile.write('\n\n Final gradient (Hartree/Bohr)')
        outfile.write('\n   Atom          x                y                z')
        for A, row in enumerate(opt.grad_final):
            outfile.write('\n   {:3d} {:2s}'.format(A+1, opt.asym[A]) +
                          ''.join('{:17.10f}'.format(v) for v in row))

        if str(opt.coordinates).lower() == 'internal':
            if opt.coord_final == 'internal':
                outfile.write('\n\n Internal coordinates: {:d} primitives, rebuilt {:d} times, '
                              '{:d} failed back-transformations'.format(
                              opt.n_prim, opt.n_rebuild, opt.n_bt_fail))
            else:
                outfile.write('\n\n Internal coordinates were abandoned: the optimisation '
                              'ended in Cartesian coordinates')

        nstep = max(len(opt.step_wall) - 1, 1)
        outfile.write('\n\n Mean wall time per step {:.2f} s (of which gradient {:.2f} s); '
                      'optimiser {:.3f} s in total'.format(
                      float(np.sum(opt.step_wall))/nstep,
                      float(np.nansum(opt.step_grad_wall[1:]))/nstep, opt.opt_wall))
        traj = opt.traj_file if opt.traj_file is not None else 'geomopt_'+str(opt.label)+'.xyz'
        outfile.write('\n Trajectory: '+traj+' (Angstrom)\n')
        outfile.flush()

    return

#
def write_xyz(fname, asym, crds, comment, mode):
    """write (append) one xyz frame"""

    with open(fname, mode) as f:
        f.write('{:d}\n{:s}\n'.format(len(asym), comment))
        for A, row in enumerate(crds):
            f.write('{:<3s}'.format(asym[A]) +
                    ''.join('{:16.10f}'.format(v) for v in row) + '\n')

    return

#
def print_frequencies_header(label):
    """print the header of a $frequencies section"""

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'Harmonic frequencies, label = '+str(label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str('*'*LLEN))
        outfile.write('\n')
        outfile.flush()

    return

#
def freq_str(value, width=10, digits=2):
    """a frequency; imaginary ones (negative numbers) with an i"""

    if value < 0.:
        return '{:{w}.{d}f}i'.format(-value, w=width-1, d=digits)
    return '{:{w}.{d}f}'.format(value, w=width, d=digits)

#
def print_frequencies(frq, grad_max):
    """print the results of a $frequencies section; grad_max: largest
    gradient component of a stationary point"""

    scf  = frq.final_method
    natm = len(frq.asym)
    nvib = len(frq.freq)

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n SCF section {:s}, E = {:.10f} Eh'.format(str(scf.label), frq.energy))
        outfile.write('\n Point group of the modes: '+str(frq.point_group).lower())
        outfile.write('\n\n Geometry (Bohr) and masses (amu)')
        for A in range(natm):
            outfile.write('\n   {:3d} {:<2s}'.format(A+1, frq.asym[A]) +
                          ''.join('{:16.8f}'.format(v) for v in frq.crds[A]) +
                          '{:14.6f}'.format(frq.atom_masses[A]))

        if frq.grad_max is None:
            outfile.write('\n\n The gradient at this geometry is not known')
        else:
            outfile.write('\n\n Largest component of the gradient: {:.1e} Eh/Bohr'.format(frq.grad_max))
            if frq.grad_max > grad_max:
                outfile.write('\n WARNING: this is not a stationary point (gradient above {:.1e} Eh/Bohr); '
                              'the\n frequencies depend on the coordinates and have no clear '
                              'meaning'.format(grad_max))
        outfile.write('\n Frequencies of the {:d} translations and rotations before their projection '
                      '(cm-1):\n  '.format(frq.n_rigid) + ''.join(freq_str(v) for v in frq.freq_raw))

        if nvib == 0:
            outfile.write('\n\n No vibrations\n')
            outfile.flush()
            return

        ir = frq.ir_int is not None
        outfile.write('\n\n mode  irrep   frequency   reduced mass   force constant' +
                      ('   |dmu/dQ|   IR intensity' if ir else ''))
        outfile.write('\n                  (cm-1)          (amu)         (mDyne/A)' +
                      ('     (a.u.)       (km/mol)' if ir else ''))
        outfile.write('\n '+'-'*(82 if ir else 56))
        for k in range(nvib):
            outfile.write('\n {:4d}  {:<5s} {:s} {:14.4f} {:16.5f}'.format(
                          k+1, frq.irrep[k], freq_str(frq.freq[k], 11), frq.red_mass[k], frq.force_const[k]))
            if ir:
                outfile.write(' {:12.5f} {:13.3f}'.format(np.linalg.norm(frq.dip_dq[k]), frq.ir_int[k]))
        if not ir:
            outfile.write('\n No IR intensities: the Hessian was stored without the derivatives of the dipole moment')
        outfile.write('\n\n Imaginary frequencies: {:d}'.format(frq.n_imag))
        outfile.write('\n Zero-point energy:     {:.7f} Eh = {:.2f} cm-1 = {:.4f} eV'.format(
                      frq.zpe, frq.zpe*constants.au2cm, frq.zpe*constants.au2ev))
        if frq.n_imag > 0:
            outfile.write(' (real frequencies only)')

        # displacements, six modes per block
        outfile.write('\n\n Normal modes: displacements of the atoms, normalised to one')
        for k0 in range(0, nvib, 6):
            cols = range(k0, min(k0+6, nvib))
            outfile.write('\n\n   mode     '+''.join('{:11d}'.format(k+1) for k in cols))
            outfile.write('\n   irrep    '+''.join('{:>11s}'.format(frq.irrep[k]) for k in cols))
            outfile.write('\n   frequency'+''.join(freq_str(frq.freq[k], 11) for k in cols))
            for A in range(natm):
                for c in range(3):
                    outfile.write(('\n   {:3d} {:<2s} '.format(A+1, frq.asym[A]) if c == 0 else '\n'+10*' ') + 'xyz'[c] + ' ' +
                                  ''.join('{:11.5f}'.format(round(frq.modes[k][A, c], 5) + 0.) for k in cols))
        outfile.write('\n\n Files: freq_{0:s}.molden, freq_{0:s}.xyz (Angstrom)\n'.format(str(frq.label)))
        outfile.flush()

    return

#
def write_modes_xyz(fname, asym, crds, freq, irrep, modes):
    """xyz file with one frame per normal mode: geometry crds (Bohr, written
    in Angstrom) and the displacement of every atom"""

    with open(fname, 'w') as f:
        for k, mode in enumerate(modes):
            f.write('{:d}\nmode {:d}, {:s}, {:s} cm-1\n'.format(len(asym), k+1, irrep[k],
                                                               freq_str(freq[k], 1, 4).strip()))
            for A in range(len(asym)):
                f.write('{:<3s}'.format(asym[A]) +
                        ''.join('{:16.10f}'.format(v*param.BOHR) for v in crds[A]) +
                        ''.join('{:14.8f}'.format(round(v, 8) + 0.) for v in mode[A]) + '\n')

    return

#
def print_transition_header(label):
    """ print out Transition section header"""

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'Transition, label = '+str(label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str('*'*LLEN))
        outfile.flush()

    return

#
def print_transition_table(init_st, init_sym, final_st, final_sym, 
                           exc_ener, f0l, f2l, f0v, f2v, f0xyz, mu,
                           promo, rep): 
    """print out the summary files for the transition moments"""

    with output_file(file_names['out_file'], 'a+') as outfile:
        # print a table of oscillator strengths and transition 
        # dipole vectors

        fstr = '\n\n Transitions, initial state = {:3d}({:>3})'
        outfile.write(fstr.format(init_st, init_sym))
        outfile.write(', representation: '+rep)
        outfile.write('\n '+65*'-')

        header  = '\n\n  Initial     Final    Exc Ener                  '
        header += '             Transition Dipole      '
        
        if len(promo) == len(final_st):
            header+= '    Promotion Numbers\n'

        undr_str = '-' * (len(header))

        header += '  State       State      (eV)     f0(L)    f0(V)'
        header += '    f2(V)       x        y        z'
        if len(promo) == len(final_st):
            header += '      attach     detach'

        fstr   = '\n {:3d}({:>3}) -> {:3d}({:>3}) {:7.2f}'+ \
            ' '+3*'{:9.4f}'+'  '+3*'{:9.4f}'+' {:8.4f}   {:8.4f}'
                
        outfile.write(header)
        outfile.write('\n '+undr_str)
        outfile.write('\n')
        
        for i in range(len(final_st)):
            outfile.write(fstr.format(
                init_st,
                init_sym,
                final_st[i],
                final_sym[i],
                exc_ener[i]*constants.au2ev, 
                f0l[i], 
                f0v[i], 
                f2v[i],
                *mu[i][:],
                *promo[i]))

        outfile.flush()
    return


def print_spinorbit_header(label):
    """ print out Spinorbit section header"""

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'Spinorbit, label = '+str(label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str('*'*LLEN)+'\n')
        outfile.flush()

    return

def print_spinorbit_table(hsoc, hdim, stlbl, socc, thrsh):
    """print out the summary files for the SOC matrix elements"""

    # max bra/ket label length
    llen = max([len(lbl[0]) for lbl in stlbl])

    # table header
    delim = ' '+'-'*(53+2*llen)+'\n'

    fstrh = '  {:<'+str(llen)+'}' \
        + ' {:>3}' \
        + ' {:>4}' \
        + '   ' \
        + ' {:<'+str(llen)+'}' \
        + ' {:>3}' \
        + ' {:>4}' \
        + ' {:>11}' \
        + ' {:>11}\n' \

    fstrm = '  {:<'+str(llen)+'}' \
        + ' {:3d}' \
        + ' {:4.1f}' \
        + '   ' \
        + ' {:<'+str(llen)+'}' \
        + ' {:3d}' \
        + ' {:4.1f}' \
        + ' {:11.4f}' \
        + ' {:11.4f}' \
        + ' {:>4}\n'

    fstrh2 = '  {:<'+str(llen)+'}' \
        + ' {:>3}' \
        + '   ' \
        + ' {:<'+str(llen)+'}' \
        + ' {:>3}' \
        + ' {:>11}\n'

    fstrm2 = '  {:<'+str(llen)+'}' \
        + ' {:3d}' \
        + '   ' \
        + ' {:<'+str(llen)+'}' \
        + ' {:3d}' \
        + ' {:11.4f}' \
        + ' {:>4}\n'


    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n\n  Spin-Orbit Coupling Matrix')
        outfile.write('\n'+delim)
        outfile.write(fstrh.format('Bra','I','M','Ket','I','M',
                                        'Re <SOC>','Im <SOC>'))
        outfile.write(delim)

        for i in range(hdim):
            for j in range(0, i):

                soc_cm = hsoc[i,j] * constants.au2cm

                if np.abs(soc_cm) > thrsh:
                    outfile.write(fstrm.format(stlbl[i][0],
                                              stlbl[i][2] + 1,
                                              stlbl[i][3],
                                              stlbl[j][0],
                                              stlbl[j][2] + 1,
                                              stlbl[j][3],
                                              np.real(soc_cm),
                                              np.imag(soc_cm),
                                              'cm-1'))
        outfile.write(delim)    

        outfile.write('\n  Spin-Orbit Coupling Constants')
        outfile.write('\n'+delim)
        outfile.write(fstrh2.format('Bra','I','Ket','J','SOCC'))
        outfile.write(delim)
        for i in range(len(socc)):
            socc_cm = socc[i][4] * constants.au2cm
            if np.abs(socc_cm) > thrsh:
                outfile.write(fstrm2.format(socc[i][0], socc[i][1]+1, 
                                            socc[i][2], socc[i][3]+1, 
                                            socc_cm, 'cm-1'))
        outfile.write(delim)
        outfile.flush()

    return


def print_hsoc_eig(eig, vec, hdim, stlbl):
    """print out the summary of the eigenpairs of H_SOC"""

    # max bra/ket label length
    llen = max([len(lbl[0]) for lbl in stlbl])

    thrsh = 1e-3

    delim = ' '+'-'*(31+llen)
    
    fstr_en = '\n  State {:3d}:' \
        + ' {:10.4f},' \
        + ' {:10.4f} eV'

    fstr_vec = '\n  ({:7.4f}, {:7.4f})' \
        + ' {:<'+str(llen)+'}' \
        + ' {:3d}' \
        + ' {:4.1f}'

   
    with output_file(file_names['out_file'], 'a+') as outfile:
    
        outfile.write('\n Spin-Orbit Eigenstates\n')
        outfile.write(delim+'\n')
 
        for i in range(hdim):

            outfile.write('\n'+delim)
            de = (eig[i] - eig[0]) * constants.au2ev
            outfile.write(fstr_en.format(i+1, eig[i], de))
            outfile.write('\n'+delim)

            indx = np.flip(np.argsort(np.abs(vec[:, i])))

            for j in range(hdim):
                if np.abs(vec[indx[j], i]) > thrsh:
                    outfile.write(fstr_vec.format(
                                          np.real(vec[indx[j], i]),
                                          np.imag(vec[indx[j], i]),
                                          stlbl[indx[j]][0],
                                          stlbl[indx[j]][2] + 1,
                                          stlbl[indx[j]][3]))
            outfile.write('\n'+delim+'\n')      
        outfile.flush()            
    
    return


def print_overlap_header(label):
    """print out Overlap section header"""

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'Overlap, label = '+str(label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str('*'*LLEN)+'\n')
        outfile.flush()

    return


def print_overlaps(trans_list, overlaps, bra_label, ket_label,
                   bra_irreplbl, ket_irreplbl, bra_state_sym,
                   ket_state_sym):
    """
    Prints the table of wave function overlaps
    """

    # max bra/ket label length
    llen = max(len(bra_label), len(ket_label))
    
    # table header
    delim = ' '+'-'*(45)
    print('\n'+delim, flush=True)

    fstr = '  {:'+str(10+llen)+'}'
    print(fstr.format('Bra Label: '+bra_label), flush=True)
    print(fstr.format('Ket Label: '+ket_label), flush=True)
    
    print(delim, flush=True)
    
    fstr = '  {:<12} {:<12} {:<12}'
    
    print(fstr.format('Bra State',
                      'Ket State',
                      'Overlap'),
          flush=True)
    
    print(delim, flush=True)

    # Overlaps
    fstr = '{:4d} {:<7} {:4d} {:<8} {:>9.6f}'
    for indx in range(len(trans_list)):
        
        sij = overlaps[indx]
        
        if np.imag(sij) == 0.:
            sij = np.real(sij)
        
        bk_st = trans_list[indx]
            
        [birr, bst] = bra_state_sym[bk_st[0]]
        [kirr, kst] = ket_state_sym[bk_st[1]]
                
        #if birr != kirr:
        #    continue

        if np.abs(sij) < 1e-6:
            continue
        
        bra_irrlbl = bra_irreplbl[birr]
        ket_irrlbl = ket_irreplbl[kirr]
        
        print(fstr.format(bk_st[0]+1, '('+bra_irrlbl+')',
                          bk_st[1]+1, '('+ket_irrlbl+')',
                          np.real(sij)),
              flush=True)

    # table footer
    print(delim, flush=True)
        
    return

def print_dyson_header(label):
    """print out Dyson section header"""

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'Dyson, label = '+str(label)
        lpad = int(0.5*(max(0,LLEN-len(title))))
        pstr = str('*'.ljust(lpad)+title)
        pstr = pstr.ljust(LLEN-1)+'*'

        outfile.write('\n\n '+str('*'*LLEN))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str(pstr))
        outfile.write(  '\n '+str('*'.ljust(LLEN-1))+'*')
        outfile.write(  '\n '+str('*'*LLEN)+'\n')
        outfile.flush()

    return

#
def print_dyson_table(init_st, init_sym, final_st, final_sym, 
                      exc_ener, sqnorm): 
    """
    prints out the summary of a Dyson orbital calculation for
    a single initial state
    """

    with output_file(file_names['out_file'], 'a+') as outfile:

        delim = ' '+50*'-'

        fstr = '\n Ionisation probabilities, initial state = {:3d}({:>3})'
        outfile.write('\n\n'+delim)
        outfile.write(fstr.format(init_st, init_sym))
        outfile.write('\n'+delim)

        header  = '\n  Initial     Final    Exc Ener    <psi_D|psi_D>'
        header += '\n  State       State      (eV)'

        fstr   = '{:3d}({:>3}) -> {:3d}({:>3}) {:7.2f}'+ \
                '    {:9.4f} \n'

        outfile.write(header)
        outfile.write('\n '+delim)
        outfile.write('\n')

        for i in range(len(final_st)):
            outfile.write(fstr.format(init_st,
                                      init_sym,
                                      final_st[i],
                                      final_sym[i],
                                      exc_ener[i]*constants.au2ev, 
                                      sqnorm[i]))

        outfile.write(delim)
            
    return
    
#
def print_param_header(options, exc_ref, ci_objs):
    """
    print header for reparameterization run
    """

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Parameterization Optimization Run\n')
        outfile.write(' -----------------------------------\n')

        try:
            n_omp = os.environ['OMP_NUM_THREADS']
        except KeyError:
            n_omp = 1
        outfile.write('\n Maximum number of parallel processes:  '+ 
                                 str(params.nproc))
        outfile.write('\n Number of threads requested:           '+ 
                                 str(n_omp))
        outfile.write('\n N_proc x N_thread:                     '+
                                 str(int(params.nproc)*int(n_omp)))

        outfile.write('\n\n Reference Data ------------\n\n')
        for molecule, states in exc_ref.items():
            outfile.write(' '+str(molecule)+': '+str(states)+'\n')

        outfile.write('\n Found Reference States -----\n\n')
        for molecule in ci_objs.keys():
            outfile.write(' '+str(molecule) + ': ' + 
                              str(ci_objs[molecule]) + '\n') 

        outfile.write('\n Initial Parameter Values\n')
        outfile.write(  ' --------------------------------------\n\n')
        for ham in options.keys():
            pstr = ''.join(['{:10.6f}']*len(options[ham]['params']))
            ostr = ' {:15s}: '.format(ham)
            ostr += pstr.format(*options[ham]['params'])
            outfile.write(ostr+'\n')

        outfile.write('\n\n')
        outfile.flush()

    return

#
def print_param_iter(cur_iter, params, error):
    """
    Print results of current parameterization iterations
    """

    with output_file(file_names['out_file'], 'a+') as outfile:

        nparam = len(params)
        args   = [cur_iter] + list(params) + [error]
        fstr   =  ' iteration {:>5d} |'
        fstr   += ' parameters: ' + ' '.join(['{:10.8f}']*nparam)
        fstr   += ' |error| = {:10.8f}\n'

        outfile.write(fstr.format(*args))
        outfile.flush()

    return

def print_param_scan_head(label, p0, bnds, ngrid):
    """
    print the head for the parameter scan
    """

    with output_file(file_names['out_file'], 'a+') as outfile:

        fmt = '\n {:>15s} {:>15s} {:>15s} {:>15s} {:>15s}'
        outfile.write(fmt.format('type', '[param]', 'param[min]', 
                                                'param[max]', 'ngrid'))
        outfile.write(fmt.format(*[''.join(['-']*15)]*5))
        outfile.write('\n')

        fmt2 = '\n {:>15s} {:>15.8f} {:>15.8f} {:>15.8f} {:>15.8f}'
        for i in range(len(p0)):
            outfile.write(fmt2.format(label[i], p0[i], bnds[i][0], 
                                                 bnds[i][1], ngrid[i]))
        outfile.write('\n')
        outfile.flush()

    return

def print_param_scan_iter(hval, step, err):
    """
    print scan line
    """

    with output_file(file_names['out_file'], 'a+') as outfile:

        fmt  = '\n '
        fmt += ' params= ' + ''.join([' {:>15.8f}']*len(hval))
        fmt += ' step= ' + ''.join([' {:4d}']*len(hval))
        fmt += ' err= {:>15.8f}'

        args = hval.tolist() + step + [err]
        outfile.write(fmt.format(*args)) 
        outfile.flush()

    return

#
def print_param_results(options, res, target, init_ener, final_ener):
    """
    print result of a parameterization run
    """

    with output_file(file_names['out_file'], 'a+') as outfile:

        outfile.write('\n\n Results\n')
        outfile.write(' -----------------------------------------')
        outs = [str(res['message']), res['fun'], res['nfev']]

        outfile.write('\n Status:            {:>50s}'.format(outs[0]))
        outfile.write('\n Norm of Error:     {:50.8f}'.format(outs[1]))
        outfile.write('\n # of Evaluations:  {:50d}'.format(outs[2]))

        outfile.write('\n\n Final Parameter Values')
        outfile.write('\n -----------------------------------------\n')
        for ham in options.keys():
            pstr = ''.join(['{:10.6f}']*len(options[ham]['params']))
            ostr = ' {:15s}: '.format(ham)
            ostr += pstr.format(*options[ham]['params'])
            outfile.write(ostr+'\n')

        outfile.write('\n\n Reference Data')
        outfile.write('\n -----------------------------------------')

        tstr = '\n {:<20s} {:>10s} {:>10s}'+' '.join(['{:>10s}']*5)+'\n'
        fstr = '\n {:<20s} {:>10s} {:>10s}'+' '.join(['{:10.5f}']*5)
        estr = '\n {:<52s} {:10.5f} {:10.5f}'

        outfile.write(tstr.format('Molecule', 'istate', 'fstate', 
                                  'Reference', 'Initial', 'Final', 
                                  '\u0394[Final]', '\u0394|Error|'))

        au_ev = constants.au2ev

        n = 0
        for mol,st in target.items():
            n += len(target[mol].keys())        

        err  = np.zeros((2, n), dtype=float)
        n    = 0
        for molecule, states in target.items():
            for trans, ener in target[molecule].items():
                init, final  = trans.strip().split()
                exc_i = (init_ener[molecule][final] - 
                               init_ener[molecule][init]) * au_ev
                exc_f = (final_ener[molecule][final] - 
                               final_ener[molecule][init]) * au_ev
                err_i = exc_i - ener
                err_f = exc_f - ener

                (err[0,n], err[1,n]) = (err_i, err_f)

                n       += 1
                outfile.write(fstr.format(molecule, init, final, ener, 
                            exc_i, exc_f, err_f, abs(err_f)-abs(err_i)))

        mae   = [ np.sum(np.absolute(err[i,:])) / n 
                                                      for i in range(2)]
        rmsd  = [ np.sqrt(np.dot(err[i,:], err[i,:]) / n) 
                                                      for i in range(2)] 
        maxe  = [ err[i, np.argmax( np.absolute( err[i,:]))]
                                                      for i in range(2)]
        mean  = [ np.sum(err[i,:]) / n for i in range(2)]
        stdev = [ np.sqrt( np.dot( err[i,:] - mean[i], 
                                   err[i,:] - mean[i] ) / n) 
                                                      for i in range(2)]

        outfile.write('\n'+'-'*(86))
        outfile.write(estr.format('MAE', mae[0], mae[1]))
        outfile.write(estr.format('RMSD', rmsd[0], rmsd[1]))
        outfile.write(estr.format('STD. DEV.', stdev[0], stdev[1]))
        outfile.write(estr.format('MAX ERR.',maxe[0], maxe[1]))
        outfile.write('\n')

        outfile.flush()

    return

def print_param_analysis(p_vals, target, eners):
    """
    print result of a parameterization run
    """

    with output_file(file_names['out_file'], 'a+') as outfile:

        outfile.write('\n\n Error Analysis')
        outfile.write('\n -----------------------------------------')

        tstr = '\n {:<20s} {:>10s} {:>10s}'+' '.join(['{:>10s}']*3)+'\n'
        fstr = '\n {:<20s} {:>10s} {:>10s}'+' '.join(['{:10.5f}']*3)
        estr = '\n {:<52s} {:10.5f}'

        outfile.write(tstr.format('Molecule', 'istate', 'fstate',
                                  'Reference', 'Computed', 
                                  '\u0394[Energy]'))

        au_ev = constants.au2ev

        n = 0
        for mol,st in target.items():
            n += len(target[mol].keys())

        err  = np.zeros(n, dtype=float)
        n    = 0
        for molecule, states in target.items():
            for trans, ener in target[molecule].items():
                init, final  = trans.strip().split()
                exc          = (eners[molecule][final] -
                                eners[molecule][init]) * au_ev
                err[n]       = exc - ener

                outfile.write(fstr.format(molecule, init, final, ener,
                                          exc, err[n] ))
                n += 1

        mae   = np.sum(np.absolute(err)) / n
        rmsd  = np.sqrt(np.dot(err, err) / n)
        maxe  = err[np.argmax( np.absolute( err))]
        mean  = np.sum(err) / n
        stdev = np.sqrt( np.dot( err - mean, err - mean ) / n)

        outfile.write('\n'+'-'*(86))
        outfile.write(estr.format('MAE', mae))
        outfile.write(estr.format('RMSD', rmsd))
        outfile.write(estr.format('STD. DEV.', stdev))
        outfile.write(estr.format('MAX ERR.',maxe))
        outfile.write('\n')

        outfile.flush()

    return



#
def print_bdd_header():
    """print the block diagonalisation diabatisation header"""
    global file_names

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Block Diagonalisation Diabatisation\n')
        outfile.write(' -----------------------------------')
        outfile.flush()

    return

def print_diabpot(diabpot, nroots, nirr, irrlbl):
    """
    Prints the table of diabatic potential matrix elements for each irrep
    """

    delim = ' '+'-'*(36)

    fstr = '{:4d} {:4d}     {:10.6f}'

    # table header
    print('\n'+delim, flush=True)
    print('  Diabatic potential matrix elements', flush=True)
    
    # loop over irreps
    for irr in range(nirr):
        if nroots[irr] == 0:
            continue
        
        # sub-table header
        print(delim, flush=True)
        print('  '+irrlbl[irr]+' block', flush=True)
        print(delim, flush=True)

        # matrix elements for this irrep
        for i in range(nroots[irr]):
            for j in range(i,nroots[irr]):
                print(fstr.format(i+1, j+1, diabpot[irr][i,j]),
                      flush=True)
                
    # table footer
    print(delim, flush=True)

    return

def print_coords(crds, asym):
    """prints a set Cartesian coordinates and atom labels"""

    fstr = ' {:<}'+3*'  {:10.7f}'

    print('\n\n Cartesian Coordinates', flush=True)
    print(' ---------------------', flush=True)
    for i in range(crds.shape[0]):
        print(fstr.format(asym[i],
                          crds[i,0],
                          crds[i,1],
                          crds[i,2]),
              flush=True)
    
    return

def print_orientation(mol):
    """prints the move of a molecule to the standard orientation of its
       point group (Molecule.orient) and the frame of the quadrature
       grids if it is not the Cartesian frame"""

    fstr = '   {:>2} = ' + 3*' {:10.7f}'

    if getattr(mol, 'oriented', False):
        print('\n The coordinates above are in the standard orientation of '
              'the point group '+str(mol.sym_frame_grp)+':', flush=True)
        print(' symmetry axes along x, y, z through the origin. '
              'Everything that follows', flush=True)
        print(' (orbitals, gradients, moments, geometries) refers to it. '
              'From the input:', flush=True)
        print('   r(standard) = U (r(input) - s)', flush=True)
        print(fstr.format('s', *mol.orient_shift)+'   (Bohr)', flush=True)
        for i in range(3):
            print(fstr.format('U' if i == 0 else '', *mol.orient_rot[i]),
                  flush=True)
        if mol.orient_dev > 1.e-8:
            print(' The geometry was made exactly symmetric: largest change '
                  'of a coordinate {:.2e} Bohr'.format(mol.orient_dev),
                  flush=True)

    M = getattr(mol, 'grid_axes', None)
    if M is not None and np.abs(np.asarray(M) - np.eye(3)).max() > 0.:
        print('\n The quadrature grids are laid out along the symmetry axes '
              'of the molecule', flush=True)
        print(' (the energy does not depend on the orientation of the '
              'input):', flush=True)
        for i in range(3):
            print(fstr.format('M' if i == 0 else '', *np.asarray(M)[i]),
                  flush=True)

    return

def print_hamiltonian(hamiltonian):
    """prints the name of the Hamiltonian"""

    print('\n\n Hamiltonian Information', flush=True)
    print(' -----------------------', flush=True)

    # Hamiltonian name + deltaE_sel
    try:
        info = ' Hamiltonian: ' + hamiltonians.pretty[hamiltonian]
    except:
        info = ' ' + hamiltonian

    # XC functional
    try:
        info += '\n\n Intended for use with: ' \
            + hamiltonians.xc_intended[hamiltonian]
    except:
        pass

    # Citation
    try:
        info += '\n\n Reference: ' + hamiltonians.references[hamiltonian]
    except:
        pass
    
    print(info, flush=True)

    return
