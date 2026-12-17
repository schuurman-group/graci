"""Module for performing file operations"""

import sys
import ctypes
import os as os
import numpy as np
from contextlib import contextmanager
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
                        ' = '+str(getattr(calc_obj,kword))+'\n'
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

def print_pbdd_header(label, reference):
    """ print out Pbdd section header"""

    LLEN = 76

    with output_file(file_names['out_file'], 'a+') as outfile:
        title = 'Pbdd, label = '+str(label)+', reference = '+str(reference)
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

def print_pbdd_modes(point_group, freqs, labels, program_labels=None):
    """print the normal modes and their symmetries.

       The point group and the mode symmetries are always printed: Mulliken
       labels depend on the orientation, and these are assigned in the
       reference calculation's frame rather than the frequency program's.
    """

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Normal modes, classified in the point group of '
                      'the reference calculation\n')
        outfile.write(' Point group: '+str(point_group).upper()+'\n\n')

        hdr = '   mode      freq (eV)   symmetry'
        if program_labels is not None:
            hdr += '   as printed by the frequency program'
        outfile.write(hdr+'\n')
        outfile.write(' '+'-'*(len(hdr)+1)+'\n')

        for i in range(len(freqs)):
            line = '   %4d     %10.5f   %-8s' % (i+1, freqs[i], labels[i])
            if program_labels is not None:
                line += '   %s' % (program_labels[i])
            outfile.write(line+'\n')

        outfile.flush()

    return

def print_pbdd_fit(model, data):
    """print the fitted vibronic model's residuals"""

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Vibronic coupling Hamiltonian fitted\n\n')
        outfile.write('   states           %6d\n' % (model.nsta))
        outfile.write('   modes            %6d\n' % (model.nmodes))
        outfile.write('   expansion order  %6d\n' % (model.order))
        outfile.write('   ab initio points %6d\n' % (data.diabpot.shape[2]))
        outfile.write('   rmsd             %12.6e eV\n' % (model.rmsd))
        outfile.flush()

    return

def print_pbdd_generated(written, geom_dir):
    """report the geometries a generate job produced"""

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Displaced geometries written to %s/\n\n'
                      % (geom_dir))
        outfile.write('   file%s points\n' % (' '*26))
        outfile.write(' '+'-'*44+'\n')

        total = 0
        for path, cut in written:
            npts = cut.coords.shape[0]
            total += npts
            outfile.write('   %-30s %5d\n' % (os.path.basename(path), npts))

        outfile.write('\n   %d cut(s), %d geometries in total\n'
                      % (len(written), total))
        outfile.write('\n Run each as a cut job, then collect them with '
                      'gkdc.\n')
        outfile.flush()

    return

def print_pbdd_inherited_ras(label, ras1, ras2, ras3, nhole1, nelec3):
    """note that a chain point took the reference's active space

       Re-deriving it per geometry would have the points of one chain
       describing the same states in different active spaces.
    """

    def ras_str(ras):
        return ' '.join(str(int(n)) for n in ras) if len(ras) > 0 else '-'

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n %s: using the reference active space rather '
                      'than re-running autoras\n' % (label))
        outfile.write('   RAS1   %s\n' % (ras_str(ras1)))
        if len(ras2) > 0:
            outfile.write('   RAS2   %s\n' % (ras_str(ras2)))
        outfile.write('   RAS3   %s\n' % (ras_str(ras3)))
        outfile.write('   nhole1 %d,  nelec3 %d\n' % (nhole1, nelec3))
        outfile.flush()

    return

def print_pbdd_state_syms(irreps, irreplbl, smin):
    """report the state symmetries assigned to a chain

       The chains run in C1, so these come from the reference calculation
       by wave function overlap rather than from the chain itself.
    """

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n State symmetries, mapped from the reference '
                      'calculation by wave function overlap\n')
        outfile.write(' Smallest overlap relied on: %7.5f\n\n' % (smin))
        outfile.write('   state   symmetry\n')
        outfile.write(' '+'-'*20+'\n')
        for i in range(len(irreps)):
            # a negative irrep is a C1 root holding none of the reference
            # states (pbdd.UNSPECIFIED); indexing irreplbl with it would
            # quietly print the last irrep's label
            lbl = irreplbl[irreps[i]] if irreps[i] >= 0 \
                  else 'unspecified'
            outfile.write('   %4d    %s\n' % (i+1, lbl))
        outfile.write('\n')
        outfile.flush()

    return

def print_pbdd_coverage(nroots, nref, coverage, irreplbl, thresh, nnext):
    """report how well one attempt's C1 roots represent the reference
       states

       coverage is a list of (irrep, root, coverage, best C1 root,
       energy deviation) over the reference states
    """

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Coverage of the %d reference states by %d C1 '
                      'roots (threshold %.3f)\n\n' % (nref, nroots, thresh))
        outfile.write('   reference   coverage   C1 root   '
                      'dE (Hartree)\n')
        outfile.write(' '+'-'*48+'\n')
        for irrep, root, cov, j, dev in coverage:
            outfile.write('   %3d %-4s    %7.4f    %5d    %12.2e%s\n'
                          % (root+1, irreplbl[irrep], cov, j+1, dev,
                             '   *' if cov < thresh else ''))
        nmiss = sum(1 for row in coverage if row[2] < thresh)
        if nnext == nroots:
            outfile.write('\n every reference state is represented\n')
        else:
            outfile.write('\n %d reference state(s) not represented; '
                          'retrying with %d C1 roots\n' % (nmiss, nnext))
        outfile.flush()

    return

def print_pbdd_c1_roots(nroots, nref, group, nbuffer, dev, tol,
                        cut_ref, cut_c1):
    """report the C1 root count the coverage search settled on, and
       explain an energy mismatch between the reference states and their
       C1 counterparts

       cut_ref, cut_c1: the highest target reference space energy of the
       symmetric and C1 calculations (Hartree), which set their MRCI
       configuration cutoffs
    """

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n %d C1 roots are required to produce the '
                      'requested %d roots in %s symmetry at q0\n'
                      % (nroots, nref, str(group)))
        outfile.write(' (C1 buffer roots: %d, the reference\'s total)\n'
                      % (nbuffer))
        if nroots > nref:
            outfile.write(' Every chain carries %d states, %d of them '
                          'outside the requested set.\n'
                          ' Cut inputs need nstates = [%d] and '
                          'nbuffer = [%d] in their CI section.\n'
                          % (nroots, nroots - nref, nroots, nbuffer))
        if dev > tol:
            outfile.write(
                '\n WARNING: every requested state is present in the C1 '
                'calculation, but at least one\n'
                ' differs from its C1 counterpart by %.2e Hartree '
                '(tolerance %.1e).\n'
                ' The likely cause is the MRCI configuration cutoff, '
                'which DFT/MRCI sets from the\n'
                ' highest target root of the reference space:\n'
                '   %s reference: %.6f Hartree\n'
                '   C1 q0       : %.6f Hartree  (%+.2e)\n'
                ' The symmetric calculation takes the lowest roots of '
                'each irrep, the C1 one the\n'
                ' lowest roots overall. Unless the per-irrep nstates '
                'together make up a contiguous\n'
                ' set of the lowest states, the two target different '
                'reference spaces, their\n'
                ' configuration spaces differ, and so do their '
                'energies. The chains are consistent\n'
                ' with the C1 calculation; if the reference energies '
                'matter, choose nstates per\n'
                ' irrep so that the requested states are the lowest '
                'ones overall.\n'
                % (dev, tol, str(group), cut_ref, cut_c1,
                   cut_c1 - cut_ref))
        outfile.flush()

    return

def print_pbdd_refcheck(stem, dev, tol):
    """report how closely point 0 of a chain reproduces the reference

       The two sit at the same geometry but the reference runs with
       symmetry and the chain in C1, so their reference spaces are
       selected differently and exact agreement is not expected.
    """

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('   %-10s point   0   reproduces the reference '
                      'states to %9.2e Hartree (tolerance %7.1e)\n'
                      % (stem, dev, tol))
        outfile.flush()

    return

def print_pbdd_step(stem, ipoint, sdiag, ssvd, sdet, note=None):
    """report the wave function overlap diagnostics for one step of a chain

       The ADT is built as S^-1 (S S^T)^1/2, which yields a well-formed
       matrix from a badly conditioned overlap, so a chain that has lost
       track of its states does not otherwise announce itself.

       No judgement is rendered here: the numbers are recorded and the
       thresholds applied when the harvest is evaluated. A log line is not
       a workable way to report anything across thousands of cut jobs.
    """

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('   %-10s point %3d   min|S_ii| = %7.5f'
                      '   min svd = %7.5f   <s> = %7.5f%s\n'
                      % (stem, ipoint, sdiag, ssvd, sdet,
                         '' if not note else '   [' + str(note) + ']'))
        outfile.flush()

    return

def print_pbdd_diagnostics(diagnostics, refcheck, warn, ener_tol,
                           nstates=None):
    """evaluate the recorded chain diagnostics and report what is suspect

       This is the collect-time judgement: the chains themselves only
       record. A small min|S_ii| is not reported, since adiabatic states
       routinely exchange between neighbouring geometries and that is what
       the diabatisation absorbs; only the permutation-invariant measures
       indicate that the state space itself was not preserved.
    """

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Chain diagnostics\n\n')

        suspect = []
        for stem in sorted(diagnostics.keys()):
            health = diagnostics[stem]
            for ipt in range(health.shape[0]):
                ssvd, sdet = health[ipt, 1], health[ipt, 2]
                if np.isnan(ssvd):
                    continue

                # |det S| is the product of nstates singular values, so
                # comparing it to the same threshold as the smallest one
                # is a category error: at 23 states even a uniform 0.98
                # overlap gives |det S| = 0.63 and would be flagged.
                # Its nstates-th root is the geometric mean singular
                # value, which is on the same footing as min svd and
                # does not move with how many states were asked for.
                gmean = sdet      # already a geometric mean

                if warn is not None and (ssvd < warn or gmean < warn):
                    suspect.append((stem, ipt, ssvd, gmean))

        finite = [d[~np.isnan(d[:, 1])] for d in diagnostics.values()
                  if d.size]
        if finite:
            allh = np.concatenate(finite, axis=0)
            outfile.write('   chains                  %6d\n'
                          % (len(diagnostics)))
            outfile.write('   steps evaluated         %6d\n'
                          % (allh.shape[0]))
            outfile.write('   smallest singular value %10.6f\n'
                          % (allh[:, 1].min()))
            outfile.write('   smallest <s> (geom mean) %9.6f\n'
                          % (allh[:, 2].min()))

        if refcheck:
            worst = max(refcheck.values())
            outfile.write('   worst point-0 deviation %10.3e Hartree '
                          '(tolerance %7.1e)\n' % (worst, ener_tol))

        if warn is None:
            outfile.write('\n   no overlap threshold set; nothing '
                          'evaluated\n')
        elif not suspect:
            outfile.write('\n   no step fell below the threshold of '
                          '%7.5f\n' % (warn))
        else:
            outfile.write('\n   %d step(s) below the threshold of %7.5f '
                          '-- the state space was not preserved:\n'
                          % (len(suspect), warn))
            for stem, ipt, ssvd, gmean in suspect:
                outfile.write('     %-10s point %3d   min svd = %7.5f'
                              '   <s> = %7.5f\n'
                              % (stem, ipt, ssvd, gmean))

        outfile.flush()

    return

def print_pbdd_summary(diabpot):
    """print a summary of the harvested diabatic potentials"""

    with output_file(file_names['out_file'], 'a+') as outfile:
        outfile.write('\n Diabatic potentials harvested\n\n')
        outfile.write('   chain          states   geometries\n')
        outfile.write(' '+'-'*40+'\n')

        for stem in sorted(diabpot.keys()):
            shape = diabpot[stem].shape
            outfile.write('   %-14s %4d   %8d\n'
                          % (stem, shape[0], shape[2]))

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
