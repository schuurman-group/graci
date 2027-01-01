"""
module that determines what types of calculations run
and in what order
"""
import sys as sys
import os as os
import graci.utils.basis as basis
import graci.utils.rydano as rydano
import graci.core.params as params
import graci.core.libs as libs
import graci.core.ao2mo as ao2mo
import graci.io.output as output
import graci.io.chkpt as chkpt

import numpy as np

class Driver:
    def __init__(self):
        """constructor for Driver object. Not sure what parameters
           will be needed to be passed to the driver at the moment"""
        self.label = 'default'

    def run(self, calc_array, save_to_chkpt=True):
        """Determine how to run the calculation given the array
           of postscf objects in the array argument"""

        # the first step is to match geometries to molecule sections
        mol_objs    = []
        scf_objs    = []
        ci_objs     = []
        postci_objs = []
        si_objs     = []
        opt_objs    = []
        freq_objs   = []
        param_objs  = []

        for obj in calc_array:

            # identify the geometries in the run_list
            if type(obj).__name__ == 'Molecule':
                mol_objs.append(obj)
            elif type(obj).__name__ == 'Scf':
                scf_objs.append(obj)
            elif type(obj).__name__ in params.ci_objs:
                ci_objs.append(obj)
            elif type(obj).__name__ in params.postci_objs:
                postci_objs.append(obj)
            elif type(obj).__name__ in params.si_objs:
                si_objs.append(obj)
            elif type(obj).__name__ in params.opt_objs:
                opt_objs.append(obj)
            elif type(obj).__name__ in params.freq_objs:
                freq_objs.append(obj)
            elif type(obj).__name__ == 'Parameterize':
                param_objs.append(obj)
       
        # Sanity check that sections of the same type have 
        # distinct label identifiers
        #-----------------------------------------------------
        self.check_labels(mol_objs)
        self.check_labels(scf_objs)
        self.check_labels(ci_objs)
        self.check_labels(postci_objs)
        self.check_labels(si_objs)
        self.check_labels(opt_objs)
        self.check_labels(freq_objs)
        
        # Load required libraries
        #-----------------------------------------------------
        # for now, assume postscf will require the bitci and
        # overlap libraries
        if len(ci_objs) or len(param_objs) > 0:
            libs.lib_load('bitci')
            libs.lib_load('overlap')
            
        if len(si_objs) or len(postci_objs) or len(param_objs) > 0:
            libs.lib_load('bitsi')
            libs.lib_load('bitwf')

        if any(type(obj).__name__ == 'Mrsftddft' for obj in ci_objs):
            libs.lib_load('mrsf')
            # the derivative-integral kernels of the MRSF gradients
            libs.lib_load('scf')

        # native SCF backend (the default)
        if any(str(getattr(obj, 'backend', 'pyscf')).lower() == 'native'
               for obj in scf_objs):
            libs.lib_load('scf')

        # molecular quadrature grids (libgrid) of every DFT calculation
        if any(str(getattr(obj, 'xc', 'hf')).lower() != 'hf' for obj in scf_objs):
            libs.lib_load('grid')

        # Generate PySCF objects 
        # ----------------------------------------------------
        # generate the pyscf GTO Mole objects
        for mol_obj in mol_objs:
            mol_obj.run()
            if save_to_chkpt:
                chkpt.write(mol_obj)

        # print output file header
        output.print_header(calc_array)

        # Molecule Sections
        # ----------------------------------------------------
        #
        for mol_obj in mol_objs:
            # if we need to perform run-time basis set modifications
            if mol_obj.add_rydberg is not None:
                mol_obj = self.modify_basis(calc_array, mol_obj)

        # Geometry optimisations
        # -----------------------------------------------------
        # resolve the method section of each optimisation and let it
        # request what the run at the input geometry has to provide
        opt_methods = []
        for opt_obj in opt_objs:
            if getattr(opt_obj, 'method_section', 'ci') == 'scf':
                # the optimised method is an $scf section itself
                method = self.get_opt_method(opt_obj, scf_objs)
                scf_obj = method
            else:
                method = self.get_opt_method(opt_obj, ci_objs)
                scf_obj = self.match_sections(method.scf_label, 'label',
                                              scf_objs, match_all=False)
            if scf_obj is None:
                sys.exit('$'+type(opt_obj).__name__.lower()+': no $scf section '
                         'for the method section '+str(method.label))
            mol_obj = self.match_sections(scf_obj.mol_label, 'label',
                                          mol_objs, match_all=False)
            if mol_obj is None:
                sys.exit('$'+type(opt_obj).__name__.lower()+': no $molecule '
                         'section for the $scf section '+str(scf_obj.label))
            opt_obj.prepare(method, scf_obj, mol_obj)
            opt_methods.append(method)

        # Harmonic frequencies
        # -----------------------------------------------------
        # the $scf section of each, or the optimisation at whose final
        # geometry they are computed; the request for the Hessian
        freq_methods = []
        for freq_obj in freq_objs:
            scf_obj, opt_obj = self.get_freq_method(freq_obj, scf_objs,
                                                    opt_objs, opt_methods)
            mol_obj = self.match_sections(scf_obj.mol_label, 'label',
                                          mol_objs, match_all=False)
            if mol_obj is None and not scf_obj.restart:
                sys.exit('$frequencies: no $molecule section for the $scf '
                         'section '+str(scf_obj.label))
            freq_obj.prepare(scf_obj, None if mol_obj is None else
                             len(mol_obj.asym), optimised=opt_obj is not None)
            freq_methods.append((str(scf_obj.label), opt_obj))

        # SCF Sections 
        # -----------------------------------------------------
        # match scf objects to molecule objects
        scf_done = {}
        for scf_obj in scf_objs:

            # if restarting, load KS orbitals from chkpt, but
            # still do AO -> MO transformation (via call to
            # scf_obj.load())
            if scf_obj.restart:
                # this should be changed: we should only set
                # scf_obj to the object read from the chkpt file
                # after we've confirmed they're the same..
                scf_load = chkpt.read('Scf.' + scf_obj.label, 
                                      build_subobj = True,
                                      make_mol = True)
                
                if scf_load is None:
                    sys.exit('Cannot restart Scf, section = Scf.' + 
                              str(scf_obj.label) + 
                             ' not found in chkpt file = ' + 
                              str(output.file_names['chkpt_file']))

                # evidence that this is imperfect:
                scf_load.restart = True
                # call load to ensure AO -> MO transformation is run
                # and that orbitals are printed, etc.
                scf_load.load()

                # overwrite the original scf object in scf_objs
                # with the 'filled in' object
                # (required in case this scf object is going to be
                # used as the guess for another)
                #scf_objs[scf_objs.index(scf_obj)] = scf_load.copy()
                scf_obj = scf_load.copy()

            # else assign molecule object and call run() routine
            else:

                # grab the corresponding molecule section
                mol_obj = self.match_sections(scf_obj.mol_label,'label',
                                              mol_objs, match_all=False) 

                # if we can't match a mol object, exit
                if mol_obj is None:
                    ostr = '\nCannot find molecule object for Scf ' + \
                    str(scf_obj.label) + ': Exiting...'
                    output.print_message(ostr)
                    sys.exit(1)

                # guess SCF object
                scf_guess = self.match_sections(scf_obj.guess_label, 
                                                'label', scf_objs, 
                                                 match_all=False)

                # run the SCF calculation
                scf_ener = scf_obj.run(mol_obj, scf_guess)
                if scf_ener is None:
                    ostr = scf_obj.label+': SCF did not converge'
                    output.print_message(ostr)
                    sys.exit(1)
                
                # write scf object to checkpoint file
                if save_to_chkpt:
                    chkpt.write(scf_obj)

            # the object with the results (a restarted one is not the
            # object of the input)
            scf_done[str(scf_obj.label)] = scf_obj

            # CI Sections 
            #-----------------------------------------------------
            # run all the post-scf routines that map to the current
            # scf object.
            # if there is a single scf object, ignore labels
            ci_calcs = self.match_sections(scf_obj.label, 
                                          'scf_label', ci_objs, 
                                           match_all=True)
            eri_mo   = ao2mo.Ao2mo()
            
            for ci_calc in ci_calcs:

                if ci_calc is None:
                    continue

                # perform AO -> MO integral transformation; MRSF-TDDFT
                # objects take the tensor from memory and do not need
                # bitci reloaded with it
                needs_bitci = type(ci_calc).__name__ != 'Mrsftddft'
                if eri_mo.emo_cut is None or \
                        eri_mo.emo_cut < ci_calc.mo_cutoff or \
                          eri_mo.precision_2e != ci_calc.precision:
                    eri_mo.emo_cut = ci_calc.mo_cutoff
                    eri_mo.run(scf_obj, ci_calc.precision,
                               load_bitci=needs_bitci,
                               keep_mem=(0.0 if needs_bitci else
                                         float(getattr(ci_calc, 'mem_budget', 0.0))))
                elif needs_bitci and not eri_mo.bitci_loaded:
                    eri_mo.load_bitci(scf_obj)

                # update ci object with results of ao2mo
                #ci_calc.update_eri(eri_mo = eri_mo)

                # guess CI object
                ci_guess = self.match_sections(ci_calc.guess_label, 
                                               'label', ci_objs, 
                                                match_all=False)
               
                ci_calc.run(scf_obj, ci_guess, mo_ints = eri_mo)
                chkpt.write(ci_calc)

        # All SCF + CI objects are created and run() called before 
        # PostCI and subsequently SI objects are run()

        # PostCI Sections 
        # -- these can take ci_objects as arguments
        # ----------------------------------------------------
        for postci_obj in postci_objs:
            obj_list = self.get_postscf_objs(postci_obj, ci_objs)

            postci_obj.run(obj_list)
            if save_to_chkpt:
                chkpt.write(postci_obj)

        # State Interaction sections
        # -- these can take ci_objects or postci_objects as arguments
        #    ...but expect exactly two arguments: a bra object and
        #    a ket object
        #------------------------------------------------------------
        for si_obj in si_objs:            
            [bra, ket] = self.get_postscf_objs(si_obj, 
                                               ci_objs + postci_objs)
            si_obj.run(bra, ket)
            if save_to_chkpt:
                chkpt.write(si_obj)

        # Geometry optimisations
        # -- these start from the method objects at the input geometry
        #    (the step-0 runs above) and work on copies of them
        #------------------------------------------------------------
        for opt_obj, method in zip(opt_objs, opt_methods):
            opt_obj.run(method)
            if save_to_chkpt:
                # the final-geometry objects first: links to objects are
                # only written when absent from the checkpoint
                for obj in opt_obj.result_objs():
                    chkpt.write(obj)
                chkpt.write(opt_obj)

        # Harmonic frequencies
        # -- of $scf sections and at the final geometries of the
        #    optimisations
        #------------------------------------------------------------
        for freq_obj, (scf_label, opt_obj) in zip(freq_objs, freq_methods):
            if opt_obj is None:
                method = scf_done[scf_label]
            elif opt_obj.converged:
                method = opt_obj.final_method
            else:
                output.print_message('$frequencies '+str(freq_obj.label)+
                                     ': skipped, the optimisation '+
                                     str(opt_obj.label)+' did not converge')
                continue
            freq_obj.run(method, optimised=opt_obj is not None)
            if save_to_chkpt:
                # the Scf object of an $scf section is there already
                if opt_obj is not None:
                    for obj in freq_obj.result_objs():
                        chkpt.write(obj)
                chkpt.write(freq_obj)

        # Hamiltonian Parameterization
        # -- this is a special case for now
        #-------------------------------------------------------------
        for param_obj in param_objs:
            param_obj.run()

        return
 
    #
    def match_sections(self, label, sec_lbl, sec_lst, match_all=False):
        """Match the sections in sec_lst that have the variable 
           sec_lbl equal to label. If lst is True, return all
           cases that match, else, just return the first match

        Arguments:
           label:   the string label to match
           sec_lbl: the variable name that is being comared to label
           sec_lst: list of candidate objects
           match_all: If False, return first true match, if true, 
                    return all matches

        Returns:
           match:   list (if lst==True) of matches, else, just
                    the matching object
        """

        sec_lbls = [getattr(sec_lst[i], sec_lbl) 
                            for i in range(len(sec_lst))]
        secs     = []

        for i in range(len(sec_lst)):
            if label == sec_lbls[i]:
                secs.append(sec_lst[i])

        # If multiple sections match and match_all is false, this
        # likely constitutes a labelling problem, and we're going
        # to exit the program, rather than just give a warning
        if not match_all and len(secs) > 1:
            output.print_message('Multiple objects matched to label=' +
                    str(label)+': '+str([sec.label for sec in secs]))
            sys.exit(1)

        # if we still don't have any matches, return None 
        if len(secs) == 0:
            secs = [None]

        if match_all:
            return secs
        else:
            return secs[0]

    #
    def get_opt_method(self, opt_obj, objs):
        """the section named by method_label of an optimisation section
        among the candidate sections objs (None: the only one of the
        input)"""

        name = '$'+type(opt_obj).__name__.lower()
        kind = '$scf' if getattr(opt_obj, 'method_section', 'ci') == 'scf' \
            else 'method'
        if opt_obj.method_label is None:
            if len(objs) == 0:
                sys.exit(name+': no '+kind+' section in the input')
            if len(objs) != 1:
                sys.exit(name+': several '+kind+' sections in the input; '
                         'name one with method_label')
            return objs[0]
        method = self.match_sections(opt_obj.method_label, 'label',
                                     objs, match_all=False)
        if method is None:
            sys.exit(name+': method_label = '+str(opt_obj.method_label)+
                     ' does not name a'+('n ' if kind == '$scf' else ' ')+
                     kind+' section'+
                     (getattr(opt_obj, 'method_hint', '') if kind == '$scf' else ''))
        return method

    #
    def get_freq_method(self, freq_obj, scf_objs, opt_objs, opt_methods):
        """the $scf section of a $frequencies section and, if method_label
        names the final geometry of a $geomopt section (<scf label>_
        <geomopt label>), that section (else None)"""

        geom = [(str(method.label)+'_'+str(opt.label), method, opt)
                for opt, method in zip(opt_objs, opt_methods)
                if type(method).__name__ == 'Scf']
        names = [str(scf.label) for scf in scf_objs] + [g[0] for g in geom]
        label = freq_obj.method_label
        for opt, method in zip(opt_objs, opt_methods):
            if type(method).__name__ != 'Scf' and label is not None and \
               label in [str(s)+'_'+str(opt.label) for s in
                         (method.label, method.scf_label)]:
                sys.exit('\n $frequencies '+str(freq_obj.label)+': method_label = '+
                         str(label)+' is a geometry of excited states ($'+
                         type(opt).__name__.lower()+' '+str(opt.label)+'); there are '
                         'frequencies for the ground state of $scf sections only\n')
        if label is None and len(names) == 1:
            label = names[0]
        if names.count(label) != 1:
            sys.exit('\n $frequencies '+str(freq_obj.label)+': '+
                     ('name the $scf section or the optimised geometry with '
                      'method_label' if label is None else 'method_label = '+
                      str(label)+(' is ambiguous' if label in names else
                                  ' not found'))+' (available: '+
                     (', '.join(names) if names else 'no $scf section')+')\n')
        for name, method, opt in geom:
            if name == label:
                return method, opt
        return self.match_sections(label, 'label', scf_objs,
                                   match_all=False), None

    # 
    def check_labels(self, obj_lst):
        """Check that each label in object list is unique

        Arguments:
          obj_list: list of objects, each possessing 'label' variable

        Returns:
          None
        """

        if len(obj_lst) == 0:
            return 

        lbls = [obj.label for obj in obj_lst]
        uniq = list(set(lbls))

        if len(uniq) != len(lbls):
            c_name = type(obj_lst[0]).__name__
            ostr = '\nSection type: '+str(c_name) + '\n' + \
                   'Section labels: '+str(lbls) + '\n' + \
                   '--> Sections of the same type require unique labels'
            output.print_message(ostr)
            sys.exit(1)

        return

    #
    def modify_basis(self, calc_array, mol_obj):
        """
        modify the atomic basis set at run-time if need be
        """
 
        # right now this is just to add Rydberg functions
        if mol_obj.add_rydberg is not None:

            # if this is a valid contraction, construct a default
            # rydano object
            ncon = basis.str_to_contract(mol_obj.add_rydberg)
            if ncon is not None:
                ryd_basis = rydano.Rydano()
                ryd_basis.label = 'auto-generated with defaults'
                ryd_basis.contract = mol_obj.add_rydberg
                ryd_basis.run(mol_obj)

            # else, load the rydano object defined in input file
            else:
                ryd_basis = None
                for obj in calc_array:
                    if (type(obj).__name__.lower()  == 'rydano' and
                              obj.label == mol_obj.add_rydberg):
                        ryd_basis = obj
                        break
                if ryd_basis is None:
                    print('Molecule.rydano = ' +
                           str(mol_obj.add_rydberg) + ' not found.')
                    sys.exit(1)
                ryd_basis.run(mol_obj)

        return mol_obj


    #
    def get_postscf_objs(self, run_obj, avail_objs):
        """scan the run_obj to determine which postscf objects
           it requires in order to execute, and return them
           as a list
        """

        if type(run_obj).__name__ in params.postci_objs:
            lbls = list(run_obj.couple_groups)
        elif type(run_obj).__name__ in params.si_objs:
            if hasattr(run_obj, 'final_label'):
                lbls = [run_obj.final_label, run_obj.init_label]
            elif hasattr(run_obj, 'bra_label'):
                lbls = [run_obj.bra_label, run_obj.ket_label]
            else:
                print('Cannot find init/ket, final/bra states in '+
                      'state interaction object: '+str(run_obj.label))
                sys.exit(1)
        else:
            print('Cannot construct argument list for run() '+
                  ' method for object: '+str(run_obj.label))
            sys.exit(1)

        arg_list = [None]*len(lbls)

        # objects stored as bra/ket
        for chk_obj in avail_objs:
            indxs = [i for i, x in enumerate(lbls) if x==chk_obj.label]
            for indx in indxs:
                arg_list[indx] = chk_obj

        # if user labels are  not set (i.e. None) and there's 
        # only one postscf object, set label to that object
        indxs = [i for i, j in enumerate(lbls) if j == None]
        if len(avail_objs) == 1:
            for indx in indxs:
                arg_list[indx] = avail_objs[0]

        # we are agressive with exit calls. If there is a problem
        # with the requested coupling of sections, exit here
        if None in arg_list:
            output.print_message(type(run_obj).__name__+
                    ' section, label='+str(run_obj.label)+
                    ' is missing an interaction object. '+
                    ' Please check input')
            sys.exit(1)

        return arg_list

