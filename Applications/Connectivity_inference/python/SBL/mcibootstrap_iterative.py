
# -*- coding: utf-8 -*-
"""
Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
All rights reserved.

This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
to use this file for non-commercial research purposes only.
This file remains at your institution and is not published, distributed, 
or otherwise transferred or made available to other than institution employees
and students involved in research under your supervision.

NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).

This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
and fitness for a particular purpose are disclaimed.

You should have received a copy of the license along with SBL (see LICENSE.txt). 
If not, see <http://sbl.inria.fr/license>

Author(s)     : Deepesh Agarwal <ag.deepesh@gmail.com> 
                Coudert David <David.Coudert@inria.fr>
                Molle-caillouet Christelle <Christelle.Molle-Caillouet@inria.fr>
                Frederic Cazals <Frederic.Cazals@inria.fr>
              
"""


import sys #misc system
import os
import itertools as it


#command line option parser
from optparse import OptionParser

from Connectivity_inference_data_structures import *
from Connectivity_inference_engine import *
from Connectivity_inference_analysis import *

#generate table in latex format
from table import *



##\sbl_add_package_main_class{Connectivity_inference, SBL::mcibootstrap_iterative::MCI_bootstrap,
##  A class to enrich set of initial consensus contacts by bootstraping procedure.,
##  A class to enrich set of initial consensus contacts by bootstraping procedure.
##  }
class MCI_bootstrap:

    def __init__(self, specification_filename, fout_string, annotation_type, alpha):
        
        self.m_fout                   = fout_string
        self.m_specification_filename = specification_filename
        self.m_annotation_type        = annotation_type
        self.m_alpha                  = alpha
        
    # the spec to be used to create the MILP engine on forbidding certain contacts
    def prepare_mci_spec(self, set_of_forbidden_contacts):
                
        # loading default spec from file
        spec = MCI_specification(self.m_specification_filename) 
        spec.read_MCI_spec_from_input_file(self.m_annotation_type)
        for contact in set_of_forbidden_contacts:
            contact.set_FEP_label('F')
            spec.set_annotated_contact(contact)
                        
        return spec
        
    ## Return set of irreplaceable contacts
    ## Irreplaceable contacts -- their absence is irreplaceable, such as those dimers and trimers (sometimes)
    def get_irreplaceable_contacts(self, consensus_contacts, solver_name, verbose):
        if verbose > 0:
            print "--- -- computing irreplaceable contacts\n"
        irreplaceable_contacts = set()
        
        for contact in consensus_contacts:
            forbidden_set = set()
            forbidden_set.add(MCI_contact(contact[0], contact[1]))
            mci_spec_fcontact = self.prepare_mci_spec(forbidden_set)
                        
            # ValueError implies insufficient left pool of contacts, i.e. contact forbidden is indispensable
            try:
                mci_engine = MCI_MILP_engine(mci_spec_fcontact, solver=solver_name, alpha=self.m_alpha)
            except ValueError or AssertionError:
                irreplaceable_contacts.add(contact)
        
        return irreplaceable_contacts

     
        
    ## Returns all set of forbidden contacts upto length l
    ## length l implies that 'l' contacts are forbidden at a time
    def get_forbidden_sets_of_length(self, l, cons_set_init):
        L = list(it.combinations(list(cons_set_init),l))
        return set(L)
    

    ##steps:
    # for 1 to len(Cons_init):
    # fill forbidden_sets(l)
    # for each forbidden set:
    # find consensus_solution and take union
    # print stats for length 1 to l_max
    def bootstrap(self, f_set_pool, cons_set_init, solver_name, verbose):
        if verbose > 0:
            print "--- -- running bootstrap algorithm\n"
        #opening an output file to write in bootstraping results
        try:
            fout = open(self.m_fout, 'w')
        except:
            raise ValueError('Unexpected error when opening file '+self.m_fout)
        
        Consensus_contacts_enriched_cumulative = cons_set_init.copy()
        
        # dumping into the file
        init_cc_string = "Initial set of consensus contacts: %s\n"%Consensus_contacts_enriched_cumulative
        init_cc_string += "Size of the initial set: %s\n" %(len(Consensus_contacts_enriched_cumulative))
        fout.write(init_cc_string)

        for l in xrange(1,len(f_set_pool)+1): # all sets of forbidden contacts
        #for l in xrange(1,2): # forbidden contacts : upto one at a time
            
            if verbose > 1:
                print "\n**** Iteration index: %s" %l
                print "Number of contacts forbidden at a time: %s\n"%l
            output_string = '\n###Number of contacts forbidden at a time: %s\n'%(l)
            
            # Generating all possible sets of l-tuples of contacts to be forbidden
            fsets_l = self.get_forbidden_sets_of_length(l,f_set_pool)
            
            #Consensus_contacts_enriched_l = cons_set_init.copy()
            Consensus_contacts_enriched_l = set()
            
            # finding consensus contacts on forbidding contacts from each l-tuple and then find union of consensus contacts
            for fset in fsets_l:
                mci_spec_fcontacts = self.prepare_mci_spec(fset)
                
                try:
                    alpha = float( self.m_alpha )
                    mci_engine = MCI_MILP_engine(mci_spec_fcontacts, solver=solver_name, alpha=alpha)
                    
                    try:
                        mci_solutions = mci_engine.MCI_MILP(algorithm='flow_all', verbose=0)
                        # fill the required maps to compute consensus solutions
                        mci_solutions.fill_contacts_to_counts_map()
                        mci_solutions.compute_and_store_solution_scores()
                        
                        # get consensus contacts
                        mci_analysis = MCI_analysis(mci_solutions, mci_spec_fcontacts, self.m_specification_filename)
                        consensus_contacts_latest = mci_analysis.get_output_preproc_obj().get_consensus_solutions_obj().get_union_of_contacts()
                        Consensus_contacts_enriched_l.update(consensus_contacts_latest)
                        Consensus_contacts_enriched_cumulative.update(consensus_contacts_latest)
                    except AssertionError:
                        err_msg = "Solution assertion error: MCI_MILP failed to find a valid solution."
                        if verbose > 1:
                            print err_msg
                        output_string += err_msg + "\n"
                except ValueError:
                    err_msg = "ValueError: cannot initialize MCI_MILP engine from available contacts."
                    if verbose > 1:
                        print err_msg
                    output_string += err_msg + "\n"
                    continue
                    
            fout.write(output_string)
            
            # for block ends
            ref_contacts = MCI_set_of_contacts([])
            ref_set      = ref_contacts.get_contacts_from_file(self.m_specification_filename)
            if len(ref_set) > 0:
                fp_Consensus_contacts_enriched_l = Consensus_contacts_enriched_l.difference(ref_set)
                fp_Consensus_contacts_enriched_cumulative = Consensus_contacts_enriched_cumulative.difference(ref_set)

            loop_string = 'Consensus contacts enriched: %s\n'%(Consensus_contacts_enriched_l)
            if verbose > 1:
                print 'Consensus contacts enriched -- %s: %s'%(len(Consensus_contacts_enriched_l), Consensus_contacts_enriched_l)
            
            loop_string += 'Size of enriched set: %s\n' %(len(Consensus_contacts_enriched_l))
                        
            if len(ref_set) > 0:
                loop_string += 'False positives: %s\n' %(fp_Consensus_contacts_enriched_l)
                if verbose > 1:
                    print 'False positives: %s: %s' %(len((fp_Consensus_contacts_enriched_l)),(fp_Consensus_contacts_enriched_l))

            loop_string += '\n####stats for cumulative enriched set with number of forbidden contacts upto: %s\n' %(l)
            if verbose > 1:
                print '####stats for cumulative enriched set with number of forbidden contacts upto: %s' %(l)
            
            loop_string += 'Consensus contacts enriched cumulative: %s\n'%(Consensus_contacts_enriched_cumulative)
            if verbose > 1:
                print 'Consensus contacts enriched cumulative -- %s: %s'%(len(Consensus_contacts_enriched_cumulative), Consensus_contacts_enriched_cumulative)
            
            loop_string += 'Size of enriched set cumulative: %s\n' %(len(Consensus_contacts_enriched_cumulative))
            if len(ref_set) > 0:
                loop_string += 'False positives: %s\n' %(fp_Consensus_contacts_enriched_cumulative)
                if verbose > 1:
                    print 'False positives: %s: %s' %(len((fp_Consensus_contacts_enriched_cumulative)),(fp_Consensus_contacts_enriched_cumulative))
            fout.write(loop_string)
            
        # for block ends
        
        if verbose > 1:
            print "\n\n Final set of contacts after termination of bootstrap algorithm -- %s: %s"% (len(Consensus_contacts_enriched_cumulative), Consensus_contacts_enriched_cumulative)          
        return Consensus_contacts_enriched_cumulative
        
