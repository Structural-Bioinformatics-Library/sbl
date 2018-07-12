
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


#command line option parser
from optparse import OptionParser

from Connectivity_inference_data_structures import *
from Connectivity_inference_engine import *
from Connectivity_inference_analysis import *

#generate table in latex format
from table import *


##\sbl_add_package_main_class{Connectivity_inference, SBL::mcibootstrap::Minimum_connectivity_inference_bootstrap,
##                            A class to enrich set of initial consensus contacts by bootstraping procedure.,
##                             \details A class to enrich set of initial consensus contacts by bootstraping procedure.
##  }
class Minimum_connectivity_inference_bootstrap:

    def __init__(self, options):
        
        self.m_options             = options
        
        
    # the spec to be used to create the MILP engine on forbidding certain contacts
    def prepare_mci_spec(self, set_of_forbidden_contacts):
        
        
        # loading default spec from file
        spec = MCI_specification(self.m_options.fname_spec) 
        spec.read_MCI_spec_from_input_file(self.m_options.annotation_type)
        for contact in set_of_forbidden_contacts:
            contact.set_weight(0)
            contact.set_FEP_label('F')
            spec.set_annotated_contact(contact)
        
        return spec
        
    ## steps of recursion:
    ###### - 
    def _recurse(self, forbidden_contacts, consensus_contacts_init, Delta_mci, Consensus_contacts_enriched, forbidden_contacts_set_housekeeping):
        
        print "recursive function call\n"
        for e in Delta_mci:
            Consensus_contacts_enriched.add(e)
                      
            # Shallow copy
            forbidden_set = forbidden_contacts.copy()
            forbidden_set.add(e)
            print "forbidden set: ", forbidden_set
            #print "forbidden set housekeeping: ", forbidden_contacts_set_housekeeping
            ## redundancy check: no need to run MILP for this set of forbidden contacts set since it has been done once earlier
            if forbidden_set in forbidden_contacts_set_housekeeping:
                print "******this forbidden set is already been computed for******\n"
                continue
            else:      ## adding a forbidden_set in housekeeping for future reference
                print "^^^^^computing for this forbidden set of contacts^^^^^\n"
                forbidden_contacts_set_housekeeping.add(frozenset(forbidden_set))
                                    
            print "Delta_mci: ", Delta_mci
            print "switching off contact: ", e
            
            # prepare the appropriate mci_spec with the forbidden_set
            mci_spec_prepared = self.prepare_mci_spec(forbidden_set) # forbidden edge
                        
            # start the mci_engine; if ValueError skip the iteration and go to the next one
            try:
                mci_engine = MCI_MILP_engine(mci_spec_prepared, solver='cplex', alpha=self.m_options.alpha_tradeoff)
            except (ValueError, AssertionError):
                Consensus_contacts_enriched.add(e)
                print "======leaf found: vital contact=====\n"
                print "Consensus contacts enriched: ", Consensus_contacts_enriched
                continue
            
            # return solutions
            try:
                mci_solutions = mci_engine.MCI_MILP(algorithm='flow_all', verbose=False)
            except AssertionError:
                Consensus_contacts_enriched.add(e)
                print "======leaf found: no solutions=====\n"
                print "Consensus contacts enriched: ", Consensus_contacts_enriched
                continue
            
            # fill the required maps to compute consensus solutions
            mci_solutions.fill_contacts_to_counts_map()
            mci_solutions.compute_and_store_solution_scores()
            
            # get consensus contacts
            mci_analysis = MCI_analysis(mci_solutions, mci_spec_prepared, ref_contacts_file=self.m_options.fname_ref_data)
            consensus_contacts_new = mci_analysis.get_output_preproc_obj().get_consensus_solutions_obj().get_union_of_contacts()
            
            # new distint consensus contacts
            Delta_mci_new = consensus_contacts_new.difference(consensus_contacts_init)
            
            print "Delta contacts: ", Delta_mci_new
            print "sizes: Delta, cons_new, cons_init: ", len(Delta_mci_new), len(consensus_contacts_new), len(consensus_contacts_init)
            
            if len(Delta_mci_new) != 0:
                print "%%%%%% distinct consensus contacts found %%%%%%\n"
                
                f_contacts = forbidden_contacts.copy()
                f_contacts.add(e)
                self._recurse(f_contacts, consensus_contacts_init, Delta_mci_new, Consensus_contacts_enriched, forbidden_contacts_set_housekeeping)

            #if block ends
            else:
                print "======leaf found: no new consensus contacts=====\n"
                print "Consensus contacts enriched: ", Consensus_contacts_enriched
        #for block ends
    
    # candidate edges
    def run(self):
        
        # loading default spec from file
        spec = MCI_specification(self.m_options.fname_spec) 
        spec.read_MCI_spec_from_input_file(self.m_options.annotation_type)
        
        print "nb of vertices:  ", len(spec.get_vertices())
        print "nb of oligomers: ", len(spec.get_oligomers())
        
        # Initial set of consensus contacts before enrichment
        mci_engine    = MCI_MILP_engine(spec, solver='cplex', alpha=self.m_options.alpha_tradeoff)
        mci_solutions = mci_engine.MCI_MILP(algorithm='flow_all', verbose=False)
        mci_solutions.fill_contacts_to_counts_map()
        mci_solutions.compute_and_store_solution_scores()
        
        mci_analysis  = MCI_analysis(mci_solutions, spec, ref_contacts_file=self.m_options.fname_ref_data)
        
        consensus_contacts_init = mci_analysis.get_output_preproc_obj().get_consensus_solutions_obj().get_union_of_contacts()
        print "initial cons contacts: ", consensus_contacts_init
        
        ref_set_of_contacts_obj  = MCI_set_of_contacts([])
        ref_contacts_set         = ref_set_of_contacts_obj.get_contacts_from_file(self.m_options.fname_ref_data)
        # Enrichment: initialize the recursion
        Consensus_contacts_enriched         =  consensus_contacts_init.copy() #initialising with the consensus contact
        set_of_contacts_init                 = set()
        set_of_contacts_init.add(MCI_contact('Rrp40', 'Rrp45'))
        set_of_contacts_init.add(MCI_contact('Dis3', 'Rrp43'))
        #set_of_contacts_init.add(MCI_contact('Dis3', 'Rrp42'))
        #set_of_contacts_init.add(MCI_contact('Rrp4', 'Rrp42'))
        for contact in set_of_contacts_init:
           # Consensus_contacts_enriched         =  consensus_contacts_init.copy() #initialising with the consensus contacts
            print "after initialization: size and set ", len(Consensus_contacts_enriched), Consensus_contacts_enriched
            forbidden_contacts                  = set()
            forbidden_contact_sets_housekeeping = set() # sets of forbidden contacts to prevent redundancy
            set_contact = set()
            set_contact.add(MCI_contact(contact[0], contact[1]))
            self._recurse(forbidden_contacts, consensus_contacts_init, set_contact, Consensus_contacts_enriched, forbidden_contact_sets_housekeeping)
            print "results for the contact: ", contact , "\n"
            print "Consensus contacts enriched: ", Consensus_contacts_enriched
            print "Size of enriched set:", len(Consensus_contacts_enriched)
            print "false positives in enriched set: ",  Consensus_contacts_enriched.difference(ref_contacts_set)
            
        #Consensus_contacts_enriched= set([('Dis3', 'Rrp40'), ('Rrp41', 'Rrp42'),('Mtr3', 'Rrp42'), ('Dis3', 'Rrp43'), ('Mtr3', 'Rrp43'), ('Rrp40', 'Rrp43'), ('Dis3', 'Rrp42'), ('Rrp42', 'Rrp43'), ('Rrp40', 'Rrp42'), ('Dis3', 'Rrp41'), ('Rrp41', 'Rrp45'), ('Rrp4', 'Rrp45'), ('Rrp43', 'Rrp46'), ('Rrp4', 'Rrp42'), ('Rrp40', 'Rrp45'), ('Dis3', 'Rrp45'), ('Rrp42', 'Rrp45'), ('Rrp45', 'Rrp46'), ('Rrp4', 'Rrp41'), ('Mtr3', 'Rrp40'), ('Rrp40', 'Rrp46')])
        
        print "\n\nConsensus contacts initial: ", consensus_contacts_init
        print "size of initial set: ", len(consensus_contacts_init)
        print "false positives in initial set: ",  consensus_contacts_init.difference(ref_contacts_set)
        print "\n#################################\n"
        print "Consensus contacts enriched: ", Consensus_contacts_enriched
        print "Size of enriched set:", len(Consensus_contacts_enriched)
        print "false positives in enriched set: ",  Consensus_contacts_enriched.difference(ref_contacts_set)
        
        
#i################################################################################
# Command line options
#i################################################################################

parser = OptionParser()

parser.add_option("-f", "--file",      dest="fname_spec",      default = "", metavar="FILE", help="File containing one specification")

parser.add_option("-t", "--type",      dest="annotation_type",  default = "weights", help="A string parameter which define the type of annotation for contacts, Labels or Weights. Default -- weights")
#parser.add_option("-l", "--ifiles",   dest="fname_spec_list", metavar="FILE", help="Process a list of files")
parser.add_option("-s", "--solutions", dest="fname_solutions", metavar="FILE", help="Solutions computed by a previous run")


parser.add_option("-A", "--alpha",      dest="alpha_tradeoff",  default = "1",help="Alpha value for the optimized criterion; alpha=1 (resp 0.) yields a focus on the number of edges (resp. the sum of weights of the selected edges). Default value=1, i.e. solving the problem only based on the contraints provided by oligomers.")

parser.add_option("-I", "--increment",      dest="delta_alpha",  default = "0.5",help="Increment in alpha value over the interval [0,1]. Default value=0.5, i.e. solving the problems for alpha = 0, 0.5 ,1")

parser.add_option("-N", "--anumber",      dest="nb_alpha",  default = "1",help="Number of equidistant alpha values between [0,1]. If N = 3, it would generate three alpha values -- (0, 0.5, 1). Default value=1, i.e. solving the problems for alpha = 1")

# some action
parser.add_option("-c", action="store_true", dest="compute_solutions", default=False, help="A binary parameter to command computation of solutions from a specification")
parser.add_option("-a", action="store_true", dest="analysis", default=False, help="A binary parameter to command assessment of solutions -- with or without reference contacts")
parser.add_option("-r", "--fref",      dest="fname_ref_data",  default = "no-ref-data", help="Reference contacts")
(options, args) = parser.parse_args()

ctyinf = Minimum_connectivity_inference_bootstrap(options)
ctyinf.run()

print "time lapsed (sec): ", cputime()
