#!sage -python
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


## \sbl_add_program_to_Applications{sbl-mwci.py, Solve minimum weighted connectivity inferece fro native mass spectrometry and related data, Connectivity_inference}

import sys #misc system
import os


#command line option parser
from optparse import OptionParser

from Connectivity_inference_data_structures import *
from Connectivity_inference_engine import *
from Connectivity_inference_analysis import *
from mcibootstrap_iterative import *

#generate table in latex format
from table import *

#from serialize_pickle_xml import *

# Example commands --

# Computation of solutions and analyis without reference contacts
# ./mci.py -f ../../demos/data/toy_example.txt -c -a

# Computation of solutions and analyis with reference contacts
# ./mci.py -f ../../demos/data/toy_example.txt -c -a -r ../../demos/data/toy_example.txt

# Computation of solutions followed by bootstrap procedure
# ./mci.py -f ../../demos/data/toy_example.txt -c -a -b

#i################################################################################
# Example command with alpha values --
#   sage mci.py -f ../../demos/data/yeast-exosome-instances/yeast-exosome-mcci-spec-and-weighted-contacts-without-Csl4.txt -c -a -r ../../demos/data/yeast_exosome_exp_data.txt



class Minimum_connectivity_inference:

    def __init__(self):

        self.m_mci_solutions = MCI_solutions()
        
        self.m_mci_specification = None

##########################################################################################
        
    def __init_MCI_specification__(self, specification_file_name, unweighted): 

        if self.m_mci_specification == None:
            self.m_mci_specification = MCI_specification(specification_file_name)
            self.m_mci_specification.read_MCI_spec_from_input_file(unweighted)
        
    def __get_output_file_prefix__(self, directory, specification_filename, alpha): 

        prefix = os.path.splitext(os.path.basename(specification_filename))[0]
        return os.path.join(directory, "sbl-mwci__f_%s__alpha_%s" %(prefix, alpha))
        
    def get_all_prefix(self, directory, specification_filename, alpha):
        
        return "%s__all" % (self.__get_output_file_prefix__(directory, specification_filename, alpha))
    
    def get_solutions_filename_json(self, directory, specification_filename, alpha): 
        
        return "%s_solutions.json" % (self.get_all_prefix(directory, specification_filename, alpha))
        
    def get_solutions_filename_txt(self, directory, specification_filename, alpha):
        
        return "%s_solutions.txt" % (self.get_all_prefix(directory, specification_filename, alpha))
        
    def get_consensus_prefix(self, directory, specification_filename, alpha):
        
        return "%s__consensus" % (self.__get_output_file_prefix__(directory, specification_filename, alpha))
        
    def get_solutions_consensus_filename_txt(self, directory, specification_filename, alpha):
        
        return "%s_solutions.txt" % (self.get_consensus_prefix(directory, specification_filename, alpha))
        
    def get_bootstrap_prefix(self, directory, specification_filename, alpha):
        
        return "%s__bootstrap" % (self.__get_output_file_prefix__(directory, specification_filename, alpha))
        
    def get_bootstrap_set_of_contacts_filename_txt(self, directory, specification_filename, alpha):
        
        return "%s_set_of_contacts.txt" % (self.get_bootstrap_prefix(directory, specification_filename, alpha))
            
    ## Compute the solutions to a connectivity inference problem.
    ##  An input file is given from the command line and an output file storing
    ##  the solutions is generated in the current folder.
    def compute_solutions(self, directory, specification_filename, unweighted, alpha, solver_name, verbose):

        #Check validity of argumentse
        if not os.path.isfile(specification_filename):
            sys.exit("file containing specifications not found")
            
        if (alpha<0. or alpha>1.):
            sys.exit("alpha must be in the range 0..1, but %.2f was passed\n" % alpha)
         
        
        # Input file read
        if verbose > 0:
            print "---Reading input file---\n"  
        self.__init_MCI_specification__(specification_filename, unweighted)
        if verbose > 0:
            print "--- #vertices:  ", len(self.m_mci_specification.get_vertices())
            print "--- #oligomers: ", len(self.m_mci_specification.get_oligomers()), "\n"
        
        m_mci_engine = MCI_MILP_engine(self.m_mci_specification, solver=solver_name, alpha=alpha, verbose = verbose)

        # return solutions
        if verbose > 0:
            print "--Computing solutions---\n"
        self.m_mci_solutions = m_mci_engine.MCI_MILP(algorithm='flow_all', verbose=0)
        if verbose > 1:
            print "**** Solutions computed for alpha=%s\n"%alpha
        
        # print output in a file
        self.m_mci_solutions.pretty_print_solutions(specification_filename, out_filename=self.get_solutions_filename_txt(directory, specification_filename, alpha), algorithm='MILP Flow', verbose=verbose)
        self.m_mci_solutions.store_solutions_to_file_as_dict(self.get_solutions_filename_json(directory, specification_filename, alpha))
        
        if verbose > 0:
            print "--- #solutions: %s\n" % len(self.m_mci_solutions)
        if verbose > 1:
            print "Union of contacts in solutions -- %s: %s\n"%(len(self.m_mci_solutions.get_union_of_contacts()),self.m_mci_solutions.get_union_of_contacts())

        #print self.m_mci_solutions.get_top_scoring_contacts()
        #print self.m_mci_solutions.get_top_scoring_consensus_contacts()
        #print self.m_mci_solutions.get_top_scoring_contacts().symmetric_difference(self.m_mci_solutions.get_top_scoring_consensus_contacts())
    
    ## Solutions for the connectivity inference problem are analysed.
    ## Analysis includes computation of scored of solutions, consensus solutions, contact counts etc.
    ## Bootstrapping procedure can also be activated by -b option
    def analyze_solutions(self, directory, specification_filename, unweighted, alpha, bootstrap, solver_name, verbose, solutions_filename):
        
        # we need to grab the solutions, from the engine of the file
        self.__init_MCI_specification__(specification_filename, unweighted)
        
        # check that |solutions|>0:
        if len(self.m_mci_solutions) == 0 and solutions_filename != None:
            self.m_mci_solutions.load_dict_of_solutions_from_file(solutions_filename)
            
        assert(len(self.m_mci_solutions) != 0)
        
        # appending the contact count map for a solution set
        self.m_mci_solutions.fill_contacts_to_counts_map()
        
        # filling class attributes of each solution
        # their score and false positive count
        self.m_mci_solutions.compute_and_store_solution_scores()
        self.m_mci_solutions.compute_and_store_false_positive_counts(specification_filename)

        # dumping contact stats for all solutions
        m_mci_analysis = MCI_analysis(self.m_mci_solutions, self.m_mci_specification, specification_filename)
        m_mci_analysis.plot_and_dump_contact_stats(self.m_mci_solutions, self.get_all_prefix(directory, specification_filename, alpha), verbose)
        
        # Computing and printing in a file the consensus solutions
        if verbose > 0:
            print "---Computing the consensus solutions---\n"
        m_mci_analysis.get_output_preproc_obj().get_consensus_solutions_obj().pretty_print_solutions(out_filename=self.get_solutions_consensus_filename_txt(directory, specification_filename, alpha), algorithm='MILP Flow', verbose=verbose)

        if verbose > 0:
            print "--- #consensus solutions: %s\n" %len(m_mci_analysis.get_output_preproc_obj().get_consensus_solutions_obj())
        consensus_contacts_union_init = m_mci_analysis.get_output_preproc_obj().get_consensus_solutions_obj().get_union_of_contacts()
        if verbose > 1:
            print "Union of contacts in consensus solutions -- %s: %s\n"%(len(consensus_contacts_union_init), consensus_contacts_union_init)
        
        # dumping contact stats for consensus solutions
        m_mci_analysis.plot_and_dump_contact_stats(m_mci_analysis.get_output_preproc_obj().get_consensus_solutions_obj(), self.get_consensus_prefix(directory, specification_filename, alpha), verbose)
        
        
        if bootstrap:
            if verbose > 0:
                print "---Running bootstrap procedure---\n"
            # output file string for bootstrap
            mci_bootstrap = MCI_bootstrap(specification_filename, self.get_bootstrap_set_of_contacts_filename_txt(directory, specification_filename, alpha), unweighted, alpha)
            
            # Enrichment: initialize the recursion
                        
            # Irreplaceable contacts such as dimers
            irreplaceable_contacts        = mci_bootstrap.get_irreplaceable_contacts(consensus_contacts_union_init, solver_name, verbose)
 
            # pool of forbidden contacts: consensus_contacts - irreplaceable contacts
            forbidden_contacts_pool       = consensus_contacts_union_init.difference(irreplaceable_contacts)
                        
            # calling bootstrap algorithm
            set_of_contacts_bootstrap = mci_bootstrap.bootstrap(forbidden_contacts_pool, consensus_contacts_union_init, solver_name, verbose)
            
            # Assessment of contacts from bootstrap
            ref_contacts = MCI_set_of_contacts([])
            ref_set      = ref_contacts.get_contacts_from_file(specification_filename)
            if len(ref_set) > 0:
                sol = MCI_set_of_contacts(list(set_of_contacts_bootstrap))
                bootstrap_sol = MCI_solutions()
                
                # assuming runtime for solution computation to be zero
                bootstrap_sol.append_solution_tuple( (len(sol),sol,0) )
                bootstrap_sol.fill_contacts_to_counts_map()
                m_mci_analysis.plot_and_dump_contact_stats(bootstrap_sol, self.get_bootstrap_prefix(directory, specification_filename, alpha), verbose)

                
#i################################################################################
# Command line options
#i################################################################################

parser = OptionParser()

#computation and analysis
parser.add_option("-f", "--file-specification", dest="specification_filename", default = None, metavar="FILE", help="Input specification file path.")
parser.add_option("-s", "--solutions-file", dest="solutions_filename", metavar="FILE", help="Solutions computed by a previous run.")
parser.add_option("-c", "--compute-solutions", dest="compute_solutions", action="store_true", help="Run the computation of solutions from the given input specification file.")
parser.add_option("-a", "--analysis", dest="analysis", action="store_true", help="Run assessment of solutions from the input specification file name (if no computation, solutions file name is deduced from specification file name).")
parser.add_option("-b", action="store_true", dest="bootstrap", default=False, help="Run the bootstraping procedure if analysis were required.")

#parameters
parser.add_option("-u", "--unweighted", dest="unweighted", action="store_true",  default = False, help="Ignore the weights.")
parser.add_option("-A", "--alpha",      dest="alpha_tradeoff",  type="float", default = "1",help="Alpha value for the optimized criterion; alpha=1 (resp 0.) yields a focus on the number of edges (resp. the sum of weights of the selected edges). Default value=1, i.e. solving the problem only based on the contraints provided by oligomers.")
parser.add_option("-S", "--solver",      dest="solver_name",  default = "glpk", help="Solver to use for Mixed Integer Linear Programming in Sage. Default -- glpk")
parser.add_option("-v", "--verbose",      dest="verbose",  default=1, type="int", help="Verbose mode: 0 for nothing, 1 for steps, 2 for complete. Default -- 1")
parser.add_option("-d", "--directory",      dest="directory",  default='.', type="str", help="Output directory. Default -- \".\"")

#parser.add_option("-l", "--ifiles",   dest="fname_spec_list", metavar="FILE", help="Process a list of files")

#parser.add_option("-I", "--increment",      dest="delta_alpha",  default = "0.5",help="Increment in alpha value over the interval [0,1]. Default value=0.5, i.e. solving the problems for alpha = 0, 0.5 ,1")

#parser.add_option("-N", "--anumber",      dest="nb_alpha",  default = "1",help="Number of equidistant alpha values between [0,1]. If N = 3, it would generate three alpha values -- (0, 0.5, 1). Default value=1, i.e. solving the problems for alpha = 1")



(options, args) = parser.parse_args()



#run the calculations and analysis
engine = Minimum_connectivity_inference()
solutions_file = None

if not options.specification_filename:
    sys.exit("You have to provide a specification file name")
    
if options.compute_solutions:
    engine.compute_solutions(options.directory, options.specification_filename, options.unweighted, options.alpha_tradeoff, options.solver_name, options.verbose)

if options.analysis:
    engine.analyze_solutions(options.directory, options.specification_filename, options.unweighted, options.alpha_tradeoff, options.bootstrap, options.solver_name, options.verbose, options.solutions_filename)

if options.verbose > 0:
    print "time elapsed (sec): ", cputime()

#-c <filename> run the computation of the solutions
#-a "current" run the analysis over the computed the solutions
#-a <filename> run the analysis over an already computed set of solutions
#-b bootstrap analysis


'''
Comments:

# Regarding Generation of an instances (UF, FU, UU, FF)
1. The dimers in the oligomer list should be exempted. Check if they are part of the solutions by default.
2. Algo:
-- A reference set, R is known
-- For each max size of the oligomer, make a set of possible contacts, Es, where Es is the contact set for the size s
-- Now, complete TP = Es \cap R
-- complete FP = Es \ R
-- complete FN = R \ Es

For instance, max oligomer of size 7:
|Es| = 29
|R|  = 23
TP = |Es \cap R| <= 23
FP = |Es \ R|    >= 6

'''
