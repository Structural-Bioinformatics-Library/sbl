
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

#from serialize_pickle_xml import *

# Example command --
#  ./mci.py -f ../../demos/data/toy_example.txt -c -a -r ../../demos/data/toy_example.txt

#i################################################################################
# Example command with alpha values --
#   sage mci.py -f ../../demos/data/yeast-exosome-instances/yeast-exosome-mcci-spec-and-weighted-contacts-without-Csl4-higher-weights.txt -c -a -r ../../demos/data/yeast_exosome_exp_data.txt -N 3




##\sbl_add_package_main_class{Connectivity_inference, SBL::mciboot::Minimum_connectivity_inference,
##  A class to perform compute the solutions of a connectivity inference problem
##  and the analysis of the solutions returned.,
##  A class to perform compute the solutions of a connectivity inference problem
##  and the analysis of the solutions returned.
##  }
class Minimum_connectivity_inference:
    
    def __init__(self, options):
        
        self.m_options             = options


    # the spec to be used to create the MILP-W engine
    def prepare_mci_spec(self, G_mci, Delta_mci, verbose):

       
        # G_mci.pretty_print("Set of possible contacts")
        # Delta_mci.pretty_print("Consensus edges to be challenged")

        # 0. load default spec from file
        # todo
        #spec = MCI_specification("toto")
        spec = MCI_specification(self.m_options.fname_spec) 
        spec.read_MCI_spec_from_input_file(self.m_options.annotation_type)
        print "nb of vertices:  ", len(m_mci_specification.get_vertices())
        print "nb of oligomers: ", len(m_mci_specification.get_oligomers())
                                        

        # we first create a set of annotated contacts
        annotated_contacts = MCI_set_of_contacts([])
        
        # 1. assign 1/2 to all edges from G
        for c in G_mci.get_contacts():
            # labeled_contact  = MCI_contact(protein1, protein2, label=label)
            c.set_weight(0.6)
            annotated_contacts.__add__(c)

        if verbose:
            annotated_contacts.pretty_print("Annotated contacts for MWCI")
        
        # 2. iterate on the consensus edges
        for e in Delta_mci.get_contacts():
            loc_mci = annotated_contacts
            e.set_FEP_label('F')
            loc_mci.__add__(e)
            if verbose:
                loc_mci.pretty_print("Next MWCI problem")
            sys.exit()

        # todo: edit the spec

    # nb __init__() of MCI_MILP_engine proceeeds in 2 steps:
    # 1. all edges are collected
    # 2. edges are edited: forbidden ones removed, see line:
    # If edge labels or edge weights are provided
    # for contact in self.mci_spec.get_annotated_contacts():
    def _recurse(self, G_mci, Delta_mci):
        
        print
        
            
    # candidate edges are those form  self.__graph
    def run(self):
        
        pool_mci = MCI_set_of_contacts([])
        pool_mci.__add__( MCI_contact(1, 2) )
        pool_mci.__add__( MCI_contact(1, 3) )
        pool_mci.__add__( MCI_contact(1, 4) )
        pool_mci.__add__( MCI_contact(2, 3) )
        pool_mci.__add__( MCI_contact(2, 4) )
        pool_mci.__add__( MCI_contact(3, 4) )
        
        delta_mci = MCI_set_of_contacts([])
        delta_mci.__add__( MCI_contact(1, 2) )
        delta_mci.__add__( MCI_contact(1, 3) )
        
        # inelegant: convert list to set
        pool_set  = set( pool_mci.get_contacts() )
        delta_set = set( delta_mci.get_contacts() )
        
        # take set difference, convert to list, build set of contacts
        G_set = pool_set - delta_set
        print G_set
        print list(G_set)

        G_mci = MCI_set_of_contacts( list(G_set) )
        #sys.exit(G_set)
        
        # c'est parti!
        self._recurse(G_mci, delta_mci)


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

ctyinf = Minimum_connectivity_inference(options)
ctyinf.run()
print "time lapsed (sec): ", cputime()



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
