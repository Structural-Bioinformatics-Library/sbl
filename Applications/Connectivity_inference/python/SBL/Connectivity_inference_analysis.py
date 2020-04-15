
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

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser

# Computing statistics
import numpy

# Dictionary of lists
from collections import defaultdict

# To use 'set' Data structure
from sets import Set

# To import data structures
import Connectivity_inference_data_structures
from Connectivity_inference_data_structures import *

# Plotting
# Matplotlib: http://www.packtpub.com/article/plotting-data-sage
import matplotlib.pyplot as plt

# Also download gnuplotpy-\<version\>.spkg from http://sagemath.org/packages/optional/ and install.
#from sage.interfaces.gnuplot import Gnuplot


##\sbl_add_package_main_class{Connectivity_inference, SBL::Connectivity_inference_analysis::MCI_output_preprocessing,
##  A class to preprocess the output of a connectivity inference problem.,
##  
##  This class generates required dictionaries\, lists from the MCI_solutions object instance required for statistics and plotting.
##
##  For example\, in order to plot solution scores vs. number of solutions having those scores\, one makes the following dictionary -- \n
##  {key=solution_scores\, value=nb_solutions}
##  }
class MCI_output_preprocessing:
    
    def __init__(self, mci_solutions):
        
        self.m_solutions   = mci_solutions
        
        # map storing scores and nb of solutions having this score
        self.__solution_scores_to_nb_solutions_map                  = dict()
                
        # an object instance for experimentally validated contacts
        self.__solution_scores_to_list_of_false_positive_counts_map =  defaultdict(list)
        
        # Consensus solutions: highest scoring solutions
        self.__consensus_solutions = list()  # list of triplets --(cost, Set_of_contacts, time to compute that solution)
        
    
    def fill_up_the_maps_to_analyze_solution_set(self):
        self.fill_solution_scores_to_nb_solutions_map()
        # more maps could be included

    ## Filling up the map having identical scores mapped to number of solutions
    def fill_solution_scores_to_nb_solutions_map(self):
        for solution in self.m_solutions.get_set_of_solutions():
            solution_score = self.m_solutions.get_solution_score(solution)
            
            if self.__solution_scores_to_nb_solutions_map.has_key(solution_score):
                self.__solution_scores_to_nb_solutions_map[solution_score] += 1
            else: 
                self.__solution_scores_to_nb_solutions_map[solution_score] = 1
         
        assert(sum(self.__solution_scores_to_nb_solutions_map.values())==len(self.m_solutions))
        
    def fill_solution_scores_to_list_of_false_positive_counts_map(self):
            
        fpc = solution.get_false_positive_count()
            
            #creating score_fpc map; solution_score mapped to fpc tuple
            #self.solution_scores_to_list_of_false_positive_counts_map[solution_score].append(fpc)
        self.appending_false_positive_count_for_the_computed_solution_score(solution_score, fpc)

    def get_solution_scores_to_nb_solutions_map(self):
        return self.__solution_scores_to_nb_solutions_map

    def get_nb_solutions_for_the_solution_score_from_the_map(self, soln_score):
        return self.__solution_scores_to_nb_solutions_map[soln_score]
        
    def get_length_of_solution_scores_nb_solutions_map(self):
        return len(self.__solution_scores_to_nb_solutions_map)
         
    ## Return MCI_solutions object instance for consensus solutions
    def get_consensus_solutions_obj(self):
        
        consensus_solutions = MCI_solutions()
        
        # reversing the map with decreasing score
        sorted_identical_scores_nb_solution_map = sorted( self.__solution_scores_to_nb_solutions_map.items(), key=lambda x: x[0], reverse= True)
        assert(len(sorted_identical_scores_nb_solution_map) == self.get_length_of_solution_scores_nb_solutions_map()) 
        
        # The solutions with the highest score are sought
        for solution in self.m_solutions.get_set_of_solutions():
            if self.m_solutions.get_solution_score(solution) == sorted_identical_scores_nb_solution_map[0][0]:
                cost = self.m_solutions.get_cost_and_runtime_pair_for_a_solution(solution)[0]
                runtime = self.m_solutions.get_cost_and_runtime_pair_for_a_solution(solution)[1]
                consensus_solutions.append_solution_tuple( (cost, solution, runtime) )
            else: continue
                
        consensus_solutions.fill_contacts_to_counts_map()
        return consensus_solutions
      
        
# This class performs analysis and plots statistics\.  Gnuplot is used for
# plotting\.  Here is an example to set the preamble of any gnuplot plot:
# setting the labels (x-axis\, y-axis)\, the tics (x and y)\, and name of the
# output file

# opts='[gnuplot_preamble, "set xtics (\'\(b\,c\)\' 1, \'\(a,d\)\' 2,
# \'\(a,b\)\' 3, \'\(a,c\)\' 4)"],[gnuplot_term, ps],[gnuplot_out_file, "%s"],
# [style,points], [xlabel, "Contacts"], [ylabel,"%s"]'%(of_name, y_label)'

# Plot using the previous preamble: 
# maxima.plot_list(zeta_ptsx, zeta_ptsy,opts)

# References:
# -- Gnuplot section on the webpage -http://www.sagemath.org/doc/constructions/plotting.html
# -- http://maxima.sourceforge.net/docs/manual/en/maxima_12.html#SEC66}
# }

##\sbl_add_package_main_class{Connectivity_inference, SBL::Connectivity_inference_analysis::MCI_analysis,
##  A class to analyze the solutions of a connectivity inference problem.,
##
## This class performs analysis and plots statistics.  Gnuplot is used for
## plotting.
##
## To use Gnuplot with SAGE \, download gnuplotpy-\<version\>.spkg from http://sagemath.org/packages/optional/ and install\.
##
## Here is an example to set the preamble of any gnuplot plot:
## setting the labels (x-axis\, y-axis)\, the tics (x and y)\, and name of the
## output file \n
## opts='[gnuplot_preamble\, "set xtics 1"]\,[gnuplot_term\, ps]\,[gnuplot_out_file\, "%s"]\,[style\,points]\,[xlabel\, "Contacts"]\,[ylabel\,"Counts"]'%(of_name)
##
## Plot using the previous preamble: \n
## maxima.plot_list(xlist\, ylist\,opts)
## }
class MCI_analysis:
    
    def __init__(self, mci_solutions, mci_spec, specification_filename):
        
        self.m_solutions   = mci_solutions  
        self.m_mci_spec    = mci_spec 
        self.m_ref_contacts = MCI_set_of_contacts([])     
        self.ref_set = self.m_ref_contacts.get_contacts_from_file(specification_filename)
    
        # dictionaries storing preprocessed output for analysis
        self.__mci_output_preproc = MCI_output_preprocessing(self.m_solutions)
          
        self.__mci_output_preproc.fill_up_the_maps_to_analyze_solution_set()
    

    def get_output_preproc_obj(self):
        return self.__mci_output_preproc 

        
    ## Returns a list of contact signed scores in the order of decreasing contact score (by magnitude)
    ## For instance, L = [100, -75, 50] ;sign is ignored while rearranging
    def get_the_list_with_signed_scores(self, ref_contacts, sorted_contacts_counts_map):
        L_contacts_indices       = list()
        L_contacts_signed_scores = list()
        
        if(len(ref_contacts) != 0):
            for i in range(len(sorted_contacts_counts_map)):
                
                if sorted_contacts_counts_map[i][0] in ref_contacts:
                    L_contacts_indices.append(i+1)
                    L_contacts_signed_scores.append(sorted_contacts_counts_map[i][1])
                    
                else:
                    L_contacts_indices.append(i+1)
                    neg_y_value = -1*sorted_contacts_counts_map[i][1]
                    L_contacts_signed_scores.append(neg_y_value)
                    
        else:
            
            for i in range(len(sorted_contacts_counts_map)):   
                L_contacts_indices.append(i+1)
                L_contacts_signed_scores.append(sorted_contacts_counts_map[i][1])
        
        return L_contacts_signed_scores

  

    ## Plots Contact scores (barchart) with contacts placed on x-axis 
    ## If reference contacts are known, Score is replaced by a signed score when positive score signifies a true contact and negative score signifies a false contact (w.r.t to the reference contacts)
    def plot_contacts_counts(self, fstring_prefix, sorted_contacts_counts_map, list_contacts_signed_scores, verbose):
        
        # Contacts index list
        L_x = list()
        for i in range(len(list_contacts_signed_scores)):  L_x.append(i+1)
        
        of_name = re.sub(MCI_regex.re_ifend, "", fstring_prefix)
        of_name += "_contact_distribution.eps"
                        
        if len(self.ref_set) == 0:
            y_label = "Score"
        else:
            y_label = "Signed Score"
        
        # plt object
        fig = plt.figure()
        
        # axes labels
        plt.ylabel(y_label)
        plt.xlabel('Contacts')
        
        # Making a list of contacts in the proper format to be passed for xticks
        L_contacts = []
        for i in range(0, len(sorted_contacts_counts_map)):
            contact = '(%s,%s)'%(sorted_contacts_counts_map[i][0][0],sorted_contacts_counts_map[i][0][1])
            L_contacts.append(contact)
        
        # putting xticks    
        plt.xticks(rotation=90)
        axes = fig.gca()
        axes.set_xticks(L_x)
        axes.set_xticklabels(L_contacts)
        
        # scaling x and y ranges
        #plt.ylim([1.25*min(list_contacts_signed_scores),1.25*max(list_contacts_signed_scores)])
        #plt.xlim([0,1.25*max(L_x)])
        
        # Plotting
        plt.bar(L_x, list_contacts_signed_scores, width=0.2, align='center', color='yellow', ecolor='yellow')
        #plt.bar(L_x, list_contacts_signed_scores, width=0.2, align='center', color='yellow', ecolor='black')
        plt.axhline(y=0,linewidth=0.1,color='c')
        plt.savefig(of_name,bbox_inches='tight',dpi=100)
        plt.close()

        if verbose > 1:
            print "**** plot generated: %s" %of_name
        
        
    def plot_solution_score_nb_solutions(self, fstring_prefix, verbose):
        
        # v_max = max(self.__solution_scores_to_nb_solutions_map.values())
        # Ylimit = int(v_max)*1.1
        # g('set yrange [0:%s]'%Ylimit)
        
        
        of_name = re.sub(MCI_regex.re_ifend, "", fstring_prefix)
        of_name += "_solution_score_vs_nb_solutions.eps"
        opts='[gnuplot_term, ps],[gnuplot_out_file, "%s"], [style,points], [xlabel, "Solution score"], [ylabel,"\#Solutions"]'%(of_name)        
        # plot
        maxima.plot_list((self.__mci_output_preproc.get_solution_scores_to_nb_solutions_map()).keys(), (self.__mci_output_preproc.get_solution_scores_to_nb_solutions_map()).values(), opts)
        if verbose > 1:
            print "plot generated: %s" %of_name

    
    def compute_precision_of_solution_set(self, set_of_solutions, set_of_ref_contacts, verbose):
        L_intersection = [] 
        L_fpc          = []
        
        for solution in set_of_solutions:
            soln_size = 0; fpc = 0; common = 0
            soln_size = len(solution)                   # MILP solution size
            fpc       = solution.get_false_positive_count()
            true_positive_count = soln_size - fpc
            L_intersection.append(true_positive_count)
            L_fpc.append(fpc)
        
        L_intersection.sort()
        min_common = min(L_intersection)
        max_common = max(L_intersection)
        med_common = numpy.median(L_intersection)
        
        if verbose > 1:
            print "\n\n########## statistics for C_MILP \\cap C_exp "
            print "size of MILP set -- ", soln_size 
            print "min:median:max -- ", min_common, " : ", med_common, " : ", max_common
    
        return (min_common, med_common, max_common)
        
    #i################################################################################
    # Input parameters: any two sets, setA and setB
    # Aim: find A/B, A \\cap B, B/A
    #i################################################################################

    def get_symmetric_difference_size_triplet_for_two_sets(self, setA, setB):
        
        A_minus_B = setA.difference(setB)
        A_cap_B   = setA.intersection(setB)
        B_minus_A = setB.difference(setA)
        
        symm_diff_str = "("+ str(len(A_minus_B))+"," + str(len(A_cap_B))+ "," + str(len(B_minus_A))+ ")"
        #print "(", len(A_minus_B), ",", len(A_cap_B), ",", len(B_minus_A), ")"
        #sym_diff_set = setA.symmetric_difference(setB)
        #print "length of symm set: ", len(sym_diff_set)
                                                                                    
        return (len(A_minus_B), len(A_cap_B), len(B_minus_A))
                
    
    ## Takes a map and return number of false, true and missed contacts and the normalized coverage score
    def get_coverage_score_tuple(self, protein_neighbor_detection_triple_map):
        
        FP_count = TP_count = FN_count =0
        for triple in protein_neighbor_detection_triple_map.itervalues():
            FP_count += triple[0]
            TP_count += triple[1]
            FN_count += triple[2]
        
        #for loop ends
        coverage_score = (TP_count - (FP_count + FN_count))/((TP_count + FN_count)*1.0)
        
        return (0.5*FP_count, 0.5*TP_count, 0.5*FN_count, round(coverage_score,2))
     
    
    ## This function computes the stats for a set of solutions - either union of solutions or consensus solutions
    ## A function that returns sensitivity, specificity and coverage of solutions w.r.t to the reference contacts
    ## ref contacts
    ## positives, P = ref \\cap possible_contacts
    ## missed, M = ref \ P
    ## negatives, N = possible_contacts \ P
    ## for each solution:
        ###### 
        ###### tp = ref \\cap solution_contacts
        ###### fp = solution_contacts \ tp
    ## for loop ends
        
    ## TP = union of all tps; FN  = P - TP
    ## FP = union of all fps; TN  = N - FP
    
    ## sensitivity = TP/P
    ## specificity = TN/N = (N-FP)/N
    ## coverage    = (TP - (FP+FN))/((TP+FN)*1.0)
    def compute_and_get_contacts_stats(self, set_of_solutions, ofname, verbose):
        
        TP        = set() # true positives in the solutions 
        FP        = set() # false positives in the solutions
        missed    = set() # missed contacts from the reference contacts
                
        # total positive contacts -> TP + FN
        positives = self.ref_set.intersection(self.m_mci_spec.get_pool_of_contacts_explored())
        # total negative contacts -> FP + TN
        negatives = self.m_mci_spec.get_pool_of_contacts_explored().difference(positives)
        missed    = self.ref_set.difference(positives)
        L_TP_count = []
        for solution in set_of_solutions:
            tp_set = self.ref_set.intersection(set(solution.get_contacts()))
            fp_set = set(solution.get_contacts()).difference(tp_set)
            TP.update(tp_set)
            FP.update(fp_set)
            L_TP_count.append(len(tp_set))
        #for loop ends
        
        FN = positives.difference(TP)
        TN = negatives.difference(FP)
        
        sensitivity = len(TP)/(len(positives)*1.0)
        
        if len(negatives) != 0:
            specificity = len(TN)/(len(negatives)*1.0)
        else:
            specificity = -1

        coverage_score = (len(TP) - (len(FP) + len(FN)))/(len(self.ref_set)*1.0)
        
        # printing assessment of contacts in a file
        f = open(ofname, 'w')
        f.write("#### Contacts Assessment ####\n\n")
        output_string =  "FP, TP, FN: %s, %s, %s"%(len(FP), len(TP), len(FN))
        output_string += "\n\nSensitivity, Specificity, Coverage Score: %s, %s, %s"%(round(sensitivity,2), round(specificity,2), round(coverage_score,2))
        f.write(output_string)        
        f.close()
        if verbose > 1:
            print "**** file generated: %s"%ofname
        
        #return (round(sensitivity,2), round(specificity,2), round(coverage_score,2))
        return (len(FP), len(TP), len(FN), round(coverage_score,2))
    
    ## separate solution is given to be able to plot contact counts separately for all solutions, consensus solutions and post-bootstrap solutions
    def plot_and_dump_contact_stats(self,mci_solution_object, fout_prefix, verbose):
        
        #reverse sorting the contact frequency map w.r.t. contact counts,
        #returns a tuple sorted by contact counts
        sorted_contacts_counts_map = sorted(mci_solution_object.get_contacts_to_counts_map().items(), key=lambda x: x[1], reverse=True)
        L_contacts_signed_scores = self.get_the_list_with_signed_scores(self.ref_set, sorted_contacts_counts_map)
        self.plot_contacts_counts(fout_prefix, sorted_contacts_counts_map, L_contacts_signed_scores, verbose)
        
        # dump stats only if reference contacts are available
        if len(self.ref_set) > 0:
            # Assessment for all solutions
            fout_name = "%s_assessment.txt"%fout_prefix
            self.compute_and_get_contacts_stats(mci_solution_object.get_set_of_solutions(),fout_name, verbose)
            
