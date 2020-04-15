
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
import os
import re  #regular expressions 
from copy import copy
import itertools as it

#from sortedcontainers import SortedSet
#from blist import sortedset
from sage.all import *
from sage.graphs.spanning_tree import kruskal
#from sage.numerical.mip import MixedIntegerLinearProgram, MIPSolverException
#import json
import pdb

from collections import defaultdict
import json

## Cleaning/Trimming the string before use
## Endline characters are removed, double spaces to single spaces, space at the
## beginning of the line are removed
def clean_string(st):

    # We remove the final '\n' character if any
    ch = st.replace('\n','')
    # Replace tab with space
    while ch.find('\t')!=-1:
        ch = ch.replace('\t',' ')
    # Remove double spaces
    while ch.find('  ')!=-1:
        ch = ch.replace('  ',' ')
    # Remove possible space at the end of the line
    if len(ch)>0 and ch[-1]==' ':
        ch = ch[:-1]
    # Remove possible space at the begining of the line
    if len(ch)>0 and ch[0]==' ':
        ch = ch[1:]
    return ch

    
##\sbl_add_package_internal_class{Connectivity_inference, SBL::Connectivity_inference_data_structures::MCI_regex,
##                            A set of static regular expression to parse specification files and results files,
##                            \details 
## Following are examples to be parsed for proteins\, oligomers\, contacts\, solutions \, cost and runtime 
## PROTEIN  --- Rpn7
## OLIGOMER --- Rpn3 Rpn5 Rpn7 Rpn8 Rpn9 Rpn11 Rpn12 Sem1
## CONTACT  --- Rpn7 Sem1
## LABELED CONTACT (FEP) -- Rpn7 Sem1 F
## WEIGHTED CONTACT ([0\,1]) -- Rpn7 Sem1 0.8
## SOLUTION --- Optimal Solution 4 : (Rpn7\,Sem1) (Rpn3\,Rpn5) (Rpn6\,Rpn8)(Rpn7\,Rpn11)
## COST     --- Contacts per optimal solution : 4.0
## RUNTIME  -- Running time in seconds: 0.091
## }
class MCI_regex:
    
    # regex for the input specification file
    re_oligomer = re.compile("((\w+)\s*)+")
    re_pair     = re.compile("\([\w,\s]*\)")
    re_contact  = re.compile("(\w+)\s+(\w+)")
    re_contact_labeled = re.compile("(\w+)\s+(\w+)\s+([FEP])")
    re_contact_weighted = re.compile("(\w+)\s+(\w+)\s+(\d+\.?\d*)") # could detect 0.23 or 1
    #re_protein  = re.compile("([a-zA-Z]+)(\d*)")
    re_protein  = re.compile("\w+")
    #re_ifend    = re.compile("\.\w+")
    re_ifend    = re.compile("\.[^\W\d]+")
    # regex for the output file
    re_runtime  = re.compile("Running time in seconds: (\d+)")
    re_cost     = re.compile("Contacts per optimal solution: (\d+)")
    re_solution = re.compile("Optimal solution \d+\:\s(\(\w+,\w+\)\s*)+")
    
    re_file = re.compile("yeast-exosome_max-oligo-size-(\d+)_(\w+)_instance_(\d+)")

        
##\sbl_add_package_main_class{Connectivity_inference, SBL::Connectivity_inference_data_structures::MCI_Oligomers,
## A class to store a set of oligomers of an assembly.,
## \details A class to store a set of oligomers of an assembly\, using a dictionary.
## }
class MCI_oligomers:
    
    ## \name Constructor
    ## @{
    def __init__(self):
        self.m_oligomers = dict() # Hash table of (index : oligomer)
                
    ## @}
    ## \name Emulating a Container
    ## @{
    
    def __len__(self):
        return len(self.m_oligomers)

    def __getitem__(self, key):
        return self.m_oligomers[key]

    def __setitem__(self, key, value):
        self.m_oligomers[key] = value

    def __iter__(self):
        return iter(self.m_oligomers)
    
    def __contains__(self, item):
        return item in self.m_oligomers
    
    def __copy__(self):
        other = MCI_oligomers()
        for i in self: # to get true copy 
            other[i] = self[i].copy()
        return other
    
    ## @}             
    ## \name Accessors
    ## @{
    
    def get_vertices_from_oligomers(self):
       
        V = set()
        for Oligomer in self.m_oligomers:
            V.update(self.m_oligomers[Oligomer])
        return V
    
    ## @}          

#Old Code unused
"""    
    def get_dict_of_oligomers(self):
        return self.m_oligomers
        
    ## Returns the set of vertices involved in all the oligomers

    ## Returns set of oligomers upto a size
    def get_oligomers_upto_size(self, size):
        oligomers_upto_k = MCI_oligomers()
        index = 0
        for oligomer in self.m_oligomers.itervalues():
            if len(oligomer) <= size: oligomers_upto_k[index] = oligomer
            index += 1
        return oligomers_upto_k
"""

##\sbl_add_package_main_class{Connectivity_inference, SBL::Connectivity_inference_data_structures::MCI_Contact,
## A class to store a contact between two subunits of an assembly.,
## A class to store a contact between two protein subunits using a canonical (lexico) ordering.
## A contact does not have any label or edge until at least it is set
## xfc: add attributes: label and weight + accessors to get these from a MCI_specification
## xfc; c.get_FEP_label() c.get_weight()
## NB: default label is Possible (P)
## NB: default weight is 0.5
## }
class MCI_contact:

    ##Default weight when unspecified.
    default_weight = 0.5

    ## \name Constructor
    ## @{

    def __init__(self, protein1, protein2, label='P', weight=None):

        # create the canonical representation
        if (protein1 < protein2):
            self.__pair = (protein1, protein2)
        else:
            self.__pair = (protein2, protein1)

        self.set_FEP_label(label)
        if weight == None:
            self.set_weight(MCI_contact.default_weight)
        else:
            self.set_weight(weight)
                
    ## @}
    ## \name Comparing Contacts
    ## @{

     ## The following less comparator uses the canonical form
    def __lt__(self, other):
        if(self.__pair[0] < other.__pair[0]):
            return True
        elif(self.__pair[0] == other.__pair[0]):
            return self.__pair[1] < other.__pair[1]
        else: return False
        
    ## The following Equal comparator uses the canonical form
    def __eq__(self, other):
        return self.__pair==other
     
    def __ne__(self, other):
        return not (self.__pair==other)
                
    ## @}
    ## \name Print
    ## @{
   
    def __repr__(self):
        return "(%s, %s)" % (self.__pair[0], self.__pair[1])
        
    def __str__(self):
        return "(%s, %s)" % (self.__pair[0], self.__pair[1])

    ##Print the contact with its label and its weight.
    def pretty_print(self):
        str = "[%s %s; %s; %s]" % (self.__pair[0], self.__pair[1], self.__label, self.__weight)
        print("Contact: %s" % str)
                
    ## @}
    ## \name Other Builtin Methods
    ## @{
    
    def __getitem__(self,index):
        return self.__pair[index]

    def __len__(self):
        return len(self.__pair)
    
    def __hash__(self):
        return hash(self.get_pair())
                
    ## @}
    ## \name Accessors / Modifiers
    ## @{

    def set_FEP_label(self, l):
        if l in ['F', 'E', 'P']:
            self.__label = l
        else:
            raise ValueError("Labels must be 'F', 'E', or 'P'.")

    def set_weight(self, w):
        if (w>=0) and (w<=1):
            self.__weight = w
        else:
            raise ValueError("Weights must be in [0..1]: %.2f" % w)
    
    def get_pair(self):
        return self.__pair
    
    def get_weight(self):
        return self.__weight
    
    def get_FEP_label(self):
        return self.__label
    
    ## @}

##\sbl_add_package_main_class{Connectivity_inference, SBL::Connectivity_inference_data_structures::MCI_specification,
##  A class to specify the input of a connectivity inference problem.,
## 
## This class specifies the input of a connectivity inference problem\, as a set of vertices and oligomers.
## The oligomers are object instance of the class MCI_oligomers. 
## xfc: make the labels and weights available from this class
##  }
class MCI_specification:
    

    ## \name Constructor
    ## @{
    
    def __init__(self,fname):
        
        self.filename = fname

        # names for individual subunits represented as vertices of the graph
        self.__vertices = set()

        # MCI_oligomers object
        self.__oligomers = MCI_oligomers()

        # Annotated contacts: if any each contact has a label (F.E.P)
        # or weight in the interval [0,1] 
        self.__annotated_contacts = MCI_set_of_contacts([])
        
    ## @}
    ## \name Loading MCI Specification
    ## @{

    ## Read vertex labels from input file assuming that the labels are given between a
    ## 'BEGIN-TYPES' tag and a 'END-TYPES' tag.
    ##  Example:
    ##  BEGIN-TYPES
    ##  Csn1 Csn2 Csn3 Csn4 Csn5 Csn6 Csn7 Csn8
    ##  END-TYPES
    def __read_vertextypes_from_file__(self, fhandle):
        
        for ch in fhandle:
            if ch.startswith('BEGIN-TYPES'):
                break
        else:
            fhandle.close()
            raise ValueError('No BEGIN-TYPES tag found in file '+self.filename)
        
        for ch in fhandle:
            ch = clean_string(ch) # a line with a oligomer set
            if ch.startswith('END-TYPES'):
                break
            elif ch=='': # if we have an emptyline, we continue
                continue

            # matching the appropriate regex
            rem_vertices = MCI_regex.re_oligomer.match(ch)
            if rem_vertices:
                self.__vertices = set(ch.split())
            
        else:
            fhandle.close()
            raise ValueError('No END-TYPES tag found in file '+self.filename)

    ## Read oligomers from input file assuming that the sets are given between a
    ## 'BEGIN-OLIGOMERS' tag and a 'END-OLIGOMERS' tag.
    ## Example:
    ## BEGIN-OLIGOMERS
    ## Csn1 Csn2 Csn3 Csn4 Csn6 Csn7 Csn8
    ## Csn1 Csn3 Csn4 Csn5 Csn6 Csn7 Csn8
    ##  ...
    ## Csn4 Csn6 Csn7
    ## Csn3 Csn8
    ## END-OLIGOMERS
    def __read_oligomers_from_file__(self, fhandle):    
        
        for ch in fhandle:
            if ch.startswith('BEGIN-OLIGOMERS'):
                break
        else:
            fhandle.close()
            raise ValueError('No BEGIN-OLIGOMERS tag found in file '+self.filename)
        
        #ch = fhandle.next() # because first line contains the number of oligomer sets
        cindex = 0
        for ch in fhandle:
            ch = clean_string(ch) # a line with a oligomer set
            if ch.startswith('END-OLIGOMERS'):
                break
            elif ch=='': # if we have an emptyline, we continue
                continue

            # matching the appropriate regex
            rem_oligomer = MCI_regex.re_oligomer.match(ch)
            if rem_oligomer:
                self.__oligomers[cindex] = set(ch.split())
                cindex += 1
                
        else:
            fhandle.close()
            raise ValueError('No END-OLIGOMERS tag found in file '+self.filename)
    
    ## Read annotated contacts given in the input spec file
    ## Labels: F (Forbidden), E (Enforced), P (Possible, default)
    ## Weights: a floating point number in the interval [0,1], default: 1
    ## Annotated contact havel both label (default, P) and weight (default, 0.5)
    def __read_annotated_contacts_from_file__(self, fhandle, unweighted):
        for line in fhandle:
            line = line.strip()
            
            rem_contact_labeled = MCI_regex.re_contact_labeled.match(line)
            if rem_contact_labeled:
                protein1 = rem_contact_labeled.group(1)
                protein2 = rem_contact_labeled.group(2)
                label    = rem_contact_labeled.group(3)
                
                contact_present=False
                for contact in self.__annotated_contacts:
                    if contact[0]==protein1 and contact[1]==protein2:
                        contact_present=True
                        contact.set_FEP_label(label)
                        break
                if contact_present==False:
                    labeled_contact  = MCI_contact(protein1, protein2, label=label)
                    self.__annotated_contacts.__add__(labeled_contact)
            
            rem_contact_weighted = MCI_regex.re_contact_weighted.match(line)
            if rem_contact_weighted and not unweighted:
                protein1 = rem_contact_weighted.group(1)
                protein2 = rem_contact_weighted.group(2)
                weight   = float(rem_contact_weighted.group(3))
                contact_present=False
                for contact in self.__annotated_contacts:
                    if contact[0]==protein1 and contact[1]==protein2:
                        contact_present=True
                        contact.set_weight(weight)
                        break
                if contact_present==False:
                    weighted_contact  = MCI_contact(protein1, protein2, weight=weight)
                    self.__annotated_contacts.__add__(weighted_contact)
                
        '''
        if annotation_type.lower()=="labels":
            self.__read_annotated_contacts_labels_from_file__(fhandle)
        elif  annotation_type.lower()=="weights":
            self.__read_annotated_contacts_weights_from_file__(fhandle)
        
    def __read_annotated_contacts_labels_from_file__(self, fhandle):
        assert(len(self.__annotated_contacts)==0)
        labels_read = False
        
        for line in fhandle:
            line = line.strip()
            if line.startswith("BEGIN-CONTACTS-LABELS"):
                labels_read = True
                break
        else:
            fhandle.close()
            raise ValueError("No BEGIN-CONTACTS-LABELS tag found in spec file")
        
        for line in fhandle:
            line = line.strip()
            if line.startswith("END-CONTACTS-LABELS"):
                break
            elif line=='': # if we have an emptyline, we continue
                continue   
                
            rem_contact_labeled = MCI_regex.re_contact_labeled.match(line)
            if rem_contact_labeled:
                protein1 = rem_contact_labeled.group(1)
                protein2 = rem_contact_labeled.group(2)
                label    = rem_contact_labeled.group(3)
                labeled_contact  = MCI_contact(protein1, protein2, label=label)
                self.__annotated_contacts.__add__(labeled_contact)
        else:
            fhandle.close()
            raise ValueError("No END-CONTACTS-LABELS tag found in spec file")


    
    def __read_annotated_contacts_weights_from_file__(self, fhandle):
        assert(len(self.__annotated_contacts)==0)
        
        weights_read = False
        for line in fhandle:
            line= line.strip()
            if line.startswith("BEGIN-CONTACTS-WEIGHTS"):
                weights_read = True
                break
        else:
            fhandle.close()
            raise ValueError("No BEGIN-CONTACTS-WEIGHTS tag found in spec file")
            
        for line in fhandle:
            line = line.strip()
            if line.startswith("END-CONTACTS-WEIGHTS"):
                break
            elif line=='':
                continue
                                        
            rem_contact_weighted = MCI_regex.re_contact_weighted.match(line)
            if rem_contact_weighted:
                protein1 = rem_contact_weighted.group(1)
                protein2 = rem_contact_weighted.group(2)
                weight    = rem_contact_weighted.group(3)
                weighted_contact  = MCI_contact(protein1, protein2, weight=float(weight))
                self.__annotated_contacts.__add__(weighted_contact)
        else:
            fhandle.close()
            raise ValueError("No END-CONTACTS-WEIGHTS tag found in spec file")
        
    def set_vertices(self, set_of_vertices):
        self.__vertices = set(set_of_vertices)


    ## Returns a dictionary keyed by vertices associating to each vertex the set of
    ## oligomers it belongs to.
    def get_dict_of_oligomers_per_vertex(self,oligomers):
        
        set_of_oligomers = dict()
        for O in oligomers:
            for u in oligomers[O]:
                if not u in set_of_oligomers:
                    set_of_oligomers[u] = set()
                set_of_oligomers[u].add(O)
        return set_of_oligomers
        '''    
    
    def read_MCI_spec_from_input_file(self, unweighted):
        try:
            net_file = open(self.filename, 'r')
        except:
            raise ValueError('Unable to open file '+self.filename)
               
        self.__read_vertextypes_from_file__(net_file)
        self.__read_oligomers_from_file__(net_file)
        
        # Reads annotated contacts if given in the spec file and store
        # FEP labels or weights
        self.__read_annotated_contacts_from_file__(net_file,unweighted)
        
        # Sanity test -- Vertices from oligomers are same as those given in the file
        symm_diff_set = self.__vertices.symmetric_difference(self.__oligomers.get_vertices_from_oligomers())
        #assert(len(symm_diff_set)==0)

        net_file.close()

    ## @}
    ## \name Accessors / Modifiers
    ## @{
    
    def get_vertices(self):
        return self.__vertices

    ##Returns oligomers, which is object of the class MCI_oligomers
    def get_oligomers(self):
        return self.__oligomers
    
    ##Returns the set of pool of contacts from which algorithm chooses the contacts
    def get_pool_of_contacts_explored(self):
        pool_of_contacts = set()
        
        for oligo in self.__oligomers:
            for e in list(it.combinations(self.__oligomers[oligo],2)):
                pool_of_contacts.add(MCI_contact(e[0], e[1]))
                
        return pool_of_contacts
        
    ##Returns annotated contacts, which is object of the class MCI_set_of_contacts
    def get_annotated_contacts(self):
        return self.__annotated_contacts
        
    ## Set contact label or weight if contact is already present then update weight and/or label else add the contact
    def set_annotated_contact(self, contact):
        contact_present=False
        for c in self.__annotated_contacts:
            if c[0]==contact[0] and c[1]==contact[1]: #contact present
                contact_present=True
                l = contact.get_FEP_label()
                c.set_FEP_label(l)
                w = contact.get_weight()
                c.set_weight(w)
                break
        if contact_present==False:
            self.__annotated_contacts.__add__(contact)
        
    def update_vertices(self, vertices):
        self.__vertices.update(vertices)
        
    def update_oligomers(self, key, oligomer):
        self.__oligomers[key] = set(oligomer)

    ## @}
    
   
##\sbl_add_package_main_class{Connectivity_inference, SBL::Connectivity_inference_data_structures::MCI_set_of_contacts,
##  A class to specify a set of contacts.,
##
##  A class to specify a set of contacts\, either from a solution of a Connectivity inference problem\, 
##  or from a reference set of contacts.\n
##  A set of contacts has a canonical representation which is merely the lexico ordering of
##  its contacts.\n
##  For a set of contacts from a solution\, this class can also store the two more attributes:\n
##  \*\* score of a solution  -- sum over scores of all the contacts in the solution (requires whole solution set)\n
##  \*\* false positive count -- number of contacts in the solution not matching the reference set.
##  }
class MCI_set_of_contacts:

    ## \name Constructor
    ## @{
    
    def __init__(self, list_contacts):
        
        self.__list     = list_contacts
        self.__contacts = self.__list_to_set_of_MCIcontact_instances__(list_contacts) #set(list_contacts)
        
        # score associated with a particular solution
        # score of solution is sum of counts for each contact in the solution
        self.__score   = 0     
        
        # false positive count
        # Nb of contacts not matching with the reference set of contacts 
        self.__false_positive_count = 0
        
        # two components of cost of a solution
        self.__cost_edge_size = 0
        self.__cost_due_to_weights = 0
        
        # Neighbourhood of each protein in the set of contacts
        self.__protein_to_neighbors_map = defaultdict(list)
        
    def __tuple_to_instance__(self, ctuple):
        return MCI_contact(ctuple[0],ctuple[1])
        
    def __list_to_set_of_MCIcontact_instances__(self, clist):
        cset = set()
        for c in clist:
            cset.add(self.__tuple_to_instance__(c))
        
        return cset
                
    ## @}
    ## \name Emulating a Container
    ## @{

    def __iter__(self):
        return iter(self.__contacts)
        
    def __len__(self):
        return len(self.__contacts)
    
    def __contains__(self, item):
        return item in self.__contacts

    def __add__(self, contact):
        self.__contacts.add(contact)

    ## This function enables the object instance to be used as a key
    def __hash__(self):
        return hash(str(self.__contacts))
                
    ## @}
    ## \name Comparing Solutions
    ## @{
        
    def __eq__(self, other):
        return self.__contacts == other.__contacts
                
    ## @}
    ## \name Printing
    ## @{

    # functions for printing the object instance
    def __repr__(self):
        return str(MCI_set_of_contacts(self.__list))

    def __str__(self):
        st = ''
        for c in sorted(self.__contacts):
            st += ' ('+str(c[0])+','+str(c[1])+')'
        return st

    # xfc: fix this one
    def pretty_print_one_sol(self, cost, sol_number=None, trees=True):
        st = ''
        if sol_number is not None:
            st += 'Optimal solution %s : ' %(sol_number) + self.__repr__() + '\n'
        st += 'Contacts per optimal solution : %s' %(self.__len__())  + '\n'
        st += 'Cost of optimal solution : %s' %cost
        return st

    def pretty_print(self, msg):
        print msg
        for c in self.__contacts:
            c.pretty_print()
        
    ## @}
    ## \name Loading Reference Contacts
    ## @{

    ## This function could, for instance,  read reference contacts.
    ## Note that reference contacts are not always at disposal.
    def get_contacts_from_file(self,afile):
        
        if not os.path.isfile(afile):
            sys.exit( "file containing contacts not found")
         
        # Verifying Empty set
        assert(len(self.__contacts)==0)
   
        fe = open(afile)
        parse_line = False
        
        for line in fe:
            line = line.strip()
            if line.startswith("BEGIN-CONTACTS"):
                parse_line = True
            elif line.startswith("END-CONTACTS"):
                parse_line = False
            if parse_line:
                rem_contact = MCI_regex.re_contact.match(line)
                if rem_contact:
                    protein1 = rem_contact.group(1)
                    protein2 = rem_contact.group(2)
                    contact  = MCI_contact(protein1, protein2)
                    self.__contacts.add(contact)
                    
        return self.__contacts
        
    ## @}
    ## \name Accessors / Modifiers
    ## @{
    
    def get_contacts(self):
        return sorted(self.__contacts)
    
    def get_solution_score(self):
        return self.__score

    # Score of a solution
    def store_solution_score(self, score):
        self.__score = score
        
    ## @}
    ## \name False Positive Count
    ## @{
            
    # computing false positive count for a solution
    def __compute_false_positive_count__(self, ref_set):
        
        set_diff = self.__contacts.difference(ref_set)
        self.__false_positive_count = len(set_diff)
        
    def __store_false_positive_count__(self, fpc):
        self.__false_positive_count = fpc

    def get_false_positive_count(self):
        return self.__false_positive_count
        
    ## @}
    ## \name Queries
    ## @{

    ## function that returns true if the solution is valid wrt oligomers
    ## A solution is a pair (cost, list of contacts) or a triple
    ## (cost, list of contacts, time). A solution is valid if for
    ##  each oligomer, the subgraph induced by that oligomer over the
    ##  list of contacts is connected.
    def is_valid_solution(self,oligomers, V=None):
        
        G = Graph()
        if V is None:
            V = oligomers.get_vertices_from_oligomers()
        G.add_vertices(V)
        G.add_edges(self.__contacts)
        if not G.is_connected():
            return False
        for O in oligomers:
            H = G.subgraph(oligomers[O])
            if not H.is_connected():
                return False
        return True
        
    ## @}
    ## \name Cost Management
    ## @{

    def __get_cost_edge_size__(self):
        cost_edge_size =  self.__cost_edge_size(self.__list)
        return cost_edge_size

    def __get_cost_due_to_weights__(self):
        cost_due_to_weights = self.__cost_due_to_weights(self.__list)
        return cost_due_to_weights

    def store_cost_components(self, nb_edges_cost, sum_weights_cost):
        self.__cost_edge_size      = nb_edges_cost
        self.__cost_due_to_weights = sum_weights_cost
        
    ## @}
    ## \name Protein Neighborhood
    ## @{


    def __fill_up_protein_to_neighbors_map__(self):
        for contact in self.__contacts:
            protein1 = contact[0]
            protein2 = contact[1]
            
            self.__protein_to_neighbors_map[protein1].append(protein2)
            self.__protein_to_neighbors_map[protein2].append(protein1)
        #for loop ends  

    def get_protein_to_neighbors_map(self):
        return self.__protein_to_neighbors_map 
        
    ## @}


##\sbl_add_package_main_class{Connectivity_inference, SBL::Connectivity_inference_data_structures::MCI_solutions,
##  A class to store solutions\, each as a triple (cost\, set of contacts\, running time per solution),
## 
##  A class to store solutions\, each as a triple (cost\, set of contacts\, running time per solution).\n
##  In addition this class stores a dictionary attribute which is then used to compute solution score in the class MCI_set_of_contacts. \n
## The value of the dictionary attribute is the contact count which is number of times a contact appears in the whole solution set -- {key=contact\, value=counts}
##  }
class MCI_solutions:

    ## \name Constructor
    ## @{
    
    def __init__(self):
        self.__m_solutions = list() # list of triplets --(cost, Set_of_contacts, time to compute that solution)

        # We use sparse6_string representation of the graph of contacts to speed
        # up some tests.  Since a sparse6_string representation of a graph
        # encodes its edges but assumes vertex labels in [0..N-1], we use a
        # unique mapping from the vertices to [0..N-1]
        self.__set_of_sparse6_string_contacts = set()
        self.__map_vertices_for_sparse6 = dict()

        # Count of each contact in the whole solution set
        # A map that is known once solutions are known
        self.__contacts_to_counts_map  = dict()
        
        # a map storing protein being mapped to its neighbors across all solutions
        self.__protein_to_neighbors_in_union_of_solutions_map  = defaultdict(set)
                
    ## @}
    ## \name Emulating a Container
    ## @{
        
    def __len__(self):
        return len(self.__m_solutions)
        
    # A solution is 'known' if it has the same contacts. The solution cost and
    # the computation time are omitted in the test.
    def __contains__(self, tuple):
        if not self.__map_vertices_for_sparse6:
            return False

        st = self.__get_sparse6_string(tuple)
        return st in self.__set_of_sparse6_string_contacts

    def __getitem__(self, index):
        assert(self.__m_solutions)
        return self.__m_solutions[index]

    def __copy__(self):
        other = MCI_solutions()
        assert(self.__m_solutions)
        for solution in self.__m_solutions:
            other.append_solution_tuple(copy(solution))
        return other
                
    ## @}
    ## \name Printing
    ## @{
  
    
    ## Print the results either in the standard output (default) or in the
    ## specified file (out_filename).
    def pretty_print_solutions(self,in_filename='Unnamed instance', out_filename=None, G=None, algorithm=None, verbose=0):
        
        try:
            f = sys.stdout if out_filename is None else open(out_filename, 'w')
        except:
            raise ValueError('Unexpected error when opening file '+out_filename)
        
        nbsol_string = 'Total number of solutions: %s' %len(self.__m_solutions)
        f.write(nbsol_string)
        for i, sol in enumerate(self.__m_solutions):
            st = '\n\n'+sol[1].pretty_print_one_sol(sol[0], sol_number=i+1, trees=True)
            if len(sol)>2:
                st += '\n'+ 'Running time in seconds: %s'%(sol[2])
            f.write(st)
        f.write('\n')
        if verbose > 1:
            print "**** file generated: %s"%out_filename
        if out_filename is not None:
            f.close()
    
    # Compute sparse6_string
    def __get_sparse6_string(self, tuple):
        G = Graph(tuple[1].get_contacts())
        if not self.__map_vertices_for_sparse6:
            # If it is the first solution, we build the sparse6 map
            self.__map_vertices_for_sparse6 = dict( (u,i) for i,u in enumerate(sorted(G.vertices())) )
        G.relabel(perm=self.__map_vertices_for_sparse6, inplace=True)
        return G.sparse6_string()
                
    ## @}
    ## \name Serializaing Solutions
    ## @{

    # Append a tuple to the list of known solution unless it is already
    # known. When 'magic' is True, we check if the input tuple is already known,
    # in which case we don't add it, or if it is a subset of a known
    # solution. In such case, we discard the known solution before adding the
    # new one.
    def append_solution_tuple(self, tuple, magic=True):
        if magic:
            edges = set(tuple[1])
            nb_contacts = len(edges)
            LL = list(enumerate(self.__m_solutions))
            LL.reverse()
            for i,solution in LL:
                sol = solution[1]
                if nb_contacts<len(sol): # We need more edges to be a subset
                    if edges.issubset(sol):
                        # The solution tuple is a subset. We remove the former solution
                        self.__m_solutions = self.__m_solutions[:i]+self.__m_solutions[i+1:]
                        st = self.__get_sparse6_string(solution)
                        self.__set_of_sparse6_string_contacts.discard(st)
            self.append_solution_tuple(tuple, magic=False)

        elif not tuple in self:
            self.__m_solutions.append(tuple)
            self.__set_of_sparse6_string_contacts.add( self.__get_sparse6_string(tuple) )

    # A setter function to add the known solutions in empty attribute
    def add_known_solutions(self, solutions):
        for solution in solutions:
            if not solution in self:
                self.append_solution_tuple(solution)

    ## Return set of solutions in a lexico ordering
    def get_set_of_solutions(self):
        solutions = set()
        for solution in self.__m_solutions:
            solutions.add(solution[1])
        return solutions
    
    ## Return union of contacts in all solutions
    def get_union_of_contacts(self):
        all_contacts = set()
        for solution in self.get_set_of_solutions():
            all_contacts.update(solution.get_contacts())
                
        return all_contacts

        
    def fill_contacts_to_counts_map(self):
        
        for solution in self.get_set_of_solutions():
            
            for contact in solution:
                
                if self.__contacts_to_counts_map.has_key(contact):
                    initial_count = self.__contacts_to_counts_map[contact]
                    updated_count = initial_count + 1
                    self.__contacts_to_counts_map[contact] = updated_count
                    
                else: 
                    self.__contacts_to_counts_map[contact] = 1
            # inner for loop ends
        # outer for loop ends
                
    def get_contacts_to_counts_map(self):
        return self.__contacts_to_counts_map
    
    def get_count_for_the_contact_from_the_map(self, contact):
        return self.__contacts_to_counts_map[contact]

    def get_length_of_contacts_to_counts_map(self):
        return len(self.__contacts_to_counts_map)

    def does_contacts_to_counts_map_has_the_contact(self, contact):
        return self.__contacts_to_counts_map.has_key(contact)
    
    ## solution scores are computed and stored
    ## score of a solution is sum of counts for each contact in the solution
    def compute_and_store_solution_scores(self):
        
        # verifying that contacts to counts map is computed
        assert(len(self.__contacts_to_counts_map) > 0)        
        
        for solution in self.get_set_of_solutions():
            solution_score = 0
            for contact in solution:
                solution_score += self.__contacts_to_counts_map[contact]
                
            solution.store_solution_score(solution_score)


    def compute_and_store_false_positive_counts(self, afile):
        
        set_of_contacts  = MCI_set_of_contacts([])
        ref_contacts_set = set_of_contacts.get_contacts_from_file(afile)

        for solution in self.get_set_of_solutions():
            # if no ref contacts are known
            if  len(ref_contacts_set) > 0:
                solution.__store_false_positive_count__(0)
            else: #if ref contacts are known, compute false positives
                solution.__compute_false_positive_count__(ref_contacts_set)


    
    ## Given two lists of pairs (cost, list of contacts) or triples (cost, list of
    ## contacts, time), returns True if the two lists contains the same solutions.
    ## xfc: exploit the fact that a Set_of_contacts has a canonical representation
    def compare_against_solution_set(self,other):
        
        symm_diff_set = self.get_set_of_solutions.symmetric_difference(other.get_set_of_solutions)
        return len(symm_diff_set)


    def __to_dict(self):
        data = {}
        for i, sol in enumerate(self.__m_solutions):
            contacts = []
            for contact in sol[1].get_contacts():
                contacts.append([contact[0], contact[1]])
            data[i] = {'cost': sol[0], 'contacts': contacts, 'time': sol[2]}
        return data


    ## Print all solutions in the specified file (out_filename) in the form of a
    ## dictionary
    def store_solutions_to_file_as_dict(self, out_filename=None):
        try:
            with open(out_filename,'w') as f:
                f.write(json.dumps(self.__to_dict(), indent=2, sort_keys=True))
                f.close()

        except:
            raise ValueError('Unexpected error when opening file '+str(out_filename))

    ## Load the dictionary of solutions from the specified file (in_filename).
    def load_dict_of_solutions_from_file(self, in_filename=None):
        try:
            with open(in_filename, 'r') as f:
                data = eval(f.read())
                f.close()
            for i in data:
                self.append_solution_tuple( (data[i]['cost'], MCI_set_of_contacts( data[i]['contacts'] ), data[i]['time']) )
        except:
            raise ValueError('Unexpected error when opening file '+str(in_filename))
    
    ## dagarwal: temporary function
    ## return a tuple of average of components of cost over a solution set
    def get_cost_components_average(self):
        sum_cost_edge_size = 0
        sum_cost_due_to_weights = 0
        sum_total_cost = 0
        nb_sols = len(self.__m_solutions)
        for sol in self.get_set_of_solutions():
            sum_total_cost += sol.__get_cost_edge_size__() + sol.__get_cost_due_to_weights__()
            sum_cost_edge_size      +=  sol.__get_cost_edge_size__()
            sum_cost_due_to_weights += sol.__get_cost_due_to_weights__()
        #end of for loop
        
        avg_cost_edge_size = sum_cost_edge_size/(1.0*nb_sols)
        avg_cost_due_to_weights = sum_cost_due_to_weights/(1.0*nb_sols)
        avg_total_cost = sum_total_cost/(1.0*nb_sols)
        return (avg_cost_edge_size, avg_cost_due_to_weights, avg_total_cost)
            
    
    def fill_up_protein_to_neighbors_in_union_of_solutions_map(self):
         
        assert(len(self.__protein_to_neighbors_in_union_of_solutions_map) == 0)
        for solution in self.__m_solutions:
            solution[1].__fill_up_protein_to_neighbors_map__()
             
            for protein in (solution[1].get_protein_to_neighbors_map()).keys():
                L_protein_neighbors = solution[1].get_protein_to_neighbors_map()[protein]
                 
                # creating a map for proteins to its neighbors in all solutions
                if self.__protein_to_neighbors_in_union_of_solutions_map.has_key(protein):
                    self.__protein_to_neighbors_in_union_of_solutions_map[protein].update(set(L_protein_neighbors))                
                else:
                    self.__protein_to_neighbors_in_union_of_solutions_map[protein] = set(L_protein_neighbors)
                
            
    def get_protein_to_neighbors_in_union_of_solutions_map(self):
        return self.__protein_to_neighbors_in_union_of_solutions_map
    
 
    def get_cost_and_runtime_pair_for_a_solution(self, soln):
        
        for solution_tuple in self.__m_solutions:
            if solution_tuple[1]==soln:
                return (solution_tuple[0],solution_tuple[2])
                

    #######################################################
    #Accessing Scores and Interesting Contacts / Solutions#
    #######################################################

    ##Return the score of a contact, that is the number of solutions containing this contact.
    def get_contact_score(self, p1, p2):

        n = 0
        for solution in self.get_set_of_solutions():
            if MCI_contact(p1, p2) in solution:
                n += 1
                
        return n

    ##Return the score of a solution, that is the sum of the scores of its contacts.
    def get_solution_score(self, solution):

        n = 0
        for contact in solution:
            n += self.get_contact_score(contact[0], contact[1])
                
        return n

    ##Return the consensus solutions, i.e the top scoring solutions.
    def get_consensus_solutions(self):

        solutions_by_score = {}
        for solution in self.get_set_of_solutions():
            score = self.get_solution_score(solution)
            if score in sorted(solutions_by_score.keys()):
                solutions_by_score[score].append(solution)
            else:
                solutions_by_score[score] = [solution]

        max_score = sorted(solutions_by_score.keys())[-1]
        consensus_solutions = solutions_by_score[max_score]
        
        return consensus_solutions

    ##Return all the contacts of the consensus solutions.
    def get_consensus_contacts(self):

        contacts = []
        for solution in self.get_consensus_solutions():
            for contact in solution:
                contacts.append(contact)

        return sorted(set(contacts))

    ##Return all the top scoring contacts of the solutions.
    def get_top_scoring_contacts(self):
        
        visited_contacts = []
        contacts_by_score = {}
        for solution in self.get_set_of_solutions():
            for contact in solution:
                if contact not in visited_contacts:
                    visited_contacts.append(contact)
                    score = self.get_contact_score(contact[0], contact[1])
                    if score in sorted(contacts_by_score.keys()):
                        contacts_by_score[score].append(contact)
                    else:
                        contacts_by_score[score] = [contact]

        max_score = sorted(contacts_by_score.keys())[-1]
        top_scoring_contacts = contacts_by_score[max_score]
        
        return set(top_scoring_contacts)


    ##Return all the top scoring contacts of the consensus solutions.
    def get_top_scoring_consensus_contacts(self):
        
        contacts_by_score = {}
        for contact in self.get_consensus_contacts():
            score = self.get_contact_score(contact[0], contact[1])
            if score in sorted(contacts_by_score.keys()):
                contacts_by_score[score].append(contact)
            else:
                contacts_by_score[score] = [contact]

        max_score = sorted(contacts_by_score.keys())[-1]
        top_scoring_contacts = contacts_by_score[max_score]
        
        return set(top_scoring_contacts)
