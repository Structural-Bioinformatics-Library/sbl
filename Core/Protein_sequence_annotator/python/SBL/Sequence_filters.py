# -*- coding: utf-8 -*-
import re  #regular expressions
import string 
import sys #misc system
import os
import Sequence_annotators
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

Author(s)     : Romain Tetley <romaintetley@gmail.com> 
                Frederic Cazals <Frederic.Cazals@inria.fr>
"""

##\sbl_add_package_main_class{Protein_sequence_annotator, SBL::Sequence_filters::Transmembrane_filter,
## Undefined.,
##  \details Undefined
##}
class Transmembrane_filter: 

    def filter(self, annotated_sequence):
        return self.is_transmembrane(annotated_sequence)

    def is_transmembrane(self, annotated_sequence): 

        if annotated_sequence.get_features("Transmembrane"):
            return True
        return False

##\sbl_add_package_main_class{Protein_sequence_annotator, SBL::Sequence_filters::Class_II_filter,
## Undefined.,
##  \details Undefined
##}
class Class_II_filter:

    def filter(self, annotated_sequence):
        return self.is_class_II_candidate(annotated_sequence)

    def is_class_II_candidate(self, annotated_sequence):

        if(not self.is_transmembrane(annotated_sequence)): return False

        begin, end = self.find_biggest_ectodomain(annotated_sequence)

        size_req = (end - begin >= 400)
        cys_req = (self.count_cysteins_in_ectodomain(annotated_sequence, begin, end) >= 6)

        return size_req and cys_req

    def is_transmembrane(self, annotated_sequence): 

        if annotated_sequence.get_features("Transmembrane"):
            return True
        return False

    def find_biggest_ectodomain(self, annotated_sequence):
        size = 0
        begin = 0
        end = 0
        for feature in annotated_sequence.get_features("Domain"):
            if feature.description == "Cyto" : continue
            nbegin, nend = feature.aa_range
            if (nend - nbegin > size):
                size = nend - nbegin
                begin = nbegin
                end = nend
        return (begin, end)
    

    def count_cysteins_in_ectodomain(self, annotated_sequence, begin, end):
        counter = 0
        for i in range(begin, end):
            if annotated_sequence.fasta_seq[i] == "C":
                counter += 1
        return counter
