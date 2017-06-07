import re  #regular expressions
import string 
import sys #misc system
import os
import Sequence_annotators

class Transmembrane_filter: 

    def filter(self, annotated_sequence):
        return self.is_transmembrane(annotated_sequence)

    def is_transmembrane(self, annotated_sequence): 

        if annotated_sequence.get_features("Transmembrane"):
            return True
        return False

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
