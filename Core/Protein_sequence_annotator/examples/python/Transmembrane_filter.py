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
