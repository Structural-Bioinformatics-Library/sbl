import re  #regular expressions
import string 
import sys #misc system
import os
import Sequence_annotators

class Chordata_transmembrane_filter: 

    def filter(self, hit):
        return self.is_transmembrane(hit.annotated_sequence) and hit.taxonomy["phylum"] == "Chordata"

    def is_transmembrane(self, annotated_sequence): 
        if annotated_sequence.get_features("Transmembrane"):
            return True
        return False
