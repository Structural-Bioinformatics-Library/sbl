import re  #regular expressions
import string 
import sys #misc system
import os
from SBL import Sequence_filters
from Sequence_filters import *


class Chordata_Class_II_hit_filter:

    def __init__(self):
        self.seq_filter = Class_II_filter()

    def filter(self, hit):
        return self.seq_filter.filter(hit.annotated_sequence) and hit.get_taxon_name("phylum") == "Chordata"
    
class Class_II_hit_filter: 

    def __init__(self):
        self.seq_filter = Class_II_filter()

    def filter(self, hit):
        return self.seq_filter.filter(hit.annotated_sequence)

class E_value_filter:

    def __init__(self, e_value):
        self.e_value = e_value

    def filter(self, hit):
        return hit.e_value <= self.e_value

class Class_II_E_value_filter:
    
    def __init__(self, e_value):
        self.e_value = e_value
        self.seq_filter = Class_II_filter()
        
    def filter(self, hit):
        print hit.accession
        print self.seq_filter.filter(hit.annotated_sequence)
        print hit.e_value <= self.e_value
        print hit.e_value
        print self.e_value
        print '\n'
        return self.seq_filter.filter(hit.annotated_sequence) and hit.e_value <= self.e_value
