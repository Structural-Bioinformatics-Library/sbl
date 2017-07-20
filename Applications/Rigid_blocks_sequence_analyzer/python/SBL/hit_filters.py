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
        return self.seq_filter.filter(hit.annotated_sequence) and hit.taxonomy["phylum"] == "Chordata"
    
class Class_II_hit_filter: 

    def __init__(self):
        self.seq_filter = Class_II_filter()

    def filter(self, hit):
        return self.seq_filter.filter(hit.annotated_sequence)
    
