import re  #regular expressions
import string 
import sys #misc system
import os
import sequence_filters as sf


class Transmembrane_hit_filter:

    def __init__(self):
        self.seq_filter = sf.Transmembrane_filter()

    def check_hit(self, hit):
        return self.seq_filter.is_transmembrane(hit.annotated_sequence)

class Class_II_hit_filter:

    def __init__(self):
        self.seq_filter = sf.Class_II_filter()

    def check_hit(self, hit):
        return self.seq_filter.is_class_II_candidate(hit.annotated_sequence)

class Chordata_Class_II_hit_filter:

    def __init__(self):
        self.seq_filter = sf.Class_II_filter()

    def check_hit(self, hit):
        return self.seq_filter.is_class_II_candidate(hit.annotated_sequence) and hit.taxonomy["phylum"] == "Chordata"
    

