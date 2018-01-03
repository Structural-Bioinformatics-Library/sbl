#A small package to implement annotated sequences.
#Sequence annotations are described here: http://www.uniprot.org/help/sequence_annotation
#Most ot the annotations have not yet been added to the list, they will be soon. 

import re  #regular expressions
import string 
import sys #misc system
import os
import random
from tempfile import NamedTemporaryFile
import SBL

class Feature:

    __default_feature_keys__ = ["Domain", "Signal", "TDomain", "Transmembrane", "Region"]

    def __init__(self, feature_key, aa_range, description = ""):

        if feature_key not in self.__default_feature_keys__:
            print "Error: unknown feature key, accepted feature keys are: %s" % ",".join(self.__default_feature_keys__)
            exit(0)

        self.feature_key = feature_key
        self.aa_range = aa_range
        self.description = description

    def size(self):
        begin, end = aa_range
        return end - begin

class Annotated_sequence:

    def __init__(self, name, fasta_seq):

        self.name = name
        self.fasta_seq = fasta_seq
        self.features = []

    def add_feature(self, feature):

        self.features.append(feature)

    def get_features(self, feature_key):

        returned_features = []
        for feature in self.features:
            if feature.feature_key == feature_key:
                returned_features.append(feature)

        return returned_features


#This class runs the Phobius executable to annotate a sequence
class Phobius_annotator:

    __result_line_re__ = re.compile("(FT)\s+(DOMAIN|TRANSMEM|SIGNAL|TOPO_DOM|REGION)\s+(\d+)\s+(\d+)\s+(CYTOPLASMIC|NON\sCYTOPLASMIC|N-REGION|H-REGION|C-REGION)?")
    __standard_feature_keys__ = {"DOMAIN" : "Domain", "TOPO_DOM" : "TDomain", "SIGNAL" : "Signal", "REGION" : "Region", "TRANSMEM" : "Transmembrane"}
    __standard_descriptions__ = {"CYTOPLASMIC" : "Cyto", "NON CYTOPLASMIC" : "Non-cyto", "N-REGION" : "N", "H-REGION" : "H", "C-REGION" : "C", "" : ""}

    def __init__(self):
        
        #Check that Phobius is installed
        SBL.get_env_or_die("PHOBIUS_PATH")

    #Annotate an individual sequence
    def annotate(self, annotated_sequence):

        #Create two temporary files (one fasta one phobius)
        fasta_file = NamedTemporaryFile(suffix='.fasta', delete=False)
        phobius_file = NamedTemporaryFile(suffix='.phobius')#delete=False)

        #The phobius command
        phobius_cmd = "phobius.pl %s &> %s" % (fasta_file.name, phobius_file.name) 

        #Write the temporary fasta file
        fasta_file.write(">%s\n%s\n" % (annotated_sequence.name, annotated_sequence.fasta_seq))
        fasta_file.close()

        #Launch phobius
        os.popen(phobius_cmd).read()

        #Parse the results
        for line in phobius_file:
            result = self.__result_line_re__.search(line)
            #Parse a feature and add it to the annotated sequence
            if result:
                feature_key = result.group(2)
                range_begin = int(result.group(3))
                range_end = int(result.group(4))
                feature_description = ""
                if result.group(5) <> None:
                    feature_description = result.group(5)
                feature = Feature(self.__standard_feature_keys__[feature_key], (range_begin, range_end), self.__standard_descriptions__[feature_description])
                annotated_sequence.add_feature(feature)

        #The phobius temp file is removed on closure
        phobius_file.close()
        #Don't forget to remove the fasta tmp file 
        os.remove(fasta_file.name)
