import re  #regular expressions
import string 
import sys #misc system
import os

#This class runs the Phobius executable to annotate a sequence
class Phobius_annotator:

    __result_line_re__ = re.compile("(FT)\s+(DOMAIN|TRANSMEM|SIGNAL|TOPO_DOM|REGION)\s+(\d+)\s+(\d+)\s+(CYTOPLASMIC|NON\sCYTOPLASMIC|N-REGION|H-REGION|C-REGION)?")
    __standard_feature_keys__ = {"DOMAIN" : "Domain", "TOPO_DOM" : "TDomain", "SIGNAL" : "Signal", "REGION" : "Region", "TRANSMEM" : "Transmembrane"}

    __standard_descriptions__ = {"CYTOPLASMIC" : "Cyto", "NON CYTOPLASMIC" : "Non-cyto", "N-REGION" : "N", "H-REGION" : "H", "C-REGION" : "C", "" : ""}

    def annotate(self, annotated_sequence):

        phobius_cmd = "phobius.pl tmp.fasta &> tmp.phobius"
        rm_cmd = "rm tmp.fasta tmp.phobius"
        tmp_fasta = open("tmp.fasta", "w")

        tmp_fasta.write(">%s\n%s\n" % (annotated_sequence.name, annotated_sequence.fasta_seq))
        tmp_fasta.close()
        os.popen(phobius_cmd).read()

        phobius_file = open("tmp.phobius")

        for line in phobius_file:
            result = self.__result_line_re__.search(line)
            if result:
                feature_key = result.group(2)
                range_begin = int(result.group(3))
                range_end = int(result.group(4))
                feature_description = ""
                if result.group(5) <> None:
                    feature_description = result.group(5)
                feature = sf.Feature(self.__standard_feature_keys__[feature_key], (range_begin, range_end), self.__standard_descriptions__[feature_description])
                annotated_sequence.add_feature(feature)

        phobius_file.close()
        os.popen(rm_cmd).read()

