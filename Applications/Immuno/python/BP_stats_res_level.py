# file BP_res_level_stats.py
"""@package docstring
Documentation for this module.

More details.
"""

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import pdb

#i################################################################################
# Stats on BP at the residue level
#i################################################################################
class BP_stats_res_level:

    def __init__(self, fname):
        self.fname = fname

        self.dico =  dict([]) # to store the counts

#Exposed atoms, Residue level
#--Interface-level: #I: 30,	 #nI: 364
#--Chain-H-level: #I: 15,	 #nI: 188
#--Chain-L-level: #I: 15,	 #nI: 176
#--CDR-H1-level: #I: 1,	 #nI: 7, #Res 8, 	#lgap 0, 	[ 0 0 0 0 X X X X 0 0 0 1 ]
#--CDR-H2-level: #I: 0,	 #nI: 8, #Res 8, 	#lgap 0, 	[ 0 0 0 0 X X 0 0 0 0 ]
#--CDR-H3-level: #I: 10,	 #nI: 2, #Res 12, 	#lgap 1, 	[ 1 1 1 1 0 1 X 1 1 1 1 1 0 ]
#--CDR-L1-level: #I: 2,	 #nI: 5, #Res 7, 	#lgap 0, 	[ 0 0 0 0 X X X X X 0 1 1 ]
#--CDR-L2-level: #I: 1,	 #nI: 2, #Res 3, 	#lgap 0, 	[ 1 0 X X X X X X X 0 ]
#--CDR-L3-level: #I: 3,	 #nI: 6, #Res 9, 	#lgap 4, 	[ 1 0 1 0 0 X X X X 0 0 1 0 ]
#--CDR-Ncdr-level: #I: 13,	 #nI: 261, #Res 274
#--iresidue-count: #H: 15,	 #L: 15,	 #W: 8,	 %H: 0.5,	 %L:0.5
    def process_line(self,line):
        
        # chain H
        m = re.search("--Chain-H-level: #I: (\d+),\s+#nI: (\d+)",line)
        if m: self.dico["H_I"] = int(m.group(1)); self.dico["H_NI"] = int(m.group(2))
        # chain L
        m = re.search("--Chain-L-level: #I: (\d+),\s+#nI: (\d+)",line)
        if m: self.dico["L_I"] = int(m.group(1)); self.dico["L_NI"] = int(m.group(2))
        # neither on H nor on L
        m = re.search("--CDR-Ncdr-level: #I: (\d+),\s+#nI: (\d+)", line)
        if m: self.dico["noHL_I"] = int(m.group(1)); self.dico["noHL_NI"] = int(m.group(2))
        
        # H1
        m = re.search("--CDR-H1-level: #I: (\d+),\s+#nI: (\d+)",line)
        if m: self.dico["cdr_H1_I"] = int(m.group(1)); self.dico["cdr_H1_NI"] = int(m.group(2))
        # H2
        m = re.search("--CDR-H2-level: #I: (\d+),\s+#nI: (\d+)",line)
        if m: self.dico["cdr_H2_I"] = int(m.group(1)); self.dico["cdr_H2_NI"] = int(m.group(2))
        # H3
        m = re.search("--CDR-H3-level: #I: (\d+),\s+#nI: (\d+)",line)
        if m: self.dico["cdr_H3_I"] = int(m.group(1)); self.dico["cdr_H3_NI"] = int(m.group(2))
        
        # L1
        m = re.search("--CDR-L1-level: #I: (\d+),\s+#nI: (\d+)",line)
        if m: self.dico["cdr_L1_I"] = int(m.group(1)); self.dico["cdr_L1_NI"] = int(m.group(2))
        # L2
        m = re.search("--CDR-L2-level: #I: (\d+),\s+#nI: (\d+)",line)
        if m: self.dico["cdr_L2_I"] = int(m.group(1)); self.dico["cdr_L2_NI"] = int(m.group(2))
        # L3
        m = re.search("--CDR-L3-level: #I: (\d+),\s+#nI: (\d+)",line)
        if m: self.dico["cdr_L3_I"] = int(m.group(1)); self.dico["cdr_L3_NI"] = int(m.group(2))

    def compute_summary_statistics(self):
        
        print "H-L-noHL I and NI: <%s %s %s> <%s %s %s>" % \
            (self.dico["H_I"],self.dico["L_I"],self.dico["noHL_I"],self.dico["H_NI"],self.dico["L_NI"],self.dico["noHL_NI"])
        

        print "cdr_H1 I and NI:  <%s %s>" % (self.dico["cdr_H1_I"],self.dico["cdr_H1_NI"])
        print "cdr_H2 I and NI:  <%s %s>" % (self.dico["cdr_H2_I"],self.dico["cdr_H2_NI"])
        print "cdr_H3 I and NI:  <%s %s>" % (self.dico["cdr_H3_I"],self.dico["cdr_H3_NI"])
        
        print "cdr_L1 I and NI:  <%s %s>" % (self.dico["cdr_L1_I"],self.dico["cdr_L1_NI"])
        print "cdr_L2 I and NI:  <%s %s>" % (self.dico["cdr_L2_I"],self.dico["cdr_L2_NI"])
        print "cdr_L3 I and NI:  <%s %s>" % (self.dico["cdr_L3_I"],self.dico["cdr_L3_NI"])


    def get_count(self,tag_Hi_or_Lj):
        if not self.dico.has_key(tag_Hi_or_Lj): sys.exit("key not found")
        else:                                   return  self.dico[tag_Hi_or_Lj]
        
    def get_perc_HL(self,tag_Hi_or_Lj):
        if not self.dico.has_key(tag_Hi_or_Lj): sys.exit("key not found")
        else:
            return float(self.dico[tag_Hi_or_Lj])/(self.dico["H_I"]+self.dico["L_I"])

    def get_perc_HLO(self,tag_Hi_or_Lj):
       if not self.dico.has_key(tag_Hi_or_Lj): sys.exit("key not found")
       else:
           return float(self.dico[tag_Hi_or_Lj])/(self.dico["H_I"]+self.dico["L_I"]+self.dico["noHL-I"])


#i################################################################################
# Stats on BP at the databse  level
#i################################################################################
class BPs_stats_res_level:

    def __init__(self):
        self.patches = list()
        
        # final statistics : 3 x 8 = 24 lists
        self.count_H = list()
        self.count_L = list()
        self.count_cdr_H1 = list()
        self.count_cdr_H2 = list()
        self.count_cdr_H3 = list()
        self.count_cdr_L1 = list()
        self.count_cdr_L2 = list()
        self.count_cdr_L3 = list()
        
        self.perc_HL_H = list()
        self.perc_HL_L = list()
        self.perc_HL_cdr_H1 = list()
        self.perc_HL_cdr_H2 = list()
        self.perc_HL_cdr_H3 = list()
        self.perc_HL_cdr_L1 = list()
        self.perc_HL_cdr_L2 = list()
        self.perc_HL_cdr_L3 = list()   

        self.perc_HLO_H = list()
        self.perc_HLO_L = list()
        self.perc_HLO_cdr_H1 = list()
        self.perc_HLO_cdr_H2 = list()
        self.perc_HLO_cdr_H3 = list()
        self.perc_HLO_cdr_L1 = list()
        self.perc_HLO_cdr_L2 = list()
        self.perc_HLO_cdr_L3 = list()   

        
    def record_patch(self,patch):

        # record it
        self.patches.append(patch)
        
        # summar stats
        patch.compute_summary_statistics()

        # dispatch them
        # counts : see the tags used in  the function process_line()
        self.count_H.append(patch.get_count("H_I"))
        self.count_L.append(patch.get_count("L_I"))
        self.count_cdr_H1.append(patch.get_count("cdr_H1_I"))
        self.count_cdr_H2.append(patch.get_count("cdr_H2_I"))
        self.count_cdr_H3.append(patch.get_count("cdr_H3_I"))
        self.count_cdr_L1.append(patch.get_count("cdr_L1_I"))
        self.count_cdr_L2.append(patch.get_count("cdr_L2_I"))
        self.count_cdr_L3.append(patch.get_count("cdr_L3_I"))
        
        self.perc_HL_H.append(patch.get_perc_HL("H_I"))
        self.perc_HL_L.append(patch.get_perc_HL("L_I"))
        self.perc_HL_cdr_H1.append(patch.get_perc_HL("cdr_H1_I"))
        self.perc_HL_cdr_H2.append(patch.get_perc_HL("cdr_H2_I"))
        self.perc_HL_cdr_H3.append(patch.get_perc_HL("cdr_H3_I"))
        self.perc_HL_cdr_L1.append(patch.get_perc_HL("cdr_L1_I"))
        self.perc_HL_cdr_L2.append(patch.get_perc_HL("cdr_L2_I"))
        self.perc_HL_cdr_L3.append(patch.get_perc_HL("cdr_L3_I"))  

        self.perc_HLO_H.append(patch.get_perc_HL("H_I"))
        self.perc_HLO_L.append(patch.get_perc_HL("L_I"))
        self.perc_HLO_cdr_H1.append(patch.get_perc_HL("cdr_H1_I"))
        self.perc_HLO_cdr_H2.append(patch.get_perc_HL("cdr_H2_I"))
        self.perc_HLO_cdr_H3.append(patch.get_perc_HL("cdr_H3_I"))
        self.perc_HLO_cdr_L1.append(patch.get_perc_HL("cdr_L1_I"))
        self.perc_HLO_cdr_L2.append(patch.get_perc_HL("cdr_L2_I"))
        self.perc_HLO_cdr_L3.append(patch.get_perc_HL("cdr_L3_I"))          
        
    def get_perc_HL_H(self):
        return self.perc_HL_H
    def get_perc_HL_L(self):
        return self.perc_HL_L

    def dump(self):
        #print  self.count_H
        #print  self.count_L
        
        print self.perc_HL_H
        print self.perc_HL_L
