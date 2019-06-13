#!/usr/bin/python


import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess

from SBL import PALSE
from PALSE import *

from SBL import Structural_motifs
from Structural_motifs import *

from optparse import OptionParser
import scipy.stats as stat
from scipy import ndimage
import numpy as np
from scipy import spatial as sp
from scipy.cluster import hierarchy as hc
import matplotlib.pyplot as plt





# Project
#i################################################################################
class Structural_motifs_computer:

    def __init__(self, options):
        self.options = options
        self.tuples = []

    def load_tuples(self):
        if not self.options.ifname: sys.exit("File not provided: use option -f")
        lines  = open(self.options.ifname, "r").readlines()
        for line in lines:
            if re.search("^#", line): continue
            aux = re.split("\s+", line.rstrip())
            if len(aux) != 5: continue
            self.tuples.append(aux)
        #print(self.tuples)

    # t: five tuple
    def process_pair(self, t):

        # names
        ifname1 = t[0]; chain1 = t[1]; ifname2 = t[2]; chain2 = t[3]
        domains = t[4]
        pdbid1 = re.sub(".pdb", "", os.path.split(ifname1)[1])
        pdbid2 = re.sub(".pdb", "", os.path.split(ifname2)[1])

        # output directory
        odir = "%s/%s-%s--%s-%s--%s" % (self.options.odir_main,  pdbid1, chain1, pdbid2, chain2, self.options.aligner,)
        if os.path.exists(odir):
            os.system( ("rm -rf %s" % odir) )
        os.system( ("mkdir -p %s" % odir) )

        # run command
        # cmd = "%s  --motif-size %s --lrmsd-threshold %s" % (aligner, self.min_motif_size, self.lrmsd_ratio)
        cmd = "sbl-comodo-domainsW-atomic.exe -f %s --load-chains %s -f %s  --load-chains %s --domain %s --alignment %s -v --output-prefix --log -d %s" % \
            (ifname1, chain1, ifname2, chain2, domains, self.options.aligner, odir)

        # PDB loader: occupancy policy
        cmd += " -p %s" % self.options.occupancy

        #pdb.set_trace()
        if self.options.dry:
            sys.exit()
        os.system(cmd)

        # list output files
        cmd = "ls %s" % odir
        ofnames = os.popen(cmd).readlines()
        log_fn = sblpyt.find_file_in_output_directory("log.txt",  odir)
        print("Log file:", log_fn)

        xml_fn = sblpyt.find_file_in_output_directory("trsf-correlations.xml",  odir)
        print("XML file is:", xml_fn)
        self.process_stats(odir)

    def process_stats(self, odir):

        #For motifs
        database = PALSE_xml_DB()
        database.load_from_directory(odir, "trsf-correlations.xml")

        # #Get all motifs
        # self.persistent_motifs = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_elements_from_database("persistent_motif"))
        tmp1 = database.get_all_data_values_from_database("Comodo-stats/Label_label_distances/coordinates/item/Domain1")
        domains_1 = PALSE_DS_manipulator.convert_listoflists_to_list(tmp1)

        tmp2 = database.get_all_data_values_from_database("Comodo-stats/Label_label_distances/coordinates/item/Domain2")
        domains_2 = PALSE_DS_manipulator.convert_listoflists_to_list(tmp1)

        tmpd = database.get_all_data_values_from_database("Comodo-stats/Label_label_distances/coordinates/item/Distance")
        distances = PALSE_DS_manipulator.convert_listoflists_to_list(tmpd)

        print(len(domains_1), len(domains_2), len(distances))

        elements = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_elements_from_database("Comodo-stats/Label_label_distances/coordinates/item"))
        domains_1_bis = []
        for el in elements:
            domains_1_bis.append( PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([el], "Domain1")) )
        print(len(domains_1_bis))

        # #Record stats
        # lrmsd_set = set()
        # for pm in self.persistent_motifs:
        #     size = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "alignment_size", int))
        #     lrmsd = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "lrmsd", float))
        #     motif_index = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([pm], "motif_index", int))


    def run(self):
        # checks
        if self.options.aligner != "seqan" and self.options.aligner != "apurva":
            sys.exit("Aligner: seqan or apurva")

        # list of cases to process: one case <=> one comparison
        self.load_tuples()

        # process all cases
        for i in range(0, len(self.tuples)):
            self.process_pair( self.tuples[i] )

# sbl-comodo-domainsW-atomic.exe -f data/IMGT-1A2Y.pdb  --load-chains "A" -f data/IMGT-1A2Y.pdb  --load-chains "B" --domain data/1a2y-imgt-cdrs.txt --alignment apurva -v
# sbl-comodo-domainsW-atomic.exe -f  --load-chains  -f   --load-chains "B" --domain  --alignment apurva   -v
# sbl-comodo-domainsW-atomic.exe -f data/4dx5-AcrB.pdb --load-chains "A" -f data/4dx7-AcrB.pdb --load-chains "B" --domain data/AcrB_rmsdw_monomer_subdomain_withCoils_ABCchains.spect --alignment seqan -v



#options
#i################################################################################
parser = OptionParser()
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Input file name, one 5-tuple per line ie (pdbid, chain, pdbid, chain)")
parser.add_option("-d", action="store_true", dest="dry", default=False, help="Dry ie do not run")

parser.add_option("-p", "--occupancy", dest="occupancy",  default="4", help="Occupancy policy for PDB loader -- 1 to 5 as usual")
parser.add_option("-a", "--aligner", dest="aligner",  default="seqan", help="Aligner: seqan,  apurva")

#parser.add_option("-s", "--show-diagrams", action="store_true", dest="show_diagrams", default=False, help="Display-show  the diagrams")
parser.add_option("-o", "--output-dir", dest="odir_main",  default="results", help="Output dir for results files and plots")

(options, args) = parser.parse_args()
proj = Structural_motifs_computer(options)
proj.run()
