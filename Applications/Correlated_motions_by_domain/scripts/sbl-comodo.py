#!/usr/bin/env python3

# Copyright (c) 2008-2014 Inria Sophia Antipolis - Mediterranee (France).
# All rights reserved.
#
# This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
# Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
# to use this file for non-commercial research purposes only.
# This file remains at your institution and is not published, distributed,
# or otherwise transferred or made available to other than institution employees
# and students involved in research under your supervision.
#
# NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE.
# PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
#
# This file is provided "as is" and user undertakes to use the file on its own and entire liability.
# Any express or implied warranties, including, but not limited to, the implied warranties of merchantability
# and fitness for a particular purpose are disclaimed.
#
# You should have received a copy of the license along with SBL (see LICENSE.txt).
# If not, see <http://sbl.inria.fr/license>
#
# Author(s)     : Frederic Cazals
# Contact       : sbl-contact@inria.fr


# Use as
# ./sbl-comodo.py -f tuples.txt


import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import shutil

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
        self.exe = "sbl-comodo-domainsW-atomic.exe"
        self.tuples = []
        self.aligner_names = ["seqan", "apurva", "identity"]
        self.aligner_tags = ["seqan", "apurva", "identity", "triple"]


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
    def process_pair(self, t, aligner):

        # names
        ifname1 = t[0]; chain1 = t[1]; ifname2 = t[2]; chain2 = t[3]
        domains = t[4]
        pdbid1 = re.sub(".pdb", "", os.path.split(ifname1)[1])
        pdbid2 = re.sub(".pdb", "", os.path.split(ifname2)[1])

        # output directory
        odir = "%s/%s-%s--%s-%s--%s" % (self.options.odir_main,  pdbid1, chain1, pdbid2, chain2, aligner,)
        if os.path.exists(odir):
            os.system( ("rm -rf %s" % odir) )
        os.system( ("mkdir -p %s" % odir) )

        # run command
        # cmd = "%s  --motif-size %s --lrmsd-threshold %s" % (aligner, self.min_motif_size, self.lrmsd_ratio)
        cmd = "%s -f %s --load-chains %s -f %s  --load-chains %s --domain %s --alignment %s -v --output-prefix --log -d %s" % \
            (self.exe, ifname1, chain1, ifname2, chain2, domains, aligner, odir)

        # PDB loader: occupancy policy
        cmd += " -p %s" % self.options.occupancy

        #pdb.set_trace()
        print( ("Executing command %s" % cmd) )
        if self.options.dry:
            sys.exit()
        os.system(cmd)

        # list output files
        cmd = "ls %s" % odir
        ofnames = os.popen(cmd).readlines()
        log_fn = sblpyt.find_file_in_output_directory("log.txt",  odir)
        print("Log file:", log_fn)

        pdb.set_trace()
        xml_fn = sblpyt.find_file_in_output_directory("trsf-correlations.xml",  odir)
        print("XML file is:", xml_fn)
        self.process_stats(odir)

    def process_stats(self, odir):

        #For motifs
        database = PALSE_xml_DB()
        database.load_from_directory(odir, "trsf-correlations.xml")

        # Get information
        tmp = database.get_all_data_values_from_database("Comodo-stats/Cmp_results/coordinates/item/Domain1")
        domains_1 = PALSE_DS_manipulator.convert_listoflists_to_list(tmp)

        tmp = database.get_all_data_values_from_database("Comodo-stats/Cmp_results/coordinates/item/Domain2")
        domains_2 = PALSE_DS_manipulator.convert_listoflists_to_list(tmp)

        tmp = database.get_all_data_values_from_database("Comodo-stats/Cmp_results/coordinates/item/Distance-rotation")
        distances_rot = PALSE_DS_manipulator.convert_listoflists_to_list(tmp)

        tmp = database.get_all_data_values_from_database("Comodo-stats/Cmp_results/coordinates/item/Distance-translation")
        distances_trsl = PALSE_DS_manipulator.convert_listoflists_to_list(tmp)

        print("Length of data structures containing domains_1/domains_2/distances_rotations/distances_translations:")
        print(len(domains_1), len(domains_2), len(distances_rot), len(distances_trsl))


    def run(self):
        # checks
        aligners = self.aligner_names
        if not (self.options.aligner in self.aligner_tags):
            sys.exit("Aligner: seqan or apurva or identity or triple")
        else:
            # use all 3 aligners, or only one?
            if self.options.aligner != "triple":
                aligners = [self.options.aligner]

        if not shutil.which( self.exe ):
            sys.exit( ("Executable %s not found in PATH" % self.exe) )

        # list of cases to process: one case <=> one comparison
        self.load_tuples()

        # process all cases
        for i in range(0, len(self.tuples)):
            for a in aligners:
                print("==========Processing with aligner",a)
                self.process_pair( self.tuples[i], a)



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
