#! /usr/bin/python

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
#                 Romain Tetley
# Contact       : sbl-contact@inria.fr

# Use as follows:
# /sbl-structural-motifs.py -i ../demos/pdb-fatcat-2003 -f ../demos/pdb-fatcat-2003/list-pairs-of-structures--fatcat-2003.txt -a three


import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess

from SBL import PALSE
from PALSE import *
from optparse import OptionParser
import scipy.stats as stat
from scipy import ndimage
import numpy as np
from scipy import spatial as sp
from scipy.cluster import hierarchy as hc
import matplotlib.pyplot as plt

## Accessing environment variable
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

def find_log_file(odir):
    find_cmd = "find %s -name \"*__log.txt\"" % odir
    tmp = os.popen(find_cmd).readlines()
    print(tmp)
    if not len(tmp)==1: sys.exit("Expecting one log file exactly")
    log_fn = tmp[0].rstrip()
    return log_fn


# Class parsing the results of a structural-motifs run, and storing all the information
#i################################################################################
class Comparison_motifs_parser:

    def __init__(self, results_directory):

        self.__results_directory__ = results_directory

        self.aligner = "None"
        self.aligner_color = {"apurva":"red" , "kpax":"blue" , "fatcat":"green"}

        self.__initial_alignment_size = 0
        self.__initial_alignment_lrmsd = 0

        self.__recovered_motifs = []
        self.__motif_lrmsds = []
        self.__motif_sizes = []

    def get_initial_alignment_size(self): return self.__initial_alignment_size
    def get_initial_alignment_lrmsd(self): return self.__initial_alignment_lrmsd

    def get_recovered_motifs(self): return self.__recovered_motifs
    def get_motif_lrmsds(self): return self.__motif_lrmsds
    def get_motif_sizes(self): return self.__motif_sizes

    def get_aligner(self): return self.aligner
    def get_color(self):
        if self.aligner != "None":
            return self.aligner_color[self.aligner]
        else: sys.exit("self.aligner not set")

    # special case for fatcat since we only have the total alignment size and lrmsd value
    def set_size_lrmsd_values(self, aligner, s, lrmsd):
        self.aligner = aligner
        self.__initial_alignment_size = s
        self.__initial_alignment_lrmsd = lrmsd

    def stats_from_log_file(self):
        alignment_lrmsd_re = re.compile("Alignment lRMSD : (\d+\.\d+)")
        alignment_length_re = re.compile("Alignment length: (\d+)")
        aligner_re = re.compile("sbl-structural-motifs-chains-(\w+)__log.txt")

        #For initial alignment
        log_fn = find_log_file( self.__results_directory__)

        aligner_rem = aligner_re.search(log_fn)
        if aligner_rem:
            self.aligner = aligner_rem.group(1)
        else:
            sys.exit(("Could not infer the aligner name from string %s" % log_fn))

        log_file = open(log_fn)
        self.__initial_alignment_size = 0
        self.__initial_alignment_lrmsd = 0
        for line in log_file:
            lrmsd_rem = alignment_lrmsd_re.search(line)
            length_rem = alignment_length_re.search(line)
            if(lrmsd_rem):
                self.__initial_alignment_lrmsd = float(lrmsd_rem.group(1))
            if(length_rem):
                self.__initial_alignment_size = float(length_rem.group(1))

            # todo: change this ... be removing the salad at the end of the log file
            # due to the structure of the log file, we MUST take the first occurence of the regexp
            if self.__initial_alignment_lrmsd>0 and self.__initial_alignment_size>0: break

        log_file.close()

        #Return initial alignment stats
        return self.__initial_alignment_size, self.__initial_alignment_lrmsd

    def recover_motifs(self):

        #For motifs
        data_base = PALSE_xml_DB()
        data_base.load_from_directory(self.__results_directory__, ".*motifs.xml")

        #Get all motifs
        persistent_motifs = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_elements_from_database("persistent_motif"))

        #Record stats
        lrmsd_set = set()
        for pm in persistent_motifs:
            size = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_data_values_from_elements([pm], "alignment_size", int))
            lrmsd = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_data_values_from_elements([pm], "lrmsd", float))
            motif_index = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_data_values_from_elements([pm], "motif_index", int))

            #to avoid redundant motifs
            if lrmsd[0] in lrmsd_set :
                continue
            lrmsd_set.add(lrmsd[0])

            self.__recovered_motifs.append(motif_index[0])
            self.__motif_lrmsds.append(lrmsd[0])
            self.__motif_sizes.append(size[0])

    def parse(self):
        self.recover_motifs()
        self.stats_from_log_file()

# Motifs plotter: processes several individual comparisons, and makes a combined plot
#i################################################################################
## since we do not have fatact
#i################################################################################
fatcat_results = {
    "1FXI" : (63, 3.01),
    "1TEN" : (87, 1.9),
    "3HLA" : (79, 2.81),
    "2AZA" : (87, 3.01),
    "1CEW" : (83, 2.44),
    "1CID" : (100, 3.11),
    "1CRL" : (269, 3.55),
    "2SIM" : (286, 3.07),
    "1BGE" : (100, 3.19),
    "1TIE" : (117, 3.05)
}

class Motifs_multiple_comparator:

    def __init__(self, options, ofname_png):
        self.options = options

        self.motifs = []
        self.ofname_png = ofname_png

    def process_alignment(self, odir):

        mp = Comparison_motifs_parser(odir)
        mp.parse()
        self.motifs.append(mp)

    def process_fatcat_entry(self, pdb1):
        mp = Comparison_motifs_parser("irrelevant")
        t = fatcat_results[re.sub(".pdb", "", pdb1) ]
        mp.set_size_lrmsd_values( "fatcat", t[0], t[1] )
        self.motifs.append(mp)

    def plot(self, title):
        plt.title(title)

        # successively add the data for all comparisons to the plot
        for mt in self.motifs:
            color = mt.get_color()
            label_motifs = "%s motifs" % mt.get_aligner()
            #pdb.set_trace()

            plt.axvline(x=mt.get_initial_alignment_size(), color=color, label=mt.get_aligner())
            plt.axhline(y=mt.get_initial_alignment_lrmsd(), color=color)

            plt.scatter(mt.get_motif_sizes(), mt.get_motif_lrmsds(), marker='+', color=color, label=label_motifs)
            for i, label in enumerate(mt.get_recovered_motifs()):
                plt.annotate(label, (mt.get_motif_sizes()[i], mt.get_motif_lrmsds()[i]))

        plt.legend(bbox_to_anchor=(0., 1.02, 1., .102), loc=3, ncol=2, mode="expand", borderaxespad=0.)
        plt.savefig(self.ofname_png, bbox_inches="tight")

        if not self.options.blind:
            plt.show()
        plt.close()

# Project
#i################################################################################
class Structural_motifs_engine:

    def __init__(self, options):
        self.options = options
        self.tuples = []

        # we may use one, two or three aligners
        self.aligners = []
        if self.options.aligner == "kpax"     :
            self.aligners.append("kpax")
        elif self.options.aligner == "apurva" :
            self.aligners.append("apurva")
        # kpax and apurva
        elif self.options.aligner == "two" :
            self.aligners.append("kpax")
            self.aligners.append("apurva")
        # kpax and apurva and fatact
        elif self.options.aligner == "three" :
            self.aligners.append("kpax")
            self.aligners.append("apurva")
            self.aligners.append("fatcat")

        else: sys.exit("Aligner not valid: kpax or apurva or two")

        self.filtration = "cd"
        self.lrmsd_ratio = 0.8
        self.min_motif_size = 10
        self.PD_dist_threshold = 0 # PD distance  threshold

    def load_tuples(self):
        if not self.options.ifname: sys.exit("File not provided: use option -f")
        lines  = open(self.options.ifname, "r").readlines()
        for line in lines:
            if re.search("^#", line): continue
            aux = re.split("\s+", line)
            self.tuples.append(aux)

    def process_two_structures(self, aligner, t):
        # output directory
        ifname1 = t[0]; chain1 = t[1]; ifname2 = t[2]; chain2 = t[3]
        odir = "results/%s/%s-%s--%s-%s" % (aligner, ifname1, chain1, ifname2, chain2)
        if os.path.exists(odir):
            os.system( ("rm %s" % odir) )
        os.system( ("mkdir -p %s" % odir) )

        # run command
        cmd = "%s  --motif-size %s --lrmsd-threshold %s" % (aligner, self.min_motif_size, self.lrmsd_ratio)

        # PDB loader: occupancy policy
        cmd += " --allow-incomplete-chains -p %s" % self.options.occupancy

        # chains
        cmd += " --pdb-file %s/%s --chains %s --pdb-file %s/%s --chains %s --directory-output %s  --module-uid --log" % \
        (self.options.idir, ifname1, chain1, self.options.idir, ifname2, chain2, odir)

        # nb: for CD: PD are identiical, so that we compare the same points of the PD -> dist-threshold = 0
        cmd += " --no-popup"
        if self.filtration == "sfd":
            cmd += " --use-sfd-filtration"

        print(cmd)
        if self.options.dry:
            sys.exit()
        os.system(cmd)

        # list output files
        cmd = "ls %s" % odir
        ofnames = os.popen(cmd).readlines()
        log_fn = find_log_file( odir )
        print("Log file:", log_fn)
        return odir

    # perform all comparisons
    def run(self):
        # list of cases to process: one case <=> one comparison
        self.load_tuples()

        # make sure output directory for plots exists
        if not os.path.exists(self.options.odir_png):
            os.system( ("mkdir -p %s" % self.options.odir_png) )

        # process all cases
        for i in range(0, len(self.tuples)):
            t = self.tuples[i]
            pdb1 = re.sub(".pdb", "", t[0])
            pdb2 = re.sub(".pdb", "", t[2])
            title = "%s-%s" % (pdb1,pdb2)

            ofname_png = "%s/%s-%s-p%s.png" % \
                (self.options.odir_png, pdb1, pdb2, self.options.occupancy)

            mm_comp = Motifs_multiple_comparator(self.options, ofname_png)

            for aligner in self.aligners:

                if aligner == "kpax":
                    odir = self.process_two_structures("sbl-structural-motifs-chains-kpax.exe", self.tuples[i])
                    mm_comp.process_alignment(odir)
                elif aligner == "apurva":
                    odir = self.process_two_structures("sbl-structural-motifs-chains-apurva.exe", self.tuples[i])
                    mm_comp.process_alignment(odir)
                elif aligner == "fatcat":
                    mm_comp.process_fatcat_entry(self.tuples[0][0])

            mm_comp.plot(title)

        # cleanup
        os.system("rm tmp__persistence_diagram.txt tmp__persistence_diagram.plot tmp__persistence_diagram.pdf tmp__disconnectivity_forest.eps tmp__disconnectivity_forest.pdf score_points.txt iterative_alignment_statistics.txt")

#options
#i################################################################################
parser = OptionParser()
parser.add_option("-i", "--input-pdb-dir", dest="idir",  default="pdb", help="Directory containing the PDB files. Default is pdb")
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Input file name, one 4-tuple per line ie (pdbid, chain, pdbid, chain)")
parser.add_option("-d", action="store_true", dest="dry", default=False, help="Dry ie do not run")

parser.add_option("-p", "--occupancy", dest="occupancy",  default="4", help="Occupancy policy for PDB loader -- 1 to 5 as usual")

parser.add_option("-a", "--aligner", dest="aligner",  default="kpax", help="Aligner: kpax, apurva, two (ie kpax+apurva), three (ie kpax+apurva+fatcat)")
parser.add_option("-m", "--min-motif-size", dest="min_motif_size",  default="10", help="Min motif size")
parser.add_option("-l", "--lrmsd-ratio", dest="lrmsd_ratio",  default="0.8", help="lRMSD ratio")
parser.add_option("-P", "--PD-dist-threshold", dest="ps_dist_threshold",  default="0.8", help="PD distance threshold")

parser.add_option("-b", action="store_true", dest="blind", default=False, help="Blind ie do not show result")
parser.add_option("-o", "--output-png-dir", dest="odir_png",  default="png", help="Output dir for png plots")

(options, args) = parser.parse_args()
proj = Structural_motifs_engine(options)
proj.run()
