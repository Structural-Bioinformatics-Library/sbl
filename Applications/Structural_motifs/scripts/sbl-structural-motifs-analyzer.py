#! /usr/bin/env python3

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


# Use as
# ./sbl-structural-motifs-analyzer.py -d results/kpax/1TEN.pdb-A--3HHR.pdb-B


import pdb
import re  #regular expressions
import sys #misc system
import os
import argparse
import subprocess

from SBL.PALSE import *

from SBL.Structural_motifs import *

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




# Project
#i################################################################################
class Structural_motifs_analyzer:

    def __init__(self, options):
        self.options = options
        self.motifs = []

    def symmetric_difference_lists(self, list1, list2, msg=""):
        a = sorted(list(set(list1) - set(list2)))
        b = sorted(list(set(list1) & set(list2)))
        c = sorted(list(set(list2) - set(list1)))

        print( ("\n[%s] Symmetric differences, sizes %d %d %d\n" % (msg, len(a), len(b), len(c))) )
        print("Symmetric differences, items:")
        print("A minus B:", a)
        print("A intersection B:", b)
        print("B minus A", c)


    def study_motif(self, motifid):
        pm = Structural_motifs_parser(self.options.idir)
        pm.load_persistent_motifs()
        pm.dump_stats()
        #        self.motifs.append(pm)

        motif1_mol1 = []; motif1_mol2 = []

        (motif1_mol1, motif1_mol2) = pm.get_motif_resids( motifid )
        r = pm.get_motif_lrmsd(motifid)

        print("Motif size and lRMSD:", len(motif1_mol1), r)

    def compare_motifs(self):
        pm = Structural_motifs_parser(self.options.idir)
        pm.load_persistent_motifs()
        pm.dump_stats()
        #        self.motifs.append(pm)

        motif1_mol1 = []; motif1_mol2 = []
        motif2_mol1 = []; motif2_mol2 = []
        if self.options.motif_id1:
            (motif1_mol1, motif1_mol2) = pm.get_motif_resids( int(self.options.motif_id1) )

        if self.options.motif_id2:
            (motif2_mol1, motif2_mol2) = pm.get_motif_resids( int(self.options.motif_id2) )

        if self.options.motif_id1 and self.options.motif_id2:
            self.symmetric_difference_lists(motif1_mol1, motif2_mol1, "molecule1") # comparison in molecule 1
            self.symmetric_difference_lists(motif1_mol2, motif2_mol2, "molecule2") # comparison in molecule 2

    def plots(self):
        pdb1_pdb2 =  "unk-unk"
        # extract pdf files from the log file, line Running bla bla
        log_txt = sblpyt.find_file_in_output_directory("__log.txt", self.options.idir)
        lines = open(log_txt).readlines()

        for line in lines:
            if not re.search("Running:", line.rstrip()):
                continue
            print(line)
            aux = re.findall("([\w]+)\.pdb", line.rstrip())
            if not len(aux)==2:
                print(line)
                sys.exit("We need 2 PDB filenames in the previous line")
            pdb1_pdb2 = aux[0] + "_" + aux[1]

        # find out aligner from the xml file containing persistent motifs
        aligner = "Unknown"
        aligner_re = re.compile("-([\w]+)__persistent_motifs.xml")
        if self.options.idir:
            xml_pm = sblpyt.find_file_in_output_directory("persistent_motifs.xml", self.options.idir)
            rem = aligner_re.search(xml_pm)
            if rem:
                aligner = rem.group(1)

            rt = Structural_motifs_res_triple(aligner, pdb1_pdb2, self.options.idir)
            # ren = Structural_motifs_renderer( rt )        # ren = Structural_motifs_renderer( rt )
            Structural_motifs_renderer.render_pairwise_comparison_one_aligner( rt )

        dot1 = sblpyt.find_file_in_output_directory("hasse_diagram_one.dot", self.options.idir)
        dot1_pdf = re.sub(".dot", ".pdf", dot1)
        cmd1 = "dot %s -Tpdf -o %s" % (dot1, dot1_pdf)

        dot2 = sblpyt.find_file_in_output_directory("hasse_diagram_two.dot", self.options.idir)
        dot2_pdf = re.sub(".dot", ".pdf", dot2)
        cmd2 = "dot %s -Tpdf -o %s" % (dot2, dot2_pdf)

        print("Generating the Hasse diagrams " + dot1_pdf + " and " + dot2_pdf)
        os.system(cmd1)
        os.system(cmd2)

    def run(self):
        if self.options.plots:
            self.plots()

        if self.options.motif_id1 and self.options.motif_id2:
            self.compare_motifs()

        if self.options.motif_id1:
            self.study_motif(int(self.options.motif_id1))

#options
#i################################################################################
parser = argparse.ArgumentParser(description='My parser')

parser.add_argument("-p", "--plots", action="store_true", dest="plots", default=False, help="Perform plots")
parser.add_argument("-d", "--idir", dest="idir", metavar="FILE", help="Directory containing the results of a calculation")

parser.add_argument("-m", "--motif_id1", dest="motif_id1",  help="Motif id 1 to get the resids in that motif")
parser.add_argument("-n", "--motif_id2", dest="motif_id2",  help="Motif id 2 to get the resids in that motif")

options = parser.parse_args()
proj = Structural_motifs_analyzer(options)
proj.run()
