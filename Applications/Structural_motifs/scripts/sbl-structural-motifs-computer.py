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


# Generating results in current dir
# ./sbl-structural-motifs-computer.py -i ../../demos/fatcat-2003-pdb-files -f ../../demos/fatcat-2003-pdb-files/list-pairs-of-structures--fatcat-2003.txt -a three
# ./sbl-structural-motifs-computer.py -i ../../demos/fatcat-2003-pdb-files -f ../../demos/fatcat-2003-pdb-files/misc.txt -a three

# Generating results elsewhere
# ./sbl-structural-motifs-computer.py -i ../../demos/fatcat-2003-pdb-files -f ../../demos/fatcat-2003-pdb-files/list-pairs-of-structures--fatcat-2003.txt -a three -o ~/sbl-prod/sm/results-fatcat
# ./sbl-structural-motifs-computer.py -i ../../demos/fatcat-2003-pdb-files -f ../../demos/fatcat-2003-pdb-files/misc.txt -a three -o ~/sbl-prod/sm/results


import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess

from SBL.PALSE import *

from SBL.Structural_motifs import *

import argparse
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

class Project:

    def __init__(self, options):
        self.options = options
        self.run()

    def run(self):

        # 3. Update of the default DS
        smgo = Structural_motifs_general_options()
        smgo.update_options(self.options)

        # 4. Compute
        #smo = Structural_motifs_general_options()
        #smo.set_options(smgo)
        computer = Structural_motifs_computer_for_list(smgo)
        computer.run()
        print(str(computer))

        # parse
        sms = Structural_motifs_sets(computer.get_res_triples())

        # plot
        ren = Structural_motifs_renderer(computer.get_res_triples())
        ren.render_pairwise_comparison_one_aligner(computer.get_res_triples()[0])

        # pass all as aligner
        #render_aggregate_scatter_plot(computer.get_res_triples())
        # ../python3/sbl-structural-motifs-computer.py -i fatcat2003 -f fatcat2003/fatcat2003-small.txt


#options
#i################################################################################

parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-i", "--input-dir", dest="input_dir",  default="pdb", help="Directory containing the PDB files. Deifault is pdb")
parser.add_argument("-f", "--file", dest="input_list", metavar="FILE", help="Input file name, one 4-tuple per line ie (pdbid, chain, pdbid, chain)")



#parser.add_argument("-a", "--aligner", dest="aligner",  default="kpax", help="Aligner: kpax, apurva, two (ie kpax+apurva), three (ie kpax+apurva+fatcat)")
parser.add_argument("-M", "--mode", dest="mode",  default="proteins-kpax", help="conformations,  proteins-kpax, proteins-apurva, proteins-two (ie kpax+apurva), proteins-three (ie kpax+apurva+fatcat)")

parser.add_argument("-D", "--use-sfd", action="store_true", dest="use_sfd", default=False, help="Use space filling diagram")
parser.add_argument("-p", "--occupancy-policy", dest="occupancy_policy",  default="3", help="Occupancy policy for PDB loader -- 1=all, 2=none, 3=max (default), 4=min")
parser.add_argument("-s", "--show-diagrams", action="store_true", dest="show_diagrams", default=False, help="Display-show  the diagrams")

parser.add_argument("-v", "--verbose", action="store_true", dest="verbose", default=False, help="Verbose")
parser.add_argument("-d", action="store_true", dest="dry", default=False, help="Dry ie do not run")


parser.add_argument("-m", "--min-motif-size", dest="min_motif_size",  default="10", help="Min motif size")
parser.add_argument("-l", "--lrmsd-ratio", dest="lrmsd_ratio",  default="0.8", help="lRMSD ratio")
parser.add_argument("-P", "--PD-dist-threshold", dest="pd_dist_threshold",  default="0.8", help="PD distance threshold")

parser.add_argument("-o", "--output-dir", dest="odir_root",  default="results", help="Output dir for results files and plots")


options = parser.parse_args()
# https://docs.python.org/3/library/argparse.html
options = vars(options) # conversion to dictionary
proj   = Project(options)
proj.run()
