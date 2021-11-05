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

    def run(self):

        mp = Structural_motifs_parser(self.options.idir)
        mp.load_motifs()
        mp.dump_stats()
        self.motifs.append(mp)

        motif1_mol1 = []; motif1_mol2 = []
        motif2_mol1 = []; motif2_mol2 = []
        if self.options.motif_id1:
            (motif1_mol1, motif1_mol2) = mp.get_resids_in_motif( int(self.options.motif_id1) )

        if self.options.motif_id2:
            (motif2_mol1, motif2_mol2) = mp.get_resids_in_motif( int(self.options.motif_id2) )


        if self.options.motif_id1 and self.options.motif_id2:
            self.symmetric_difference_lists(motif1_mol1, motif2_mol1, "molecule1") # comparison in molecule 1
            self.symmetric_difference_lists(motif1_mol2, motif2_mol2, "molecule2") # comparison in molecule 2


#options
#i################################################################################
parser = OptionParser()
parser.add_option("-d", "--idir", dest="idir", metavar="FILE", help="Directory containing the results of a calculation")

parser.add_option("-m", "--motif_id1", dest="motif_id1",  help="Motif id 1 to get the resids in that motif")
parser.add_option("-n", "--motif_id2", dest="motif_id2",  help="Motif id 2 to get the resids in that motif")


(options, args) = parser.parse_args()
proj = Structural_motifs_analyzer(options)
proj.run()
