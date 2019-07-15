#! /usr/bin/python3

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


#options
#i################################################################################
options_map = {
    "molecule_mode": "proteins",
    "odir_root": "results"
}

parser = OptionParser()
parser.add_option("-i", "--input-pdb-dir", dest="idir",  default="pdb", help="Directory containing the PDB files. Deifault is pdb")
parser.add_option("-f", "--file", dest="ifn_list", metavar="FILE", help="Input file name, one 4-tuple per line ie (pdbid, chain, pdbid, chain)")



#parser.add_option("-a", "--aligner", dest="aligner",  default="kpax", help="Aligner: kpax, apurva, two (ie kpax+apurva), three (ie kpax+apurva+fatcat)")
parser.add_option("-M", "--mode", dest="mode",  default="kpax", help="conformations,  proteins-kpax, proteins-apurva, proteins-two (ie kpax+apurva), proteins-three (ie kpax+apurva+fatcat)")

parser.add_option("-D", "--use-sfd", action="store_true", dest="use_sfd", default=False, help="Use space filling diagram")
parser.add_option("-p", "--occupancy", dest="occupancy",  default="4", help="Occupancy policy for PDB loader -- 1 to 5 as usual")
parser.add_option("-s", "--show-diagrams", action="store_true", dest="show_diagrams", default=False, help="Display-show  the diagrams")

parser.add_option("-v", "--verbose", action="store_true", dest="verbose", default=False, help="Verbose")
parser.add_option("-d", action="store_true", dest="dry", default=False, help="Dry ie do not run")


parser.add_option("-m", "--min-motif-size", dest="min_motif_size",  default="10", help="Min motif size")
parser.add_option("-l", "--lrmsd-ratio", dest="lrmsd_ratio",  default="0.8", help="lRMSD ratio")
parser.add_option("-P", "--PD-dist-threshold", dest="pd_dist_threshold",  default="0.8", help="PD distance threshold")

parser.add_option("-o", "--output-dir", dest="odir_root",  default="results", help="Output dir for results files and plots")

# 2. Map of options chosen by the user
(options, args) = parser.parse_args()
options_map = vars(options)

# 3. Update of the default DS
smgo = Structural_motifs_general_options()
smgo.update(options_map)

# 4. Compute
#smo = Structural_motifs_general_options()
#smo.set_options(smgo)

computer = Structural_motifs_computer_for_list(smgo, options.idir, options.ifn_list)
computer.run()
print(str(computer))

# parse
sms = Structural_motifs_sets(computer.get_res_triples())

# plot
ren = Structural_motifs_renderer(computer.get_res_triples())
ren.render_pairwise_comparison_one_aligner(cmp.get_res_triples()[0])


# pass all as aligner
render_aggregate_scatter_plot(cmp.get_res_triples())

# ../python/sbl-structural-motifs-computer.py -i fatcat2003 -f fatcat2003/fatcat2003-small.txt
