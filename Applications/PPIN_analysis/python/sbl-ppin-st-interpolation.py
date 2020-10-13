#! /usr/bin/python3

import pdb
import re  #regular expressions
import sys #misc system
import os
#from optparse import OptionParser
from argparse import ArgumentParser
import subprocess

from SBL import SBL_PPIN_experiment, SBL_PPIN_experiment_analysis
from SBL_PPIN_experiment import *
from SBL_PPIN_experiment_analysis import *



# Output: data files.
# --    hit-scores-all-sorted.txt
# --    hit-probabilities-all-sorted.txt

# Output: plots.
# -- hit-vectors-cumulated.png: the normalization vector curve. Plot of hit vector values cumulated for the set of target S=V[G] minus T.
# -- hit-probability-vectors.png: hit vector of probabilities for vertices in S. One curve with t vertices for each source.
# -- hit-score-vectors.png: hit vector of scores for vertices in S. One curve with t vertices for each source.
# --  hit-scores-all-sorted.png: plot of the second data file, ie normalized, by decreasing value (S x T values) one score for each pair (s,t).



#options
#i################################################################################
parser = ArgumentParser()


parser.add_argument("-g", "--ppi-graph", dest="ifn_ppi_graph", metavar="FILE", help="PPIN graph -- pairs of vertx ids???")
parser.add_argument("-s", "--sources", dest="ifn_sources", metavar="FILE", help="File listing the sources")
parser.add_argument("-p", "--pathways", dest="idn_pathways", metavar="DIR", help="Directory containing the pathway files")
parser.add_argument("-t", "--targets", dest="ifn_targets", metavar="FILE", help="File listing the sources")
parser.add_argument("-o", "--odir", dest="odir_main", metavar="DIR", default=".", help="Output directory for step one")
parser.add_argument("-r", "--restart-proba", dest="restart_proba", metavar="N", nargs="+", type=float,  default=[0.3], help="Restart proba for the markov chain")

parser.add_argument("-T", "--time-to-hit", dest="time_to_hit", action="store_true", default=False, help="Compute ave hitting times")

parser.add_argument("-m", "--mode", dest="sym_mode", nargs="+", default=["ST"],  help="Symmetry modes to be run (options: ST / TS)")

parser.add_argument("-l", "--logscale", dest="logscale", action="store_true", default=False, help="Plot the y-axis of the results in log scale")



parser.add_argument("-1", "--step-one", action="store_true", dest="step_one", default=False, help="Perform step 1: Generate the Markov chains")
parser.add_argument("-2", "--step-two", action="store_true", dest="step_two", default=False, help="Perform step 2: Generate the hitting vectors")
parser.add_argument("-3", "--step-three", action="store_true", dest="step_three", default=False, help="Perform step 3: Parse and plot the results")

parser.add_argument("-d", "--dry", dest="dry", action="store_true", default=False, help="Dry run: just dumps the commands")
parser.add_argument("-v", "--verbose", action="store_true", dest="verbose", default=False, help="Turn on verbose output")


args = parser.parse_args()
options_map = vars(args)

# Create and update general otpions from those of the command line
pgo = PPIN_general_options()
pgo.update_options_map(options_map)

proj = PPIN_analysis(pgo)
proj.run()
