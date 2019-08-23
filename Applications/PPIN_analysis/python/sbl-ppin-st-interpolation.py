#! /usr/bin/python3

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess

from SBL import SBL_PPIN_analysis
from SBL_PPIN_analysis import *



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
parser = OptionParser()


parser.add_option("-g", "--ppi-graph", dest="ifn_ppi_graph", metavar="FILE", help="PPIN graph -- pairs of vertx ids???")
parser.add_option("-s", "--sources", dest="ifn_sources", metavar="FILE", help="File listing the sources")
parser.add_option("-t", "--targets", dest="ifn_targets", metavar="FILE", help="File listing the sources")
parser.add_option("-o", "--odir", dest="odir_main", metavar="FILE", default=".", help="Output directory for step one")
parser.add_option("-r", "--restart-proba", dest="restart_proba",  default="0.3", help="Restart proba for the markov chain")

parser.add_option("-T", "--time-to-hit", dest="time_to_hit", action="store_true", default=False, help="Compute ave hitting times")

parser.add_option("-m", "--mode", dest="sym_mode", default="ST",  help="Symmetry mode: ST, TS, or ST-TS")

parser.add_option("-l", "--logscale", dest="logscale", action="store_true", default=False, help="Plot the y-axis of the results in log scale")



parser.add_option("-1", "--step-one", action="store_true", dest="step_one", default=False, help="Perform step 1: Generate the Markov chains")
parser.add_option("-2", "--step-two", action="store_true", dest="step_two", default=False, help="Perform step 2: Generate the hitting vectors")
parser.add_option("-3", "--step-three", action="store_true", dest="step_three", default=False, help="Perform step 3: Parse and plot the results")

parser.add_option("-d", "--dry", dest="dry", action="store_true", default=False, help="Dry run: just dumps the commands")
parser.add_option("-v", "--verbose", action="store_true", dest="verbose", default=False, help="Turn on verbose output")


(options, args) = parser.parse_args()
options_map = vars(options)

# Create and update general otpions from those of the command line
pgo = PPIN_general_options()
pgo.update_options_map(options_map)

proj = PPIN_analysis(pgo)
proj.run()
