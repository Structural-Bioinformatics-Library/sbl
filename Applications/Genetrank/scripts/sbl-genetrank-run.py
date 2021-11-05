#! /usr/bin/env python3

import pdb
import re  #regular expressions
import sys #misc system
import os
#from optparse import OptionParser
from argparse import ArgumentParser
import subprocess

from SBL import SBL_Genetrank_application
from SBL_Genetrank_application import Genetrank_application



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


parser.add_argument("-g", "--ppi-graph", dest="ifn_ppi_graph", metavar="FILE", help="PPIN graph -- tab-separated list of interactions with floating point weights", required=True)
parser.add_argument("-s", "--sources", dest="ifn_sources", metavar="FILE", help="File listing the sources", required=True)
parser.add_argument("-p", "--pathways", dest="idn_pathways", metavar="DIR", help="Directory containing the pathway files", required=True)
parser.add_argument("-t", "--targets", dest="ifn_targets", metavar="FILE", help="File listing the sources", required=True)
parser.add_argument("-o", "--odir", dest="odir_main", metavar="DIR", default=".", help="Output directory for step one", required=True)
parser.add_argument("-r", "--restart-proba", dest="restart_proba", metavar="N", nargs="+", type=float,  default=[0.3], help="Restart proba for the markov chain", required=True)

parser.add_argument('-f', '--logFC_logCPM', dest='logFC_logCPM_file', metavar='FILE', default=None, help='The file containing the tab-separated information of logFC + logCPM for each gene')
parser.add_argument('--validated_sources', dest='validated_sources', metavar='[Protein_id]', nargs='+', type=str, default=None, help='List of validated genes to get individual radar plots for')

parser.add_argument("-T", "--time-to-hit", dest="time_to_hit", action="store_true", default=False, help="Compute average hitting times")

parser.add_argument("-v", "--verbose", action="store_true", dest="verbose", default=False, help="Turn on verbose output")

parser.add_argument("-m", "--mode", dest="sym_mode", nargs="+", default=["XP", "PX"],  help="Symmetry modes to be run (options: XP / PX)")

parser.add_argument("-l", "--logscale", dest="logscale", action="store_true", default=False, help="Plot the y-axis of the results in log scale")

parser.add_argument("--steps", dest="steps", nargs="+", default=[1, 2, 3, 4, 5], type=int, help="The steps that should be run (1, 2, ..., 5)")

parser.add_argument("-d", "--dry", dest="dry", action="store_true", default=False, help="Dry run: just dumps the commands")


args = parser.parse_args()

app = Genetrank_application(args.odir_main, directions=args.sym_mode, steps=args.steps, logFC_logCPM_file=args.logFC_logCPM_file, validated_sources=args.validated_sources)

# Define inputs
app.add_ppin_file(args.ifn_ppi_graph)
app.add_sources_file(args.ifn_sources)
app.add_targets_file(args.ifn_targets)
app.add_pathways_dir(args.idn_pathways)
for restart_probability in args.restart_proba:
    app.add_restart_probability(restart_probability)

# Build simulation objects
app.generate_inputs()
app.instantiate_simulations()

# Run
app.run_simulations()
