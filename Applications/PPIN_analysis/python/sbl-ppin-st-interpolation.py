#! /usr/bin/python3

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import shutil
import time
from pathlib import Path

from SBL import SBL_PPIN_st_statistics
# from SBL_PPIN_st_statistics import SBL_PPIN_st_statistics sblppinstats
from SBL_PPIN_st_statistics import *

## Accessing environment variable
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

# Output: data files.
# --    hit-scores-all-sorted.txt
# --    hit-probabilities-all-sorted.txt

# Output: plots.
# -- hit-vectors-cumulated.png: the normalization vector curve. Plot of hit vector values cumulated for the set of target S=V[G] minus T.
# -- hit-probability-vectors.png: hit vector of probabilities for vertices in S. One curve with t vertices for each source.
# -- hit-score-vectors.png: hit vector of scores for vertices in S. One curve with t vertices for each source.
# --  hit-scores-all-sorted.png: plot of the second data file, ie normalized, by decreasing value (S x T values) one score for each pair (s,t).

#i################################################################################
# Statistics
#i################################################################################

#i################################################################################
# Project
#i################################################################################
class Project:

    def __init__(self, options):
        self.options = options

        # Finding path to executables
        self.exe1 = shutil.which("sbl-ppin-st-Markov-transition-matrix.exe")
        self.exe2 = shutil.which("sbl-ppin-st-hit-vectors.exe")
        self.exe3 = shutil.which("sbl-ppin-st-interpolation-visu.py")

        # Verifying obligatory input
        assert self.options.ifn_ppi_graph is not None, "\n\n\nMust specify the PPIN graph.\n Use [-h] for help\n\n"
        assert self.options.ifn_sources is not None, "\n\n\nMust specify the source proteins file.\n Use [-h] for help\n\n"
        assert self.options.ifn_targets is not None, "\n\n\nMust specify the target proteins file.\n Use [-h] for help\n\n"

        # if the steps are not specified run all steps
        if not (self.options.step1 or self.options.step2 or self.options.step3) :
            self.options.step1 = True
            self.options.step2 = True
            self.options.step3 = True

    # First step
    def run_step1_generate_matrix(self):

        assert self.exe1 is not None, "\n\nsbl-ppin-st-Markov-transition-matrix.exe not found"

        # Assemble command
        cmd = "%s -g %s -s %s -t %s -r %s -o %s" %\
            (self.exe1,
             self.options.ifn_ppi_graph,
             self.options.ifn_sources,
             self.options.ifn_targets,
             self.options.restart_proba,
             self.options.odir)

        # Print beginning time
        print("\nExecuting step 1...")
        print(time.strftime("%m/%d/%Y, %H:%M:%S\n", time.localtime()))
        if self.options.verbose :
            print("cmd: $ %s\n" % cmd)

        # Run step 1 -- if not in dry mode
        if self.options.dry: return
        os.system(cmd)

        # Print finish time
        print(time.strftime("%m/%d/%Y, %H:%M:%S", time.localtime()))
        print("Step 1, done!\n")



    # Assemble the output directory name as a function of the input files
    # Nb: must match that from Application_manager_Markov_transition_matrix_blind.cpp
    def assemble_iodir(self):
        iodir = "%s/%s_%s_%s_r%.2f" % \
                (self.options.odir,
                 Path(self.options.ifn_ppi_graph).resolve().stem,
                 Path(self.options.ifn_sources).resolve().stem,
                 Path(self.options.ifn_targets).resolve().stem,
                 float(self.options.restart_proba))
        return iodir

    # Second step
    def run_step2_generate_hitting_vectors(self):

        assert self.exe2 is not None, "\n\nsbl-ppin-st-hit-vectors.exe not found"

        # Assemble iodir; check existence -- cannot continue w/o the directory
        iodir = self.assemble_iodir()
        assert os.path.exists(iodir), "\n\n\nCouldn't find directory:\n%s\n\n" % iodir

        # Assemble command
        # Use grep to avoid verbose when calculating the distributions with MARMOTE
        cmd = "%s -i %s -o %s | grep Status" % (self.exe2, iodir, iodir)

        # Print beginning time
        print("\nExecuting step 2...")
        print(time.strftime("%m/%d/%Y, %H:%M:%S\n", time.localtime()))
        if self.options.verbose :
            print("cmd: $ %s\n" % cmd)

        # Run step 2 -- if not in dry mode
        if self.options.dry: return
        os.system(cmd)

        # Print finish time
        print(time.strftime("\n%m/%d/%Y, %H:%M:%S", time.localtime()))
        print("Step 2, done!\n")


    # Third step
    def run_step3_parse_results(self):

        #assert self.exe3 is not None, "\n\nsbl-ppin-st-interpolation-visu.py not found"
        #print("Using ",self.exe3)
        self.exe3 = "../python/sbl-ppin-st-interpolation-visu.py"

        # Assemble iodir; check existence -- cannot continue w/o the directory
        iodir = self.assemble_iodir()
        assert os.path.exists(iodir), "\n\n\nCouldn't find directory:\n%s\n\n" % iodir

        # proj = SBL_PPIN_st_statistics(options.idir, options.odir, options.logscale, options.show)
        logscale = False; show = False
        proj = SBL_PPIN_st_statistics(iodir, iodir, logscale, show)
        proj.run_stats_plots()

        # # # Assemble command
        # cmd = "%s -i %s -o %s" % (self.exe3, iodir, iodir)
        # # # Print beginning time
        # pdb.set_trace()
        # print("Executing step 3...")
        # print(time.strftime("%m/%d/%Y, %H:%M:%S\n", time.localtime()))
        # if self.options.verbose :
        #     print("cmd: $ %s\n" % cmd)


        # Run step 3 -- if not in dry mode
        if self.options.dry: return
        #os.system(cmd)

        # Display results
        hit_scores_file = "%s/hit-scores-all-sorted.txt" % iodir
        print("Top 10 rank (normalized) from hit-scores-all-sorted.txt:")
        os.system( ("head -n 10 %s" % hit_scores_file) )


        # Print finish time
        # print(time.strftime("\n%m/%d/%Y, %H:%M:%S", time.localtime()))
        # print("Step 3, done!\n")



    def run(self):
        if self.options.step1 :
            if not os.path.exists(self.options.odir):
                cmd = "mkdir -p %s" % self.options.odir
                print("Creating directory ",cmd)
                os.system( cmd )

            if self.options.ifn_ppi_graph and self.options.ifn_sources and self.options.ifn_targets:
                self.run_step1_generate_matrix()

        if self.options.step2 :
            if self.options.ifn_ppi_graph and self.options.ifn_sources and self.options.ifn_targets:
                self.run_step2_generate_hitting_vectors()

        if self.options.step3 :
            if self.options.ifn_ppi_graph and self.options.ifn_sources and self.options.ifn_targets:
                self.run_step3_parse_results()





#options
#i################################################################################
parser = OptionParser()
#parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Process one file")
#parser.add_option("-a", action="store_true", dest="action", default=False, help="Performa action")

parser.add_option("-g", "--ppi-graph", dest="ifn_ppi_graph", metavar="FILE", help="PPIN graph -- pairs of vertx ids???")
parser.add_option("-s", "--sources", dest="ifn_sources", metavar="FILE", help="File listing the sources")
parser.add_option("-t", "--targets", dest="ifn_targets", metavar="FILE", help="File listing the sources")
parser.add_option("-o", "--odir", dest="odir", metavar="FILE", default=".", help="Output directory for step one")
parser.add_option("-r", "--restart-proba", dest="restart_proba",  default="0.3", help="Restart proba for the markov chain")

parser.add_option("-l", "--logscale", dest="logscale", action="store_true", default=False, help="Plot the y-axis of the results in log scale")

parser.add_option("-d", "--dry", dest="dry", action="store_true", default=False, help="Dry run: just dumps the commands")

parser.add_option("-1", "--step-one", action="store_true", dest="step1", default=False, help="Perform step 1: Generate the Markov chains")
parser.add_option("-2", "--step-two", action="store_true", dest="step2", default=False, help="Perform step 2: Generate the hitting vectors")
parser.add_option("-3", "--step-three", action="store_true", dest="step3", default=False, help="Perform step 3: Parse and plot the results")

parser.add_option("-v", "--verbose", action="store_true", dest="verbose", default=False, help="Turn on verbose output")


(options, args) = parser.parse_args()

proj = Project(options)
proj.run()
