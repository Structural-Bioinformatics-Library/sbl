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

# Class handling the options used by sbl-appli.exe, and passed from the command line
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
class PPIN_general_options:

    # Map of default options: names of attribues should match those of the command line
    def __init__(self):
        self.options_map = {
            "ifn_ppi_graph" : None,
            "ifn_sources": None,
            "ifn_targets": None,
            "odir": None,
            "restart_proba": None,
            "sym_mode": "ST",
            "mode": "ST",
            "logscale": False,
            "step_one": False,
            "step_two": False,
            "step_three": False,
            "dry": False,
            "verbose": False
        }



    # todo: try catch
    def get(self, key):
        if key in self.options_map.keys():
            return self.options_map[key]
        else:
            print( ("Unknown key %s" % key) )
            sys.exit()

    def set(self, key, value):
        if key in self.options_map.keys():
            self.options_map[key] = value
        else:
            print( ("Unknown key %s" % key) )
            sys.exit()

    # Options passed from the command line; make sure no new options are provided
    def update_options(self, options_map):

        # Checking options
        old_keys = set(self.options_map.keys())
        new_keys = set(options_map.keys())

        if len(list(new_keys - old_keys)):
            print( "New options introduced, exiting:", new_keys-old_keys )
            sys.exit()

        # Update values and check that no keys were introduced
        self.options_map.update( options_map )

        # Verifying obligatory input
        if self.get("ifn_ppi_graph") is  None: sys.exit("\n\n\nMust specify the PPIN graph.\n Use [-h] for help\n\n")
        if self.get("ifn_sources")  is None: sys.exit("\n\n\nMust specify the source proteins file.\n Use [-h] for help\n\n")
        if self.get("ifn_targets") is None: sys.exit("\n\n\nMust specify the target proteins file.\n Use [-h] for help\n\n")

        # if the steps are not specified run all steps
        if not (self.options_map.get("step_one") or self.options_map.get("step_two")  or self.options_map.get("step_three")):
            self.options_map.set("step_one", True)
            self.options_map.set("step_two", True)
            self.options_map.set("step_three", True)

    def prepare_input_output_directories(self):
        return

#i################################################################################
# Project
#i################################################################################
class Project:

    def __init__(self, options_map):
        self.options_map = options_map

        # Finding path to executables
        self.exe1 = shutil.which("sbl-ppin-st-Markov-transition-matrix.exe")
        assert self.exe1 is not None, "\n\nsbl-ppin-st-Markov-transition-matrix.exe not found"

        self.exe2 = shutil.which("sbl-ppin-st-hit-vectors.exe")
        assert self.exe2 is not None, "\n\nsbl-ppin-st-hit-vectors.exe not found"

        self.exe3 = shutil.which("sbl-ppin-st-interpolation-visu.py")
        assert self.exe3 is not None, "\n\nsbl-ppin-st-interpolation-visu.py  not found"

        # Set as a function of the tag ST, TS, or ST-TS passed
        self.ifn_sources = None
        self.ifn_targets = None
        self.odirs_mode = set() # output directories: two of them  for mode ST-TS

        # For step 3
        self.logscale = False; self.show = False

    # Symmetry tag decides which is source and which is target
    def set_sources_targets(self, sym_tag):
        if sym_tag == "ST":
                self.ifn_sources = self.options_map.get("ifn_sources")
                self.ifn_targets = self.options_map.get("ifn_targets")
        elif sym_tag == "TS":
                self.ifn_sources = self.options_map.get("ifn_targets")
                self.ifn_targets = self.options_map.get("ifn_sources")
        else:
                sys.exit( ("Mode must be ST for SourceTarget or TS; got instead %s" % sym_tag) )

    # Assemble the output directory name as a function of the input files
    # Nb1: must match that from Application_manager_Markov_transition_matrix_blind.cpp
    # Nb2: we do not use the sym_tag, since the ordering of files (sources, targets) give the info
    def assemble_iodir(self):
        iodir = "%s/%s_%s_%s_r%.2f" % \
                (self.options_map.get("odir"),
                 Path(self.options_map.get("ifn_ppi_graph")).resolve().stem,
                 Path(self.ifn_sources).resolve().stem,
                 Path(self.ifn_targets).resolve().stem,
                 float(self.options_map.get("restart_proba")))
        return iodir

    # First step
    def run_step1_generate_matrix(self, sym_tag):

        # Assemble command
        cmd = "%s -g %s -s %s -t %s -r %s -o %s" %\
            (self.exe1,
             self.options_map.get("ifn_ppi_graph"),
             self.ifn_sources,
             self.ifn_targets,
             self.options_map.get("restart_proba"),
             self.options_map.get("odir"))

        # Print beginning time
        print("\nExecuting step 1...")
        print(time.strftime("%m/%d/%Y, %H:%M:%S\n", time.localtime()))
        if self.options_map.get("verbose") :
            print("cmd: $ %s\n" % cmd)

        # Run step 1 -- if not in dry mode
        if not self.options_map.get("dry"):
            os.system(cmd)

        # todo check
        iodir = self.assemble_iodir()
        self.odirs_mode.add(iodir)

        # Print finish time
        print(time.strftime("%m/%d/%Y, %H:%M:%S", time.localtime()))
        print("Step 1, done!\n")





    # Second step
    def run_step2_generate_hitting_vectors(self, sym_tag):

        # Assemble iodir; check existence -- cannot continue w/o the directory
        iodir = self.assemble_iodir()
        assert os.path.exists(iodir), "\n\n\nCouldn't find directory:\n%s\n\n" % iodir
        self.odirs_mode.add(iodir)

        # Assemble command
        # Use grep to avoid verbose when calculating the distributions with MARMOTE
        cmd = "%s -i %s -o %s | grep Status" % (self.exe2, iodir, iodir)

        # Print beginning time
        print("\nExecuting step 2...")
        print(time.strftime("%m/%d/%Y, %H:%M:%S\n", time.localtime()))
        if self.options_map.get("verbose") :
            print("cmd: $ %s\n" % cmd)

        # Run step 2 -- if not in dry mode
        if self.options_map.get("dry"): return
        os.system(cmd)

        # Print finish time
        print(time.strftime("\n%m/%d/%Y, %H:%M:%S", time.localtime()))
        print("Step 2, done!\n")


    # Third step
    # todo: mode st-ts needs both ways
    def run_step3_parse_results(self, sym_tag):



        # Assemble iodir; check existence -- cannot continue w/o the directory
        iodir = self.assemble_iodir()
        assert os.path.exists(iodir), "\n\n\nCouldn't find directory:\n%s\n\n" % iodir
        self.odirs_mode.add(iodir)

        #assert self.exe3 is not None, "\n\nsbl-ppin-st-interpolation-visu.py not found"
        #print("Using ",self.exe3)
        self.exe3 = "../python/sbl-ppin-st-interpolation-visu.py"

        proj = SBL_PPIN_st_statistics(iodir, iodir, self.logscale, self.show)
        proj.run_stats_plots()

        # Run step 3 -- if not in dry mode
        if self.options_map.get("dry"): return
        #os.system(cmd)

        # Display results
        hit_scores_file = "%s/hit-scores-all-sorted.txt" % iodir
        print("Top 10 rank (normalized) from hit-scores-all-sorted.txt:")
        os.system( ("head -n 10 %s" % hit_scores_file) )


        # Print finish time
        # print(time.strftime("\n%m/%d/%Y, %H:%M:%S", time.localtime()))
        # print("Step 3, done!\n")


    # Run for mode ST or TS
    def run_one_mode(self, sym_tag):
        self.set_sources_targets(sym_tag)

        if not (self.options_map.get("ifn_ppi_graph") or self.options_map.get("ifn_sources") or self.options_map.get("ifn_targets")):
             sys.exit("Make sure to specify ppi_graph, sources, targets. exiting")

        # Markov chains
        if self.options_map.get("step_one") :
            if not os.path.exists(self.options_map.get("odir")):
                cmd = "mkdir -p %s" % self.options_map.get("odir")
                print("Creating directory ",cmd)
                os.system( cmd )

            self.run_step1_generate_matrix(sym_tag)

        # Calculation
        if self.options_map.get("step_two") :
                self.run_step2_generate_hitting_vectors(sym_tag)

        # Stats
        if self.options_map.get("step_three") :
                self.run_step3_parse_results(sym_tag)

 # todo: add sym_tag everywhere
    def run(self):

        if self.options_map.get("sym_mode") == "ST":
            self.run_one_mode("ST")
        elif self.options_map.get("sym_mode") == "TS":
            self.run_one_mode("TS")
        elif self.options_map.get("sym_mode") == "ST-TS":
            self.run_one_mode("ST")
            self.run_one_mode("TS")



#options
#i################################################################################
parser = OptionParser()


parser.add_option("-g", "--ppi-graph", dest="ifn_ppi_graph", metavar="FILE", help="PPIN graph -- pairs of vertx ids???")
parser.add_option("-s", "--sources", dest="ifn_sources", metavar="FILE", help="File listing the sources")
parser.add_option("-t", "--targets", dest="ifn_targets", metavar="FILE", help="File listing the sources")
parser.add_option("-o", "--odir", dest="odir", metavar="FILE", default=".", help="Output directory for step one")
parser.add_option("-r", "--restart-proba", dest="restart_proba",  default="0.3", help="Restart proba for the markov chain")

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
pgo.update_options(options_map)

proj = Project(pgo)
proj.run()
