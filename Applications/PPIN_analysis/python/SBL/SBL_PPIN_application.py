# Load as follows
#from SBL import SBL_PPIN_st_statistics
# from SBL_PPIN_st_statistics import SBL_PPIN_st_statistics sblppinstats
# help(sblpyt)
#
# Use as follows
# sblppinstats.function(args)

import matplotlib.pyplot as plt
import matplotlib.cm as cm
import numpy as np
import pandas as pd

import pdb
import re  # regular expressions
import sys  # misc system
import os
import time

import subprocess
import shutil
from pathlib import Path

from SBL_PPIN_experiment_analysis import *

from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt
from SBL_pytools import SBL_pytools_latex as sblpytlat


##\sbl_add_package_main_class{SBL_PPIN_analysis, SBL::PPIN_general_options  ,
##  PPIN_general_options:
##  PPIN_st_statistics:
##  PPIN_analysis:
## }





#i################################################################################
##\sbl_add_package_main_class{SBL_PPIN_analysis, SBL::PPIN_general_options  ,
##  PPIN_general_options: general options to run calculations and perform analysis.
## }
#i################################################################################
class PPIN_general_options:

    ## \name Options to run the PPIN analysis by source-target interpotation
    ## @{

    ## Map of default options: names of attribues should match those of the command line
    def __init__(self, options=None):
        self.options_map = {
            "ifn_ppi_graph" : None,
            "ifn_sources": None,
            "ifn_targets": None,
            "idn_pathways": None,
            "odir_main": None,
            "restart_proba": None,
            "sym_mode": ["ST"],
            "mode": "ST",
            "time_to_hit": False,
            "logscale": False,
            "step_one": False,
            "step_two": False,
            "step_three": False,
            "dry": False,
            "verbose": False
        }

        if options is not None:
            self.update_options_map(options)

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
    def update_options_map(self, options_map):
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
            self.options_map["step_one"] = True
            self.options_map["step_two"] = True
            self.options_map["step_three"] = True

    ## @}



#i################################################################################
##\sbl_add_package_main_class{SBL_PPIN_analysis, SBL::PPIN_analysis  ,
## A calculation is done in 3 steps:
## 1. Generation of matrices for the random walks
## 2. Calculation of stationary distributions
## 3. Stats
## }
#i################################################################################
class PPIN_analysis:

    def __init__(self, options_map):
        self.options_map = options_map

        if (not os.path.isdir(self.options_map.get('idn_pathways'))):
            os.system(("mkdir -p %s" % self.options_map.get('idn_pathways')))

        # Finding path to executables
        self.exe1 = shutil.which("sbl-ppin-st-Markov-transition-matrix.exe")
        if self.exe1 is None and "SBL_DIR" in os.environ.keys():
            sbl_dir = os.environ.get("SBL_DIR") # eg "/home/fcazals/projects/proj-soft/sbl/"
            package_dir = "%s/Applications/PPIN_analysis/src/build" % sbl_dir
            self.exe1 = shutil.which("sbl-ppin-st-Markov-transition-matrix.exe", path=package_dir)
        assert self.exe1 is not None, "\n\nsbl-ppin-st-Markov-transition-matrix.exe not found"

        self.exe2 = shutil.which("sbl-ppin-st-hit-vectors.exe")
        if self.exe2 is None and "SBL_DIR" in os.environ.keys():
            sbl_dir = os.environ.get("SBL_DIR") # eg "/home/fcazals/projects/proj-soft/sbl/"
            package_dir = "%s/Applications/PPIN_analysis/src/build" % sbl_dir
            self.exe2 = shutil.which("sbl-ppin-st-hit-vectors.exe", path=package_dir)
        assert self.exe2 is not None, "\n\nsbl-ppin-st-hit-vectors.exe not found"

        self.exe3 = shutil.which("sbl-ppin-st-interpolation-visu.py")
        if self.exe3 is None and "SBL_DIR" in os.environ.keys():
            sbl_dir = os.environ.get("SBL_DIR") # eg "/home/fcazals/projects/proj-soft/sbl/"
            package_dir = "%s/Applications/PPIN_analysis/python" % sbl_dir
            self.exe3 = shutil.which("sbl-ppin-st-interpolation-visu.py", path=package_dir)
        assert self.exe3 is not None, "\n\nsbl-ppin-st-interpolation-visu.py  not found"

        # Set as a function of the tag ST, TS, or ST-TS passed
        self.ifn_sources = None
        self.ifn_targets = None

        # output directories: two of them  for mode ST-TS; set if 2 or 3 steps done at once
        self.odirs_by_mode = set()
        self.pdfs_by_mode = []

        # stat results:  two of them  for mode ST-TS
        self.stats_by_mode = []

        # score_results
        self.unified_scores = {}

        # For step 3
        self.logscale = False; self.show = False


    ## \name Block for functions handling  directories
    ## The output directory is created from the input files for sources and targets
    ## Thus, two different dirs created for the ST and TS modes
    ## @{

    ## Func: prepares the dir structure for the program to work
    def prepare_input_output_directories(self):
        # Create the main output directory
        if not os.path.exists(self.options_map.get("odir_main")):
            print("Creating main output directory (mkdir %s)" % self.options_map.get("odir_main"))
            os.system("mkdir %s" % self.options_map.get("odir_main"))

        # Create the output directories for each r
        for restart_proba in self.options_map.get("restart_proba"):
            if not os.path.exists("%s/r%.2f" % (self.options_map.get("odir_main"), restart_proba)):
                print("Creating output directory for r=%.2f (mkdir %s/r%.2f)" % (restart_proba, self.options_map.get("odir_main"), restart_proba))
                os.system("mkdir %s/r%.2f" % (self.options_map.get("odir_main"), restart_proba))

        # Create the directories for the output figures
        if not os.path.exists("%s/figures"):
            print("Creating figures output directory (mkdir %s/figures)" % self.options_map.get("odir_main"))
            os.system("mkdir %s/figures" % (self.options_map.get("odir_main")))

        for restart_proba in self.options_map.get("restart_proba"):
            if not os.path.exists("%s/figures/r%.2f" % (self.options_map.get("odir_main"), restart_proba)):
                print("Creating figure directory for r=%.2f (mkdir %s/figures/r%.2f)" % (restart_proba, self.options_map.get("odir_main"), restart_proba))
                os.system("mkdir %s/figures/r%.2f" % (self.options_map.get("odir_main"), restart_proba))

        return

    ## Func: sets attributes from symmetry tag, to later build the output directory
    def set_sources_targets(self, sym_tag):
        if sym_tag == "ST":
                self.ifn_sources = self.options_map.get("ifn_sources")
                self.ifn_targets = self.options_map.get("ifn_targets")
        elif sym_tag == "TS":
                self.ifn_sources = self.options_map.get("ifn_targets")
                self.ifn_targets = self.options_map.get("ifn_sources")
        else:
                sys.exit( ("Mode must be ST for SourceTarget or TS; got instead %s" % sym_tag) )

    ## Func: assemble the output directory name as a function of the input files
    # Nb1: must match that from Application_manager_Markov_transition_matrix_blind.cpp
    # Nb2: we do not use the sym_tag, since the ordering of files (sources, targets) give the info
    def assemble_iodir(self, restart_proba):
        iodir = "%s/r%.2f/%s_%s_%s_r%.2f" % \
                (self.options_map.get("odir_main"),
                 restart_proba,
                 Path(self.options_map.get("ifn_ppi_graph")).resolve().stem,
                 Path(self.ifn_sources).resolve().stem,
                 Path(self.ifn_targets).resolve().stem,
                 restart_proba)
        return iodir
    ## @}


    ## \name Block for steps 1 2 and 3
    ## @{

    ## Function for step 1: calls exe1 to buld the transition matrices
    def run_step1_generate_matrix(self, sym_tag):
        if not os.path.exists(self.options_map.get("odir_main")):
            cmd = "mkdir -p %s" % self.options_map.get("odir_main")
            print("Creating directory ",cmd)
            os.system( cmd )

        for restart_proba in self.options_map.get("restart_proba"):
            # Assemble command
            cmd = "%s -g %s -p %s -s %s -t %s -r %.2f -o %s/r%.2f" %\
                (self.exe1,
                 self.options_map.get("ifn_ppi_graph"),
                 self.options_map.get("idn_pathways"),
                 self.ifn_sources,
                 self.ifn_targets,
                 restart_proba,
                 self.options_map.get("odir_main"),
                 restart_proba)



            # Print beginning time
            print("\nExecuting step 1... (%s, r = %.2f)" % (sym_tag, restart_proba))
            print(time.strftime("%m/%d/%Y, %H:%M:%S\n", time.localtime()))
            if self.options_map.get("verbose") :
                print("cmd: $ %s\n" % cmd)

            # Run step 1 -- if not in dry mode
            if not self.options_map.get("dry"):
                print("Executing",cmd)
                os.system(cmd)

            # todo check
            iodir = self.assemble_iodir(restart_proba)
            self.odirs_by_mode.add(iodir)

        # Print finish time
        print(time.strftime("%m/%d/%Y, %H:%M:%S", time.localtime()))
        print("Generation of Markov chains (one per source + global): done\n")

    ## Function to execute step 1 alone
    def generate_markov_chains(self):
        for mode in self.options_map.get('sym_mode'):
            self.set_sources_targets(mode)
            self.run_step1_generate_matrix(mode)


    ## Function for step two.
    ## Files are generated in the same directory as that contaning output of step one
    def run_step2_generate_hitting_vectors(self, sym_tag):
        for restart_proba in self.options_map.get("restart_proba"):
            # Assemble iodir; check existence -- cannot continue w/o the directory
            iodir = self.assemble_iodir(restart_proba)
            #pdb.set_trace()
            assert os.path.exists(iodir), "\n\n\nCouldn't find directory:\n%s\n\n" % iodir
            self.odirs_by_mode.add(iodir)

            # Assemble command
            # Use grep to avoid verbose when calculating the distributions with MARMOTE
            cmd = "%s -i %s -o %s -T %s| grep Status" % \
                (self.exe2, iodir, iodir,
                 self.options_map.get("time_to_hit")
                )
            #sys.exit(cmd)
            # Print beginning time
            print("\nExecuting step 2... (%s, r = %.2f)" % (sym_tag, restart_proba))
            print(time.strftime("%m/%d/%Y, %H:%M:%S\n", time.localtime()))
            if self.options_map.get("verbose") :
                print("cmd: $ %s\n" % cmd)

            # Run step 2 -- if not in dry mode
            if self.options_map.get("dry"): return
            print("Executing",cmd)
            os.system(cmd)

        # Print finish time
        print(time.strftime("\n%m/%d/%Y, %H:%M:%S", time.localtime()))
        print("Step 2, done!\n")

    ## Function to execute step 1 alone
    def calculate_hit_vectors(self):
        for mode in self.options_map.get('sym_mode'):
            self.set_sources_targets(mode)
            self.run_step2_generate_hitting_vectors(mode)

    ## Function for step 3:
    ## -- stat analysis is done using  the class PPIN_st_statistics
    ## -- latex report assembled using the class SBL_pytools_latex:
    def run_step3_parse_results(self, mode, figure_format='pdf'):
        for restart_proba in self.options_map.get("restart_proba"):
            # Assemble idir; check existence -- cannot continue w/o the directory
            idir = self.assemble_iodir(restart_proba)
            odir = "%s/figures/r%.2f" % (self.options_map.get("odir_main"), restart_proba)
            assert os.path.exists(idir), "\n\n\nCouldn't find directory:\n%s\n\n" % idir
            assert os.path.exists(odir), "\n\n\nCouldn't find directory:\n%s\n\n" % odir
            self.odirs_by_mode.add(idir)
            self.odirs_by_mode.add(odir)

            stats = PPIN_st_statistics(idir, odir, self.logscale, self.show, figure_format, mode=mode)
            stats.run_stats_plots()
            self.stats_by_mode.append( (odir, stats) )

            # Display results
            hit_scores_file = "%s/hit-scores-all-sorted.txt" % idir
            print("Top 10 rank (normalized) from hit-scores-all-sorted.txt:")
            os.system( ("head -n 10 %s" % hit_scores_file) )

            picts_line1 = ["hit-vectors-cumulated\_"+mode+"." + figure_format,  "hit-scores-all-sorted\_"+mode+"." + figure_format]
            picts_line2 = ["hit-probability-vectors\_"+mode+"." + figure_format, "hit-score-vectors\_"+mode+"." + figure_format]
            picts_tabular_pattern = [picts_line1, picts_line2]


            pdf_file = sblpytlat.tex_report_pictures("report-ppin", odir, picts_tabular_pattern)
            self.pdfs_by_mode.append(pdf_file)

        print("Step 3, done!\n")
    ## @}

    ## Function to execute step 1 alone
    def generate_statistics_and_visualizations(self):
        for mode in self.options_map.get('sym_mode'):
            self.set_sources_targets(mode)
            self.run_step3_parse_results(mode)


    ## \name Block for main functions
    ## @{

    ## Run one calculation for the mode  ST or TS
    def run_one_mode(self, sym_tag):
        self.set_sources_targets(sym_tag)

        # Markov chains
        if self.options_map.get("step_one") :
            self.run_step1_generate_matrix(sym_tag)

        # Calculation
        if self.options_map.get("step_two") :
                self.run_step2_generate_hitting_vectors(sym_tag)

        # Stats and tex report, generated in the main output directory
        if self.options_map.get("step_three") :
                self.run_step3_parse_results(sym_tag)

    def unify_st_ts_scores(self):
        for r in self.options_map.get("restart_proba"):
            self.set_sources_targets('ST')
            odir = self.assemble_iodir(r)
            st_scores = pd.read_csv(
                    '%s/hit-scores-all-sorted.txt' % (odir),
                    sep='\t',
                    names=['Source', 'Target', 'Score'])
            self.set_sources_targets('TS')
            odir = self.assemble_iodir(r)
            ts_scores = pd.read_csv(
                    '%s/hit-scores-all-sorted.txt' % (odir),
                    sep='\t',
                    names=['Target', 'Source', 'Score'])
            self.unified_scores[r] = st_scores.merge(
                    ts_scores,
                    on=['Source', 'Target'],
                    how='inner',
                    suffixes=('_XP', '_PX'))
            self.unified_scores[r].to_csv(
                    '%s/unified_scores.txt' % (os.path.dirname(odir)),
                    sep='\t',
                    index=False)

    ## Run one or two calculations, depending on the mode passed
    def run(self):
        self.prepare_input_output_directories()

        for mode in self.options_map.get('sym_mode'):
            self.run_one_mode(mode)

        if self.options_map.get('step_three'):
            graph_name = os.path.split(os.path.splitext(self.options_map.get('ifn_ppi_graph'))[0])[1]
            sources_name = os.path.split(os.path.splitext(self.options_map.get('ifn_sources'))[0])[1]
            targets_name = os.path.split(os.path.splitext(self.options_map.get('ifn_targets'))[0])[1]
            experiments = PPIN_experiment_statistics(self.options_map.get('odir_main'), graph_name, sources_name, targets_name, False, False, 'pdf')
            for mode in self.options_map.get('sym_mode'):
                experiments.r_variation_exploration(mode)

            if ('ST' in self.options_map.get('sym_mode')) and ('TS' in self.options_map.get('sym_mode')):
                experiments.st_ts_comparison()
                self.unify_st_ts_results()


        # If the reports have been generated: merge them
        if self.options_map.get("step_three") and len(self.pdfs_by_mode) > 1:
            # recall that os.path.split splits into (head,tail), with tail of size 1
            # so, the following takes the prefix of the prefix:  common dir for modes st and ts
            final_dir = os.path.split(os.path.split(self.pdfs_by_mode[0])[0])[0]
            opdf = "%s/report-ppin-st-ts.pdf" % (final_dir)
            cmd = "pdfunite %s %s" % (" ".join(self.pdfs_by_mode),opdf)
            print(cmd)
            os.system(cmd)
            print(("okular %s" % opdf))

    ## @}

class PPIN_experiment_results:
    def __init__(self, ppin_file_name, sources_file_name, targets_file_name, exp_dir, R):
        self.ppin_file_name = ppin_file_name
        self.sources_file_name = sources_file_name
        self.targets_file_name = targets_file_name

        self.exp_dir = exp_dir
        self.R = R
