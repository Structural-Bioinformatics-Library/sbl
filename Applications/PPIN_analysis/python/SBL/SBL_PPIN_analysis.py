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

import pdb
import re  # regular expressions
import sys  # misc system
import os
import time

import subprocess
import shutil
from pathlib import Path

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
    def __init__(self):
        self.options_map = {
            "ifn_ppi_graph" : None,
            "ifn_sources": None,
            "ifn_targets": None,
            "odir_main": None,
            "restart_proba": None,
            "sym_mode": "ST",
            "mode": "ST",
            "time_to_hit": False,
            "logscale": False,
            "step_one": False,
            "step_two": False,
            "step_three": False,
            "dry": False,
            "verbose": False
        }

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
            self.options_map.set("step_one", True)
            self.options_map.set("step_two", True)
            self.options_map.set("step_three", True)

    def prepare_input_output_directories(self):
        return

    ## @}

#i########################################################################
##\sbl_add_package_main_class{SBL_PPIN_analysis, SBL::PPIN_st_statistics ,
##  Class to compute stats and perform plots from the output of a claculation
## }
#i########################################################################
def sortTuple(val):
    return val[0]


class PPIN_st_statistics:

    def __init__(self, idir, odir, logscale, show):

        self.idir = idir
        self.odir = odir
        self.logscale = logscale
        self.show = show

        self.scatter = False

        # Data structure reused all over the class
        self.m_dico_index_to_name = {}


        ## \name Block: normalization data: one value for each target
        ## @{
        normalization_distribution_filename = self.idir + '/normalization-distribution.txt'
        self.m_n_tar = []  # Identification of targets
        self.m_n_val = []  # Associated probabilities
        self.m_n_tar, self.m_n_val = np.loadtxt(
            normalization_distribution_filename, delimiter='\t', unpack=True)
        self.num_tar = len(self.m_n_tar)  # num of targets
        ## @}

        ## \name Block: hit data ie triples (source, target, proba)
        ## @{
        # Hit data: #s x 3t values, i.e. #s hit vectors
        # hit_vectors_filename = self.idir + '/restart_distribution.txt'
        hit_vectors_filename = self.idir + '/hit-vectors.txt'

        self.m_d_src = []
        self.m_d_tar = []     # source and target
        self.m_d_val = []
        self.m_d_val_norm = []  # value and normalized value

        # Load input file
        self.m_d_src, self.m_d_tar, self.m_d_val = \
            np.loadtxt(hit_vectors_filename, delimiter='\t', unpack=True)

        self.num_src = int(len(self.m_d_src) / self.num_tar)  # number of sources
        ## @}

        # Input:    FILE map_protein_name_protin_index generated by sbl-ppin-gen-Markov-transition-matrix.exe
        # Output:   The m_dico_index_to_name
        # Desc.:    Load the map <protein index, protein name>
        dico_filename = self.idir + '/map_protein_name_idx.txt'
        for line in open(dico_filename, 'r').readlines():
            n, i = line.split()
            self.m_dico_index_to_name[int(i)] = n

        # Creating m_dico_index_to_name for each target's normalization
        # coefficient
        self.m_n_map = {}
        for i in range(len(self.m_n_tar)):
            self.m_n_map[self.m_n_tar[i]] = self.m_n_val[i]

        # Normalizing: storing normalized scores into self.m_d_val_norm
        for i in range(len(self.m_d_tar)):
            self.m_d_val_norm.append(
                self.m_d_val[i] / self.m_n_map[self.m_d_tar[i]])

        # Extracting vectors size i.e. num targets
        # python2 ok, python 3 ko
        # assert self.num_tar == len(filter(lambda x: x == self.m_d_src[0], self.m_d_src))
        #assert self.num_tar == len(list(filter(lambda x: x == self.m_d_src[0], self.m_d_src)))
        #assert self.num_tar == len( [x for x in self.m_d_src if x == self.m_d_src[0] ] )

    # Input:    FILE containing the normalization data
    # Output:   PNG FILE of the normalization curve
    # Desc.:    Plot the rel. centrality curve from the normalized distribution
    def hit_vectors_cumulated_normalization_curve(self):
        fig = plt.figure()
        ax = plt.subplot2grid((1, 1), (0, 0))
        # numpy array of indices -> numpy array of names
        tmp_gen = map((lambda x: self.m_dico_index_to_name[x]), self.m_n_tar)
        tmp_npa = np.array(list(tmp_gen))

        if self.scatter:
            ax.scatter(tmp_npa, self.m_n_val)
        else:
            ax.plot(tmp_npa, self.m_n_val)

        plt.title('Relative centrality\n(normalization factor)')
        plt.grid()

        for label in ax.xaxis.get_ticklabels():
            label.set_rotation(270)

        plt.subplots_adjust(bottom=0.2)

        if self.logscale and not self.scatter:
            plt.yscale('log')

        if self.show:
            plt.show()
        else:
            filename = self.odir + '/hit-vectors-cumulated.png'
            plt.savefig(filename)
            plt.close(fig)

    # Input:    FILE containing the hit vectors
    # Output:   PNG FILE of the hit curves
    # Desc.:    Plot the hit curves from the hit vectors
    # dulfer-fcazals> more  ../demos/test2/MINT-ppin-human-july-2019_proteins-sources-example-5-entries_proteins-targets-apoptosis-103-entries_0.30/restart_distribution.txt
    # 700     440     0.01581263
    # 700     576     0.00858305
    # 700     720     0.00908938
    def hit_probability_curves(self):

        # Getting the target protein names to label the point in the x-axis
        tar_labels = np.array(
            list(map(lambda x: self.m_dico_index_to_name[x], self.m_d_tar[0:self.num_tar])))

        # Plot the figure
        fig = plt.figure()
        ax = plt.subplot2grid((1, 1), (0, 0))

        # Get different colors for each line and put on a list
        colors = cm.rainbow(np.linspace(
            0, 1, len(self.m_d_src) / self.num_tar))

        # for i, c in zip(range(len(self.m_d_src)/self.num_tar), colors) :
        for i, c in zip(range(self.num_src), colors):
            x = self.m_d_val[self.num_tar * i:self.num_tar * (i + 1)]
            if self.scatter:
                ax.scatter(tar_labels, x, color=c, label=self.m_dico_index_to_name[
                           self.m_d_src[self.num_tar * i]])
            else:
                ax.plot(tar_labels, x, color=c, label=self.m_dico_index_to_name[
                        self.m_d_src[self.num_tar * i]])

        plt.title('Hit probability')
        plt.legend()
        plt.grid()

        for label in ax.xaxis.get_ticklabels():
            label.set_rotation(270)

        plt.subplots_adjust(bottom=0.2)

        if self.logscale and not self.scatter:
            plt.yscale('log')

        if self.show:
            plt.show()
        else:
            filename = self.odir + '/hit-probability-vectors.png'
            plt.savefig(filename)
            plt.close(fig)

   # Input:    FILE containing the hit vectors, FILE containing the normalization data
    # Output:   PNG FILE of the normalized hit curves
    # Desc.:    Plot the hit curves from the hit vectors and the rel.
    # centrality data
    def hit_score_curves(self, output_filename=None):

        # Getting the target protein names to label the point in the x-axis
        tar_labels = np.array(
            list(map(lambda x: self.m_dico_index_to_name[x], self.m_d_tar[0:self.num_tar])))

        # Plotting figure
        fig = plt.figure()
        ax = plt.subplot2grid((1, 1), (0, 0))

        # Get different colors for each curve
        colors = cm.rainbow(np.linspace(
            0, 1, len(self.m_d_src) / self.num_tar))

        # for i, c in zip(range(len(self.m_d_src)/self.num_tar), colors) :
        for i, c in zip(range(self.num_src), colors):
            x = self.m_d_val_norm[self.num_tar * i:self.num_tar * (i + 1)]

            if self.scatter:
                ax.scatter(tar_labels, x, color=c, label=self.m_dico_index_to_name[
                           src[self.num_tar * i]])
            else:
                ax.plot(tar_labels, x, color=c, label=self.m_dico_index_to_name[
                        self.m_d_src[self.num_tar * i]])

        plt.title('Hit score')
        plt.grid()
        plt.legend()

        for label in ax.xaxis.get_ticklabels():
            label.set_rotation(270)

        plt.subplots_adjust(bottom=0.2)

        if self.logscale and not self.scatter:
            plt.yscale('log')

        if output_filename is None:
            output_filename = self.odir + '/hit-score-vectors.png'

        if self.show:
            plt.show()
        else:
            plt.savefig(output_filename)
            plt.close(fig)

    # Input:    FILE containing the hit vectors, FILE containing the normalization data, MAP protein index to protein name
    # Output:   TXT FILEs of the pairs of proteins (source, target) normalized/unnormalized, PNG FILE hit score ranking
    # Desc.:    Rank the pairs of proteins (source, target) from the hit
    # vectors and the rel. centrality data
    def hit_probabilities_and_scores_all_sorted(self, output_filename=None):

            # Ranking results
        triple_val_src_tar = []
        triple_norm_val_src_tar = []

        for i in range(len(self.m_d_src)):
            triple_val_src_tar.append(
                [self.m_d_val[i], self.m_d_src[i], self.m_d_tar[i]])
            triple_norm_val_src_tar.append(
                [self.m_d_val_norm[i], self.m_d_src[i], self.m_d_tar[i]])

        triple_norm_val_src_tar.sort(key=sortTuple, reverse=True)
        triple_val_src_tar.sort(key=sortTuple, reverse=True)

        # Writing results to file
        rank_output_filename = self.odir + '/hit-probabilities-all-sorted.txt'
        outf = open(rank_output_filename, 'w')

        for i in triple_val_src_tar:
            outf.write('%s\t%s\t%.5f\n' % (self.m_dico_index_to_name[
                       i[1]], self.m_dico_index_to_name[i[2]], i[0]))
        outf.close()

        # Writing normalized results to file
        rank_output_filename = self.odir + '/hit-scores-all-sorted.txt'
        outf = open(rank_output_filename, 'w')

        y = []
        for i in triple_norm_val_src_tar:
            outf.write('%s\t%s\t%.5f\n' % (self.m_dico_index_to_name[
                       i[1]], self.m_dico_index_to_name[i[2]], i[0]))
            y.append(i[0])  # Extracting ranked values
        outf.close()

        # Plot normalized ranked scores curve
        fig = plt.figure()
        plt.plot(range(len(y)), y)
        plt.title('All hit scores\n(ranking)')
        plt.grid()

        if self.logscale:
            plt.yscale('log')

        rank_output_filename = self.odir + '/hit-scores-all-sorted.png'

        plt.savefig(rank_output_filename)
        plt.close(fig)

    def run_stats_plots(self):
        self.hit_vectors_cumulated_normalization_curve()
        self.hit_probability_curves()
        self.hit_score_curves()
        self.hit_probabilities_and_scores_all_sorted()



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

        # output directories: two of them  for mode ST-TS; set if 2 or 3 steps done at once
        self.odirs_by_mode = set()
        self.pdfs_by_mode = []

        # stat results:  two of them  for mode ST-TS
        self.stats_by_mode = []

        # For step 3
        self.logscale = False; self.show = False


    ## \name Block for functions handling  directories
    ## The output directory is created from the input files for sources and targets
    ## Thus, two different dirs created for the ST and TS modes
    ## @{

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
    def assemble_iodir(self):
        iodir = "%s/%s_%s_%s_r%.2f" % \
                (self.options_map.get("odir_main"),
                 Path(self.options_map.get("ifn_ppi_graph")).resolve().stem,
                 Path(self.ifn_sources).resolve().stem,
                 Path(self.ifn_targets).resolve().stem,
                 float(self.options_map.get("restart_proba")))
        return iodir
    ## @}


    ## \name Block for steps 1 2 and 3
    ## @{

    ## Function for step 1: calls exe1 to buld the transition matrices
    def run_step1_generate_matrix(self, sym_tag):

        # Assemble command
        cmd = "%s -g %s -s %s -t %s -r %s -o %s" %\
            (self.exe1,
             self.options_map.get("ifn_ppi_graph"),
             self.ifn_sources,
             self.ifn_targets,
             self.options_map.get("restart_proba"),
             self.options_map.get("odir_main"))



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
        self.odirs_by_mode.add(iodir)

        # Print finish time
        print(time.strftime("%m/%d/%Y, %H:%M:%S", time.localtime()))
        print("Step 1, done!\n")

    ## Function for step two.
    ## Files are generated in the same directory as that contaning output of step one
    def run_step2_generate_hitting_vectors(self, sym_tag):

        # Assemble iodir; check existence -- cannot continue w/o the directory
        iodir = self.assemble_iodir()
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


    ## Function for step 3:
    ## -- stat analysis is done using  the class PPIN_st_statistics
    ## -- latex report assembled using the class SBL_pytools_latex:
    def run_step3_parse_results(self):

        # Assemble iodir; check existence -- cannot continue w/o the directory
        iodir = self.assemble_iodir()
        assert os.path.exists(iodir), "\n\n\nCouldn't find directory:\n%s\n\n" % iodir
        self.odirs_by_mode.add(iodir)

        stats = PPIN_st_statistics(iodir, iodir, self.logscale, self.show)
        stats.run_stats_plots()
        self.stats_by_mode.append( (iodir, stats) )

        # Display results
        hit_scores_file = "%s/hit-scores-all-sorted.txt" % iodir
        print("Top 10 rank (normalized) from hit-scores-all-sorted.txt:")
        os.system( ("head -n 10 %s" % hit_scores_file) )

        picts_line1 = ["hit-vectors-cumulated.png",  "hit-scores-all-sorted.png"]
        picts_line2 = ["hit-probability-vectors.png", "hit-score-vectors.png"]
        picts_tabular_pattern = [picts_line1, picts_line2]


        pdf_file = sblpytlat.tex_report_pictures("report-ppin", iodir, picts_tabular_pattern)
        self.pdfs_by_mode.append(pdf_file)

        print("Step 3, done!\n")
    ## @}


    ## \name Block for main functions
    ## @{

    ## Run one calculation for the mode  ST or TS
    def run_one_mode(self, sym_tag):
        self.set_sources_targets(sym_tag)

        if not (self.options_map.get("ifn_ppi_graph") or self.options_map.get("ifn_sources") or self.options_map.get("ifn_targets")):
             sys.exit("Make sure to specify ppi_graph, sources, targets. exiting")

        # Markov chains
        if self.options_map.get("step_one") :
            if not os.path.exists(self.options_map.get("odir_main")):
                cmd = "mkdir -p %s" % self.options_map.get("odir_main")
                print("Creating directory ",cmd)
                os.system( cmd )

            self.run_step1_generate_matrix(sym_tag)

        # Calculation
        if self.options_map.get("step_two") :
                self.run_step2_generate_hitting_vectors(sym_tag)

        # Stats and tex report, generated in the main output directory
        if self.options_map.get("step_three") :
                self.run_step3_parse_results()


    ## Run one or two calculations, depending on the mode passed
    def run(self):

        if self.options_map.get("sym_mode") == "ST":
            self.run_one_mode("ST")
        elif self.options_map.get("sym_mode") == "TS":
            self.run_one_mode("TS")
        elif self.options_map.get("sym_mode") == "ST-TS":
            self.run_one_mode("ST")
            self.run_one_mode("TS")

            # If the reports have been generated: merge them
            if self.options_map.get("step_three") :
                print(self.pdfs_by_mode)

                file1 = self.pdfs_by_mode[0]
                file2 = self.pdfs_by_mode[1]
                # recall that os.path.split splits into (head,tail), with tail of size 1
                # so, the following takes the prefix of the prefix:  common dir for modes st and ts
                final_dir = os.path.split(os.path.split(file1)[0])[0]
                opdf = "%s/report-ppin-st-ts.pdf" % (final_dir)
                cmd = "pdfunite %s %s %s" % (file1,file2,opdf)
                print(cmd)
                os.system(cmd)
                print(("okular %s" % opdf))

    ## @}
