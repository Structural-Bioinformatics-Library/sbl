#! /usr/bin/python

#Script running all the analysis that you ever wanted about energy landscapes

#./do_run_stats.py -p -r -s -e ../src/Conformational_ensemble_analysis/build/sbl-conf-ensemble-analysis.exe --regular-expression "bln*" -i $MOLS_ARCHIVES_REF/landscapes/stratified-results

import os
import pdb
import sys
import re
from optparse import OptionParser
from Batch_manager import *
from PALSE import *

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    
  
## Main classes
#i################################################################################

class Landscape_explorer_analyser:

    def __init__(self):

        self.__sbl_applications_dir__       = "%s/Applications" % getenv_or_die("SBL_DIR")
        self.__customize_name_script_path__ = "%s/Landscape_explorer/scripts/customize_name.py" % self.__sbl_applications_dir__
        self.__conformation_ensembles_analyser_script_path__ = "%s/Conformational_ensemble_analysis/scripts/do_run_stats.py" % self.__sbl_applications_dir__
        self.__conformation_ensembles_stats_script_path__ = "%s/Conformational_ensemble_analysis/scripts/sbl_cea_stats.py" % self.__sbl_applications_dir__

        self.__quencher_path__ = "%s/Transition_graph_of_energy_landscape_builders/src/Transition_graph_of_energy_landscape_builders/build/sbl-bln-quencher.exe" % self.__sbl_applications_dir__
        self.__analyzer_path__ = "%s/Conformational_ensemble_analysis/src/Conformational_ensemble_analysis/build/sbl-conf-ensemble-analysis.exe" % self.__sbl_applications_dir__
        self.__comparator_path__ = "%s/Conformational_ensemble_comparison/src/Conformational_ensemble_comparison/build/sbl-conf-ensemble-comparison.exe" % self.__sbl_applications_dir__

    def run(self, print_mode, directory, model_name, quench, minima, samples):

        #1 Move and rename all output samples and minima in one output dir
        print("Rename and group output samples (and minima)")
        cmd = "%s -D \"%s/*\" -o %s/%s" % (self.__customize_name_script_path__, directory, directory, model_name)
        print(cmd)
        if not print_mode:
            os.system(cmd)

        #2 If necessary, quench samples to make minima file
        if quench:
            print("Quench samples")
            for fname in os.path.listdir("%s/%s" % (directory, model_name)):
                if os.path.isfile(os.path.join("%s/%s" % (directory, model_name), fname)):
                    rem_samples_file = re.search(r'(.*)__samples.txt', fname)
                    if rem_samples_file:
                        cmd = "%s -c %s -o %s" % (self.__quencher_path__, os.path.join("%s/%s" % (directory, model_name), fname), rem_samples_file.group(1))
                        print(cmd)
                        if not print_mode:
                            os.system(cmd)

        #3 Run the analysis over the sample conformations
        if samples:
            print("Run analysis and comparisons for samples")
            cmd = "%s -r -e %s -E %s --regular-expression \".*samples\.txt\" -i %s/%s" % (self.__conformation_ensembles_analyser_script_path__, self.__analyzer_path__, self.__comparator_path__, directory, model_name)
            print(cmd)
            if not print_mode:
                os.system(cmd)
            cmd = "mv sbl-conf-ensemble-analysis-%s sbl-conf-ensemble-analysis-%s-samples; mv sbl-conf-ensemble-comparison-%s sbl-conf-ensemble-comparison-%s-samples"  % (model_name, model_name, model_name, model_name)
            print(cmd)
            if not print_mode:
                os.system(cmd)

        #4 Run the analysis over the minima conformations
        if minima:
            print("Run analysis and comparisons for minima")
            cmd = "%s -r -e %s -E %s --regular-expression \".*minima\.txt\" -i %s/%s" % (self.__conformation_ensembles_analyser_script_path__, self.__analyzer_path__, self.__comparator_path__, directory, model_name)
            print(cmd)
            #if not print_mode:
            #    os.system(cmd)
            cmd = "mv sbl-conf-ensemble-analysis-%s sbl-conf-ensemble-analysis-%s-minima; mv sbl-conf-ensemble-comparison-%s sbl-conf-ensemble-comparison-%s-minima"  % (model_name, model_name, model_name, model_name)
            print(cmd)
            if not print_mode:
                os.system(cmd)

        #5 Make the tex stats for the samples
        if samples:
            print("Make Latex stats for samples")
            cmd = "%s -D sbl-conf-ensemble-analysis-%s-samples -C sbl-conf-ensemble-comparison-%s-samples -o %s-samples" % (self.__conformation_ensembles_stats_script_path__, model_name, model_name, model_name)
            if not print_mode:
                os.system(cmd)

        #6 Make the tex stats for the minima
        if minima:
            print("Make Latex stats for minima")
            cmd = "%s -D sbl-conf-ensemble-analysis-%s-minima -C sbl-conf-ensemble-comparison-%s-minima -o %s-minima" % (self.__conformation_ensembles_stats_script_path__, model_name, model_name, model_name)
            print(cmd)
            if not print_mode:
                os.system(cmd)

## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-p", "--print", action="store_true", dest="print_mode", help="Print instead of Running mode")
parser.add_option("-d", "--directory", dest="directory", help="Directory containing all the runs for which the statistics are made")
parser.add_option("-m", "--model-name", dest="model_name", help="Name of the model (should be unique)")
parser.add_option("-q", "--quench", dest="quench", action="store_true", help="Use the quencher for creating minima file")
parser.add_option("-M", "--Minima", dest="minima", action="store_true", help="Run the script for minima")
parser.add_option("-S", "--Samples", dest="samples", action="store_true", help="Run the script for samples")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if not options.directory:
    sys.exit("Input directory is missing (option -d)")

if not options.model_name:
    sys.exit("Model name is missing (option -m)")

Landscape_explorer_analyser().run(options.print_mode, options.directory, options.model_name, options.quench, options.minima, options.samples)
    
