#! /usr/bin/python

# script to run sbl-conformational-analysis and making statistics

## example for run then stats (remove option -p for running rather than printing):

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

class Conformational_ensemble_analysis_batch_maker:

    def __init__(self):

        self.batch_spec_file_name = "cea_batch_spec.txt"

        self.batch_comp_spec_file_name = "cec_batch_spec.txt"

    def prepare_batch_specification_file(self, executable_path):

        fp = open(self.batch_spec_file_name, "w")

        fp.write("EXECUTABLE %s\n\n" % executable_path)

        fp.write("IFO-ASSOC-RULE unary\n\n")

        fp.write("IFO points \"minima.txt$\"\n\n")

        fp.write("NFO v\n")
        fp.write("NFO o\n")
        fp.write("NFO l\n")
        fp.write("NFO sampling\n")

        fp.close()

    def make_batches(self, executable_path, regular_expression, input_directory):
        self.prepare_batch_specification_file(executable_path)
        batch = BM_Batch()
        batch.load_dataset(input_directory, regular_expression, False)
        batch.load_run_specification(self.batch_spec_file_name)

        return batch.split_per_NFO()
        
class Conformational_ensemble_analysis_runner:

    def run(self, batches, print_mode):

        for b in batches:
            print "Output directory is: %s" % b.get_output_directory()
            if print_mode:
                b.print_batch()
            else:
                b.run()

class Conformational_ensemble_comparison_batch_maker:

    def __init__(self):

        self.batch_spec_file_name = "cec_batch_spec.txt"

    def prepare_batch_specification_file(self, executable_path):

        fp = open(self.batch_spec_file_name, "w")

        fp.write("EXECUTABLE %s\n\n" % executable_path)

        fp.write("IFO-ASSOC-RULE unary\n\n")

        fp.write("IFO points \"minima.txt$\"\n\n")

        fp.write("NFO symmetric-difference\n")
        fp.write("NFO points /user/croth/home/projects/proj-soft/sbl/Landscape_explorer/scripts/pathsample-mins-ordered-10-lowest.pointd\n")
        fp.write("NFO v\n")
        fp.write("NFO o\n")
        fp.write("NFO l\n")

        fp.close()

    def make_batches(self, executable_path, regular_expression, input_directory):
        self.prepare_batch_specification_file(executable_path)
        batch = BM_Batch()
        batch.load_dataset(input_directory, regular_expression, False)
        batch.load_run_specification(self.batch_spec_file_name)

        return batch.split_per_NFO()
        
class Conformational_ensemble_comparison_runner:

    def run(self, batches, print_mode):

        for b in batches:
            print "Output directory is: %s" % b.get_output_directory()
            if print_mode:
                b.print_batch()
            else:
                b.run()

## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-r", "--run", action="store_true", dest="run_mode", help="Run mode")
parser.add_option("-p", "--print", action="store_true", dest="print_mode", help="Print instead of Running mode")
parser.add_option("-e", "--executable-path", dest="executable_path", default="../src/Conformational_ensemble_analysis/sbl-conf-ensemble-analysis.exe", help="Path to the executable")
parser.add_option("-E", "--executable-path-comp", dest="executable_path_comp", default="../../src/Conformational_ensemble_comparison/sbl-conf-ensemble-comparison.exe", help="Path to the executable for comparison")
parser.add_option("--regular-expression", dest="regular_expression", default=".*.xml", help="Regular expression filtering the input files")
>>>>>>> c5244d61747877f540b65c99325b7971999ce000
parser.add_option("-i", "--input-directory", dest="input_directory", default = "data", help="Input directory containing the input files")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.run_mode:
    batch_maker = Conformational_ensemble_analysis_batch_maker()
    batches = batch_maker.make_batches(options.executable_path, options.regular_expression, options.input_directory)

if options.run_mode:
    runner = Conformational_ensemble_analysis_runner()
    runner.run(batches, options.print_mode)

if options.run_mode and  options.executable_path_comp:
    batch_maker = Conformational_ensemble_comparison_batch_maker()
    batches = batch_maker.make_batches(options.executable_path_comp, options.regular_expression, options.input_directory)
    runner = Conformational_ensemble_comparison_runner()
    runner.run(batches, options.print_mode)

    
