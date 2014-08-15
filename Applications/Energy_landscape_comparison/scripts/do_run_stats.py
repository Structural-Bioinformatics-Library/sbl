#! /usr/bin/python

# script to run sbl-energy-landscape-comparison and making statistics

## example for run then stats (remove option -p for running rather than printing):

#./do_run_stats.py -p -r -s -e ../src/Energy_landscape_comparison/build/sbl-energy-landscape-comparison.exe --regular-expression "bln*" -i $MOLS_ARCHIVES_REF/landscapes/bln/transition_graphs

import os
import pdb
import sys
import re
from optparse import OptionParser
from Batch_manager import *

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    
  
## Main classes
#i################################################################################

class Energy_landscape_comparison_batch_maker:

    def __init__(self):

        self.batch_spec_file_name = "elc_batch_spec.txt"

    def prepare_batch_specification_file(self, executable_path):

        fp = open(self.batch_spec_file_name, "w")

        fp.write("EXECUTABLE %s\n\n" % executable_path)

        fp.write("IFO-ASSOC-RULE combinatorial\n\n")

        fp.write("IFO transition-graph \".xml$\"\n\n")
        fp.write("IFO transition-graph \".xml$\"\n")

        fp.write("NFO v\n")
        fp.write("NFO o\n")
        fp.write("NFO l\n")
        fp.write("NFO symetric-mode 1\n")
        fp.write("NFO is-constrain 0 1\n")

        fp.close()

    def make_batches(self, executable_path, regular_expression, input_directory):
        self.prepare_batch_specification_file(executable_path)
        batch = BM_Batch()
        batch.load_dataset(input_directory, regular_expression, False)
        batch.load_run_specification(self.batch_spec_file_name)

        return batch.split_per_NFO()
        
class Energy_landscape_comparison_runner:

    def run(self, batches, print_mode):

        for b in batches:
            print "Output directory is: %s" % b.get_output_directory()
            if print_mode:
                b.print_batch()
            else:
                b.run()

class Energy_landscape_comparison_stats_maker:

    def __init__(self):
        a = ""

## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-r", "--run", action="store_true", dest="run_mode", help="Run mode")
parser.add_option("-p", "--print", action="store_true", dest="print_mode", help="Print instead of Running mode")
parser.add_option("-s", "--statistics", action="store_true", dest="statistics_mode", help="Statistics mode")
parser.add_option("-e", "--executable-path", dest="executable_path", default="../src/Energy_landscape_comparison/sbl-energy-landscape-comparison.exe", help="Path to the executable")
parser.add_option("--regular-expression", dest="regular_expression", default="*.xml", help="Regular expression filtering the input files")
parser.add_option("-i", "--input-directory", dest="input_directory", default = "data", help="Input directory containing the input files")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.run_mode or options.statistics_mode:
    batch_maker = Energy_landscape_comparison_batch_maker()
    batches = batch_maker.make_batches(options.executable_path, options.regular_expression, options.input_directory)

if options.run_mode:
    runner = Energy_landscape_comparison_runner()
    runner.run(batches, options.print_mode)
