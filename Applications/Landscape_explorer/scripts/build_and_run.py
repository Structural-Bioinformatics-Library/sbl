#!/usr/bin/python

#example: ./build_and_run.py -c example_specifications/config_file_builder_explorer_trrt.spec -g -e example_specifications/run_explorer_trrt.spec -r -p


import os
import pdb
import sys
import re
from Batch_manager import *
from optparse import OptionParser

class Build_and_run_explorer:

    def __init__(self):

        self.batch_data = BM_Batch()
        self.batch_run = BM_Batch()
        self.output_dir = ""

    def generate(self, config_spec, running = True):

        self.batch_data = BM_Batch()
        self.batch_data.load_run_specification(config_spec)
        if running:
            self.batch_data.run()
        self.output_dir = self.batch_data.get_output_directory()

    def run(self, config_spec, run_spec, running = True):

        self.generate(config_spec, False)
        self.batch_run = BM_Batch()
        self.batch_run.load_dataset(self.output_dir)
        self.batch_run.load_run_specification(run_spec)
        self.batch_run.print_batch()
        if running:
            self.batch_run.run()
        

## parsing the command line
 #i################################################################################

parser = OptionParser()

parser.add_option("-c", "--config-spec", dest="config_spec", type="string", help="Load a specification file for generating the configuration files")
parser.add_option("-e", "--explorer-spec", dest="run_spec", type="string", help="Load a specification file for generating the run of explorer")
parser.add_option("-g", "--generate", dest="generate", action="store_true", default=False, help="Generate the configuration files")
parser.add_option("-r", "--run", dest="run", action="store_true", default=False, help="Run the calculations")
parser.add_option("-p", "--print", dest="print_only", action="store_true", default=False, help="Print instead of running")


## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.generate and not options.config_spec:
    exit("You have to provide the specification for generating the configuration files")
if options.run and (not options.config_spec or not options.run_spec):
    exit("You have to provide the specifications for generating the configuration files and running the computations")


engine = Build_and_run_explorer()

if options.generate:
    engine.generate(options.config_spec)
if options.run:
    engine.run(options.config_spec, options.run_spec, not options.print_only)
