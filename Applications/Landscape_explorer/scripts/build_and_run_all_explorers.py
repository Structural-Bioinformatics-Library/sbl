#! /usr/bin/python

#example:  ./build_and_run_all_explorers.py -s run_explorers.spec -p -r -d example_specifications

import os
import pdb
import sys
import re
from Batch_manager import *
from optparse import OptionParser

class Build_and_run_all_explorers:

    def run(self, directory, spec, running = True):

        batch_run = BM_Batch()
        batch_run.load_dataset(directory)
        batch_run.load_run_specification(spec)
        for b in batch_run.split_per_IFO():
            b.print_batch()
            if running:
                b.run()
        

## parsing the command line
 #i################################################################################

parser = OptionParser()

parser.add_option("-s", "--spec", dest="spec", type="string", help="Load a specification file for running all specifications")
parser.add_option("-d", "--directory", dest="directory", type="string", default=".", help="Directory containing the specification files")
parser.add_option("-r", "--run", dest="run", action="store_true", default=False, help="Run the calculations")
parser.add_option("-p", "--print", dest="print_only", action="store_true", default=False, help="Print instead of running")


## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.run and (not options.spec):
    exit("You have to provide the specification file")


engine = Build_and_run_all_explorers()

if options.run:
    engine.run(options.directory, options.spec, not options.print_only)
