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

    def generate_on_machines(self, config_spec, machines, running = True):

        print machines

    def run(self, config_spec, run_spec, running = True):

        self.generate(config_spec, False)
        self.batch_run = BM_Batch()
        self.batch_run.load_dataset(self.output_dir)
        self.batch_run.load_run_specification(run_spec)
        self.batch_run.print_batch()
        if running:
            self.batch_run.run()

    def run_on_machine(self, machine, password, cmd):
        
        fp_fab = open("fabfile_%s.py" % machine, "w")
        func_name = "run"
        
        cmd_fabric = "from fabric.api import run\n"
        cmd_fabric += "from fabric.context_managers import cd\n\n"
        cmd_fabric += "def %s():\n \twith cd(\"/tmp\"):\n \t\trun(\"pwd\")\n\n" % (func_name)
        cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
        fp_fab.write(cmd_fabric)
        fp_fab.close()
        
        os.system("fab -f fabile_%s.py -p \"%s\" -H %s  run &\n" % (machine, password, machine)

    def run_on_machines(self, config_spec, run_spec, machines, password, running = True):

        self.batch_run = BM_Batch()
        self.batch_run.load_dataset(self.output_dir)
        self.batch_run.load_run_specification(run_spec)
        batches = self.batch_run.split_per_NFO()
        all_batches = []
        for b in batches:
            all_batches.extend(b.split_per_IFO())

        i = 0
        for b in all_batches:
            print b.build_run_commands()[0]
            self.run_on_machine(machines[i], password, b.build_run_commands()[0])
            i += 1
            if i >= len(machines):
                i = 0

        

## parsing the command line
 #i################################################################################

parser = OptionParser()

parser.add_option("-c", "--config-spec", dest="config_spec", type=str, help="Load a specification file for generating the configuration files")
parser.add_option("-e", "--explorer-spec", dest="run_spec", type=str, help="Load a specification file for generating the run of explorer")
parser.add_option("-g", "--generate", dest="generate", action="store_true", default=False, help="Generate the configuration files")
parser.add_option("-r", "--run", dest="run", action="store_true", default=False, help="Run the calculations")
parser.add_option("-p", "--print", dest="print_only", action="store_true", default=False, help="Print instead of running")
parser.add_option("-m", "--machines", dest="machines", type=str, help="List of machines where to run (default, run on the local machine only)")
parser.add_option("--password", dest="password", type=str, help="Password for connecting to other machines")


## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.generate and not options.config_spec:
    exit("You have to provide the specification for generating the configuration files")
if options.run and (not options.config_spec or not options.run_spec):
    exit("You have to provide the specifications for generating the configuration files and running the computations")


engine = Build_and_run_explorer()

if options.generate and not options.machines:
    engine.generate(options.config_spec)
if options.generate and options.machines:
    engine.generate_on_machines(options.config_spec, options.machines.split(" "), options.password, not options.print_only)
if options.run and not options.machines:
    engine.run(options.config_spec, options.run_spec, not options.print_only)
if options.run and options.machines:
    engine.run_on_machines(options.config_spec, options.run_spec, options.machines.split(" "), options.password, not options.print_only)
