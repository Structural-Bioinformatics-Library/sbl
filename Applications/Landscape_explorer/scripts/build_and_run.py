#!/usr/bin/python

#example: ./build_and_run.py -c example_specifications/config_file_builder_explorer_trrt.spec -g -e example_specifications/run_explorer_trrt.spec -r --machines "ascot;pecheur;cabestan" --password "pass"


import os
import pdb
import sys
import re
from SBL.Batch_manager import *
from optparse import OptionParser

class Build_and_run_explorer:

    def __init__(self):

        self.batch_data = BM_Batch()
        self.batch_run = BM_Batch()
        self.output_dir = ""

    def generate(self, config_spec, output_dirname, running = True):
        self.batch_data = BM_Batch()
        self.batch_data.set_output_directory_prefix("/proj/abs/data/tmp/croth/bln-samplings/%s" % output_dirname)
        self.batch_data.load_run_specification(config_spec)
        self.output_dir = self.batch_data.get_output_directory()
#        os.system("rm -rf %s/*txt" % self.output_dir)
        if running:
            self.batch_data.run()
        print "OUTPUT DIR CONFIGS " + self.output_dir

    def generate_on_machines(self, config_spec, output_dirname, machines, password, running = True):

        self.batch_data = BM_Batch()
        self.batch_data.set_output_directory_prefix("/proj/abs/data/tmp/croth/bln-samplings/%s" % output_dirname)
        self.batch_data.load_run_specification(config_spec)
        if running:
            self.batch_data.run()
        self.output_dir = self.batch_data.get_output_directory()
        print "OUTPUT DIR CONFIGS " + self.output_dir

    def run(self, config_spec, run_spec, output_dirname, num_repeat, running = True):

        self.generate(config_spec, False)
        self.batch_run = BM_Batch()
        self.batch_run.set_output_directory_prefix("/proj/abs/data/tmp/croth/bln-samplings/%s" % output_dirname)
        self.batch_run.load_dataset(self.output_dir)
        self.batch_run.load_run_specification(run_spec)
        self.batch_run.print_batch()
        if running:
            self.batch_run.repeat(num_repeat)


    def prepare_fabfile_for_machine(self, machine, batch, rep):
        
        print "Output directory: %s_instance_%d" % (batch.get_output_directory(), rep)
        executable_name = re.search(r'/([^/\.-]+)[^/]+$', batch.executable_path).group(1)
        fp_fab = open("fabfile_%s_%s.py" % (executable_name, machine), "w")

        func_name = "run_%s" % executable_name
        cmd_fabric = "from fabric.api import run\n"
        cmd_fabric += "import os\n\n"
        cmd_fabric += "import multiprocessing\n\n"
        cmd_fabric += "from fabric.context_managers import cd\n\n"

        fp_fab.write(cmd_fabric)
        fp_fab.close()

    def run_fabric_on_machine(self, machine, password, batch, rep, index):

        executable_name = re.search(r'/([^/\.-]+)[^/]+$', batch.executable_path).group(1)
        fp_fab = open("fabfile_%s_%s.py" % (executable_name, machine), "a")

        func_name = "run_%s_%d" % (executable_name, index)
        cmd_fabric  = "def %s():\n" % func_name
        cmd_fabric += "\tcmd=\"mkdir -p %s_instance_%d\"\n\trun(cmd)\n" % (batch.get_output_directory(), rep)
        cmd_fabric += "\twith cd(\"%s_instance_%d\"):\n" % (batch.get_output_directory(), rep)
        print "%s_instance_%d" % (batch.get_output_directory(), rep)
        cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (batch.build_run_commands()[0])
        fp_fab.write(cmd_fabric)

        fp_fab.close()

    def finalize_fabric_on_machine(self, machine, batch, nb_funcs):

        executable_name = re.search(r'/([^/\.-]+)[^/]+$', batch.executable_path).group(1)
        fp_fab = open("fabfile_%s_%s.py" % (executable_name, machine), "a")

        func_name = "run_%s" % (executable_name)
        cmd_fabric  = "def %s():\n" % func_name
        for i in range(nb_funcs):
            cmd_fabric += "\tp = multiprocessing.Process(target=run_%s_%d, name=\"Run_%s_%d\", args=())\n" % (executable_name, (i+1), executable_name, (i+1))
            cmd_fabric += "\tp.start()\n"
            cmd_fabric += "\tp.join(43200)\n"
            cmd_fabric += "\tif p.is_alive():\n"
            cmd_fabric += "\t\tp.terminate()\n"
            cmd_fabric += "\t\tp.join()\n\n"
        fp_fab.write(cmd_fabric)
        fp_fab.close()


    def run_on_machines(self, config_spec, run_spec, output_dirname, machines, password, num_repeat, running = True):

        self.batch_run = BM_Batch()        
        self.batch_run.set_output_directory_prefix("/proj/abs/data/tmp/croth/bln-samplings/%s" % output_dirname)
        self.batch_run.load_dataset(self.output_dir)
        self.batch_run.load_run_specification(run_spec)
        batches = self.batch_run.split_per_NFO()
        all_batches = []
        for b in batches:
            all_batches.extend(b.split_per_IFO())

        i = 0
        num = 1
        for b in all_batches:
            for rep in range(num_repeat):
                if num == 1:
                    self.prepare_fabfile_for_machine(machines[i], b, rep)
                self.run_fabric_on_machine(machines[i], password, b, rep, num)
                i += 1
                if i >= len(machines):
                    i = 0
                    num += 1

        for i in range(len(machines)):
            self.finalize_fabric_on_machine(machines[i], batches[-1], num)


        executable_name = re.search(r'/([^/\.-]+)[^/]+$', self.batch_run.executable_path).group(1)
        for machine in machines:
            os.system("fab -f fabfile_%s_%s.py -p \"%s\" -H %s  run_%s &\n" % (executable_name, machine, password, machine, executable_name))
                    

## parsing the command line
 #i################################################################################

parser = OptionParser()

parser.add_option("-c", "--config-spec", dest="config_spec", type=str, help="Load a specification file for generating the configuration files")
parser.add_option("-o", "--output-directory", dest="output_directory", type=str, help="Name (without path) of the output directory")
parser.add_option("-e", "--explorer-spec", dest="run_spec", type=str, help="Load a specification file for generating the run of explorer")
parser.add_option("-g", "--generate", dest="generate", action="store_true", default=False, help="Generate the configuration files")
parser.add_option("-r", "--run", dest="run", action="store_true", default=False, help="Run the calculations")
parser.add_option("-p", "--print", dest="print_only", action="store_true", default=False, help="Print instead of running")
parser.add_option("-m", "--machines", dest="machines", type=str, help="List of machines where to run (default, run on the local machine only)")
parser.add_option("--password", dest="password", type=str, help="Password for connecting to other machines")
parser.add_option("-n", "--num-repeat", dest="num_repeat", type=int, default=1, help="Number of times a run is repeated (default 1)")


## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.generate and not options.config_spec:
    exit("You have to provide the specification for generating the configuration files")
if options.run and (not options.config_spec or not options.run_spec):
    exit("You have to provide the specifications for generating the configuration files and running the computations")


engine = Build_and_run_explorer()
if not options.machines:
    if options.generate:
        engine.generate(options.config_spec, options.output_directory)
    if options.run:
        engine.run(options.config_spec, options.run_spec, options.output_directory, options.num_repeat, not options.print_only)
else:
    if options.generate:
        engine.generate_on_machines(options.config_spec, options.output_directory, options.machines.split(";"), options.password, not options.print_only)
    if options.run:
        engine.run_on_machines(options.config_spec, options.run_spec, options.output_directory, options.machines.split(";"), options.password, options.num_repeat, not options.print_only)
