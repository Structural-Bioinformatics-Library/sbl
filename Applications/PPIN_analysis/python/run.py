#! /usr/bin/python3

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import shutil

## Accessing environment variable
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

# Project
#i################################################################################

class Project:


    def __init__(self, options):
        self.options = options

        self.exe1 = shutil.which("sbl-ppin-gen-Markov-transition-matrix.exe") # fix or die("could not find exe2")
        self.exe2 = shutil.which("sbl-ppin-gen-hit-vectors.exe") # fix or die("could not find exe1")
        self.exe3 = shutil.which("sbl-ppin-plot-results.py") # fix or die("could not find exe3")

    # First step
    def run_step1_generate_matrix(self):

        # prepare output filename
        # ofn = re.sub("\.\w+", "", ifn_matrix)
        # ofn +=  "--distrib.mc"
        # cmd = "%s -s %s -o %s" % (self.marmote_exe, ifn_matrix, ofn)
        # print( ("Executing %s" % cmd) )
        # os.system(cmd)

        cmd = "%s -g %s -s %s -t %s -r %s -o %s" %\
            (self.exe1, self.options.ifn_ppi_graph, self.options.ifn_sources, self.options.ifn_targets,
             self.options.restart_proba, self.options.odir)
        print( ("Executing step 1: %s" % cmd) )

        os.system(cmd)

    # Second step
    def run_marmote(self, ifn_matrix):
        cmd = ""
        print( ("Executing step 2: %s" % cmd) )
        return

    # Third step
    def run_stats(self):
        cmd = ""
        print( ("Executing step 2: %s" % cmd) )
        return



    def run(self):
        if self.options.step1 or self.options.steps_all:
            # pdb.set_trace()
            if self.options.ifn_ppi_graph and self.options.ifn_sources and self.options.ifn_targets:
                self.run_step1_generate_matrix()

        else:
            sys.exit("You'd better specify the step(s) to be undertaken.")







#options
#i################################################################################
parser = OptionParser()
#parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Process one file")
#parser.add_option("-a", action="store_true", dest="action", default=False, help="Performa action")

parser.add_option("-g", "--ppi-graph", dest="ifn_ppi_graph", metavar="FILE", help="PPI graph -- pairs of vertx ids???")
parser.add_option("-s", "--sources", dest="ifn_sources", metavar="FILE", help="File listing the sources")
parser.add_option("-t", "--targets", dest="ifn_targets", metavar="FILE", help="File listing the sources")
parser.add_option("-o", "--odir", dest="odir", metavar="FILE", help="Output directory for step one", default='.')
parser.add_option("-r", "--restart-proba", dest="restart_proba",  default="0.3", help="Restart proba for the markov chain")

parser.add_option("-l", "--logscale", dest="logscale", action="store_true", default=False, help="Plot the y-axis of the results in log scale")

parser.add_option("-1", "--step-one", action="store_true", dest="step1", default=False, help="Perform step 1: Generate the Markov chains")
parser.add_option("-2", "--step-two", action="store_true", dest="step2", default=False, help="Perform step 2: Generate hitting vectors from the Markov chains")
parser.add_option("-3", "--step-three", action="store_true", dest="step3", default=False, help="Perform step 3: Parse and plot the results")
parser.add_option("-4", "--all-steps", action="store_true", dest="steps_all", default=False, help="Perform all steps")


(options, args) = parser.parse_args()

proj = Project(options)
proj.run()
