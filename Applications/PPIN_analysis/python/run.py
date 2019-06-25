#! /usr/bin/python

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess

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

        self.genmatrix_exe = "blind.exe"
        self.marmote_exe = "marmote.exe"


    def run_generate_matrix(self, ifn_sources):

        if not os.path.isfile(ifn_sources):
            print("Source file given not found")

        # prepare output filename
        ofn = re.sub("\.\w+", "", ifn_sources)
        ofn +=  "--matrix.mat"

        cmd = "%s -s %s -o %s" % (self.genmatrix_exe, ifn_sources, ofn)
        print( ("Executing %s" % cmd) )
        os.system(cmd)


    def run_marmote(self, ifn_matrix):
        if not os.path.isfile(ifn_matrix):
            print("File containing the matrix not found")

        # prepare output filename
        ofn = re.sub("\.\w+", "", ifn_matrix)
        ofn +=  "--distrib.mc"

        cmd = "%s -s %s -o %s" % (self.marmote_exe, ifn_matrix, ofn)
        print( ("Executing %s" % cmd) )
        os.system(cmd)

    def run_stats(self):
        print("Todo")



    def run(self):
        if self.options.ifn_sources:
            self.run_generate_matrix(self.options.ifn_sources)

        if self.options.ifn_matrix:
            self.run_marmote(self.options.ifn_matrix)




            

            

#options
#i################################################################################
parser = OptionParser()
#parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Process one file")
#parser.add_option("-a", action="store_true", dest="action", default=False, help="Performa action")

parser.add_option("-s", "--sources", dest="ifn_sources", metavar="FILE", help="File listing the sources")
parser.add_option("-m", "--matrix", dest="ifn_matrix", metavar="FILE", help="File giving the matrix")



(options, args) = parser.parse_args()
proj = Project(options)
proj.run()
