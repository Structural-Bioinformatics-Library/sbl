#! /usr/bin/python -W ignore

import pdb
import re  #regular expressions
import sys #misc system
import os
import argparse
import subprocess
import random
import numpy as np

from SBL import SBL_PDB_toolbox
from SBL_PDB_toolbox  import SBL_PDB_toolbox



class Project:
    def __init__(self, options):
        self.options = options
        self.file_to_chains = dict()



    def run(self):
        for f in self.options.fnames:
            for a in self.options.actions:
                if a == 'c':
                    SBL_PDB_toolbox.list_chains(f)
                if a == 'h':
                    SBL_PDB_toolbox.list_helices(f)


##================================================================================
#options
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-f", "--fnames", nargs='+', dest="fnames", help="fname")
# parser.add_argument("-c", "--chains", nargs='+', dest="chains", help="Chains selector")
parser.add_argument("-a", dest="actions", nargs='+', default=['c'], help="Actions: c:chains h:helices")

options = parser.parse_args()
proj   = Project(options)
proj.run()
