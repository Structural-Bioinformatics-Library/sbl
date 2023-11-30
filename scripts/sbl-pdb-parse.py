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
from  SBL_PDB_toolbox  import SBL_PDB_toolbox

class Project:
    def __init__(self, options):
        self.options = options
        self.file_to_chains = dict()

    def run(self):
        for f in self.options.fnames:
            SBL_PDB_toolbox.list_chains(f)



##================================================================================
#options
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-f", "--fnames", nargs='+', dest="fnames", help="fname")

options = parser.parse_args()
proj   = Project(options)
proj.run()
