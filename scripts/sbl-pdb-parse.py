#!/usr/bin/env python3

import pdb
import re  #regular expressions
import sys #misc system
import os
import argparse
import subprocess
import random
import numpy as np
import warnings

from SBL import SBL_PDB_toolbox
from SBL_PDB_toolbox  import SBL_PDB_toolbox



class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.options = options
        self.file_to_chains = dict()



    def run(self):
        pairs_pdb_listchains = []
        if self.options.fname:
            lines = open(self.options.fname,"r").read().split()
            pairs_pdb_listchains = [re.split(":", x) for x in lines]
            if self.options.to_lower:
                pairs_pdb_listchains = [ [aux[0].lower(), aux[1]] for aux in pairs_pdb_listchains]
        else:
            for f in self.options.fnames:
                pairs_pdb_listchains.append( (f, self.options.chains) )

        # list all pairs
        for p in pairs_pdb_listchains:
            print(p)
            for a in self.options.actions:
                if a == 'c':
                    SBL_PDB_toolbox.list_chains(p[0], p[1]) # pdb and list of chains
                if a == 'h':
                    SBL_PDB_toolbox.list_helices(p[0]) # pdb only


##================================================================================
#options
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-f", "--fnames", nargs='*', default=[], dest="fnames", help="fname")
parser.add_argument("-F", "--fname", dest="fname", help="File listing the pdbid:chainid to be processed")
parser.add_argument('-l', action="store_true", dest="to_lower", default=False, help="Convert filenames to lowercase")

parser.add_argument("-c", "--chains", nargs='*', dest="chains", default=[], help="Chains selector")

parser.add_argument("-a", dest="actions", nargs='+', default=['c'], help="Actions: c:chains h:helices")

options = parser.parse_args()
proj   = Project(options)
proj.run()
