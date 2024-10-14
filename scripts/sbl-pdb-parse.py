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
from multiprocess import Pool
import multiprocessing
import matplotlib.pyplot as plt
import itertools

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
        elif self.options.fnames:
            for f in self.options.fnames:
                pairs_pdb_listchains.append( (f, self.options.chains) )
        elif self.options.idir:
            cmd = "ls %s/*.pdb" % self.options.idir
            lines = os.popen(cmd).readlines()
            pairs_pdb_listchains = [(l.rstrip(), '') for l in lines]
            pdbs = [l.rstrip() for l in lines]

        # batch of files
        if "af" in self.options.actions:
            pool = multiprocessing.Pool()  # Create a multiprocessing Pool
            results = pool.map(SBL_PDB_toolbox.AF_pLDDT, pdbs)
            pool.close()  # Close the pool
            pool.join()  # Wait for all processes to finish
            merged = list(itertools.chain(*results))
            print(len(results), len(merged))
            plt.hist(merged)
            plt.show()

        # a few files
        else:
            for i in range(0, len(pairs_pdb_listchains)):
                p = pairs_pdb_listchains[i]
                for a in self.options.actions:
                    if a == 'c':
                        SBL_PDB_toolbox.list_chains(p[0], p[1]) # pdb and list of chains
                    elif a == 'h':
                        SBL_PDB_toolbox.list_helices(p[0]) # pdb only




##================================================================================
#options
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-d", "--idir", default=None, dest="idir", help="input directory with input pdb/mmcif files")
parser.add_argument("-f", "--fnames", nargs='*', default=[], dest="fnames", help="fname")
parser.add_argument("-F", "--fname", dest="fname", help="File listing the pdbid:chainid to be processed")
parser.add_argument('-l', action="store_true", dest="to_lower", default=False, help="Convert filenames to lowercase")

parser.add_argument("-c", "--chains", nargs='*', dest="chains", default=[], help="Chains selector")

parser.add_argument("-a", dest="actions", nargs='+', default=['c'], help="Actions: c:chains h:helices af:alphafold pLDDT")

options = parser.parse_args()
proj   = Project(options)
proj.run()
