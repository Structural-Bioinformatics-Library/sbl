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
import glob

from SBL import SBL_PDB_toolbox
from SBL_PDB_toolbox  import SBL_PDB_toolbox

from SBL import SBL_pymol_toolbox
from SBL_pymol_toolbox  import *

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)


class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.m_options = options
        assert(options.odir is not None)
        self.m_odir = options.odir

   # Exple: AF-P02652-F1-model_v4
    def get_files_PDB(self, listing):
        lines = open(listing).readlines()
        ifpaths = []
        for line in lines:
            if re.search(r"\.pdb", line.rstrip()):
                ifpaths.append(line.rstrip())

        # render them all after removing duplicates
        print("Found ", ifpaths)
        return list(set(ifpaths))

    # Exple: AF-P02652-F1-model_v4
    def get_files_alphafold(self, listing):
        self.m_afdb = getenv_or_die("AFDB") # todo: for AF only

        self.m_options.AF_tag = True

        pattern = r'AF-(.*?)-F1'
        #re_AF = re.compile(r"AF-([\w\d]+-F1)")
        lines = open(listing).readlines()
        ifpaths = []

        for line in lines:
            matches = re.findall(pattern, line.rstrip())
            if len(matches)== 0:
                continue

            for m in matches:
                cmd = "find %s -name \"*%s*.pdb\"" % (self.m_afdb, m)
                found = os.popen(cmd).readlines()
                for ifpath in found:
                    ifpaths.append ( ifpath.rstrip() )

        # render them all after removing duplicates
        print("Found ", ifpaths)
        return list(set(ifpaths))

    def run(self):
        #pdb.set_trace()
        if not os.path.exists(self.m_odir):
            cmd = "mkdir %s" % self.m_odir
            os.system(cmd)

        ifpaths = []
        resids = None

        # convert to a list of pairs [(min_i, max_i)]
        resids_ranges_pairs = None
        if self.m_options.resids_ranges is not None:
            #a = self.m_options.resids_ranges[0]; b = self.m_options.resids_ranges[1]
            #resids = [i for i in range(min(a,b), max(a,b)+1)]
            if len(self.m_options.resids_ranges) % 2 != 0:
                raise ValueError("List must contain an even number of elements")
            resids_ranges_pairs = [(self.m_options.resids_ranges[i], self.m_options.resids_ranges[i+1]) for i in range(0, len(self.m_options.resids_ranges), 2)]

        # 1. files from the command line
        # list of files from the command line; nb: pass AF tag if needed
        if len(self.m_options.fnames)>0:
            ifpaths = self.m_options.fnames
            ofpaths = SBL_pymol_toolbox.pymol_render_many_bis(ifpaths, self.m_odir, self.m_options.B_factor_range, resids_ranges_pairs, self.m_options.AF_tag, self.m_options.chains, True)

        # 2. files listed in a file
        # list of AF files in a given file
        if self.m_options.files_AF:
            ifpaths = self.get_files_alphafold(self.m_options.files_AF)
            ofpaths = SBL_pymol_toolbox.pymol_render_many_bis(ifpaths, self.m_odir, self.m_options.B_factor_range, resids_ranges_pairs, self.m_options.AF_tag, self.m_options.chains, True)
        # list of PDB files in a given file
        elif self.m_options.files_PDB:
            ifpaths = self.get_files_PDB(self.m_options.files_PDB)
            ofpaths = SBL_pymol_toolbox.pymol_render_many_bis(ifpaths, self.m_odir, self.m_options.B_factor_range, resids_ranges_pairs, self.m_options.AF_tag, self.m_options.chains, True)

        # 3. files in a directory
        if self.m_options.idir:
            ifpaths = glob.glob(os.path.join(self.m_options.idir, "*.pdb"))
            ofpaths = SBL_pymol_toolbox.pymol_render_many_bis(ifpaths, self.m_odir, self.m_options.B_factor_range, resids_ranges_pairs, self.m_options.AF_tag, sels.m_options.chains, True)


##================================================================================
#options
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-i", "--idir", default=None, dest="idir", help="Input  directory with input pdb/mmcif files")
parser.add_argument("-f", "--fnames", nargs='*', default=[], dest="fnames",  help="List of file names on the command line")
parser.add_argument("-c", "--chains", type=str, default=None, dest="chains",  help="Chains to be rendered -- also activates col. by chain")

parser.add_argument("--AFcol", action="store_true", dest="AF_tag", default=False, help="Use AlphaFold pLDDT coloring")
parser.add_argument("-F", dest="files_PDB", default=None,   help="File listing the pdb filenames")
parser.add_argument("-A", dest="files_AF", default=None, help="File listing the AF filenames. NB: requires env. variable AFDB to spot the PDB files")
parser.add_argument("--BFR", "--range", nargs='+', type=int, dest="B_factor_range", default=[0,100], help="Bounds for plddt values")
parser.add_argument("--resid-ranges", nargs='+', type=int, dest="resids_ranges", help="Ranges of resid values -- pairs of increasing integers separated by blanks")

parser.add_argument("-o", "--odir", default="png", dest="odir", help="Output directory for the images")

options = parser.parse_args()
proj   = Project(options)
proj.run()
