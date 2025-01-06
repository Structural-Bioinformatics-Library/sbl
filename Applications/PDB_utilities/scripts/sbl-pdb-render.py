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
        self.m_afdb = getenv_or_die("AFDB") # todo: for AF only
        assert(options.odir is not None)
        self.m_odir = options.odir

    # Exple: AF-P02652-F1-model_v4
    def render_alphafold(self, afname, odir):
        if odir is None:
            sys.exit("I need the output directory for pictures")

        pattern = r'AF-(.*?)-F1'
        #re_AF = re.compile(r"AF-([\w\d]+-F1)")
        lines = open(afname).readlines()
        fpaths_pdb = []
        for line in lines:
            matches = re.findall(pattern, line.rstrip())
            if len(matches)== 0:
                continue

            for m in matches:
                cmd = "find %s -name \"*%s*.pdb\"" % (self.m_afdb, m)
                found = os.popen(cmd).readlines()
                for ifpath in found:
                    fpaths_pdb.append ( ifpath.rstrip() )

        # render them all after removing duplicates
        print("Found ", fpaths_pdb)
        unique = list(set(fpaths_pdb))

        odir = "%s"  % self.m_odir
        self.m_options.AFcoloring = True
        ofpaths = SBL_pymol_toolbox.pymol_render_many(unique, odir, self.m_options.AFcoloring, True)
        print("done\n")

    def run(self):
        if self.m_options.afname:
            self.render_alphafold(self.m_options.afname, self.m_options.odir)
        elif self.m_options.idir:
             fpaths_pdb = glob.glob(os.path.join(self.m_options.idir, "*.pdb"))
             print(fpaths_pdb)
             ofpaths = SBL_pymol_toolbox.pymol_render_many(fpaths_pdb, self.m_odir, self.m_options.AFcoloring, True)


##================================================================================
#options
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-i", "--idir", default=None, dest="idir", help="Input  directory with input pdb/mmcif files")
parser.add_argument("-o", "--odir", default=None, dest="odir", help="Output directory for the images")

parser.add_argument("-f", "--fnames", nargs='*', default=[], dest="fnames", help="fname")

parser.add_argument("-F", "--fname", dest="fname", default=None,   help="File listing the pdb filenames")
parser.add_argument("-A", "--afname", dest="afname", default=None, help="File listing the AF filenames. NB: requires env. variable AFDB to spot the PDB files")

parser.add_argument("--AFc", action="store_true", dest="AFcoloring", default=False, help="Use AlphaFold pLDDT coloring")


options = parser.parse_args()
proj   = Project(options)
proj.run()
