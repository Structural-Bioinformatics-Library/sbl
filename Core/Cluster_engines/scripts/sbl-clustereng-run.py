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
import shutil

from multiprocess import Pool
import multiprocessing
import matplotlib.pyplot as plt
import itertools

import subprocess
import os
import time
import glob


#nb:  *args syntax in Python means 'pack all extra positional arguments into a tuple'
def run_external(executable, *args):
    """Run an external executable with given args, return stdout."""
    #sys.exit( ([executable] + list(args)) )
    # like: subprocess.run(["ls", "-l", "somefile.txt", "3"])
    result = subprocess.run(
        [executable] + list(args),
        capture_output=True, text=True
    )
    return result.stdout.strip()

def parallel_calculation_of_repeats(commands):
    with multiprocessing.Pool() as pool:
        # NB: starmap unpacks commands into (i) first arg: "ls" (ii) remaining args: arg1, arg2...
        results = pool.starmap(run_external, commands)  # each pair = (executable, arg1, arg2, ...)
    print(results)
    print(len(results))

class Project:
    def __init__(self, options):
        # warnings.simplefilter("ignore")
        self.m_options = options
        self.m_models = []
        self.m_exe = shutil.which("sbl-cluster-k-means-cosinedist.exe")
        assert(self.m_exe is not None)

    # prepare the commands corresponding to the R repeats
    def run_model(self, fpath_model, odir):
        R = self.m_options.R
        print(R)

        # commands = [(self.m_exe, "-f", fpath_model, "--n_iter", "-300", "--algo", "rrt", "--delta", "0.05", "--odir", odir, "--repeat", str(i)) for i in range(R)]
        k = 5
        kmin = self.m_options.kspec[0]; kmax = self.m_options.kspec[1];  knum = self.m_options.kspec[2];
        tmp = [int(i) for i in np.linspace(kmin,kmax,knum, dtype=int)]

        kvals = sorted(list(set(tmp))) # to avoid duplicates if any
        sys.exit(kvals)

        commands = [(self.m_exe, "--points-file", fpath_model, "--k-means-k", str(k), "-d", odir, "-o", "rep0")] # , str(i)) for i in range(R)]
        #print(' '.join(commands[0]))
        #sys.exit(commands[0])

        parallel_calculation_of_repeats(commands)

    def run(self):
        # collect the models to be processed and check
        if len(self.m_options.idirs)>0:
            for idir in self.m_options.idirs:
                tmp = glob.glob( ("%s/*domains.txt" % idir) )
                self.m_models = self.m_models + tmp
        # list of models passed directly
        elif len(self.m_options.ifpaths)>0:
            self.m_models = self.m_options.ifpaths
        print("Models found:", self.m_models)
        if len(self.m_models)==0:
            sys.exit("Exiting since no model was passed -- see options -f and -d")

        if len(self.m_options.kspec)!=3:
            sys.exit("I need kmin,kmax,num-k passed to --kspec")

        # process all models: for each of them, call the executable
        for fpath_model in self.m_models:
            print(fpath_model)
            assert( os.path.exists(fpath_model) )

            (fdir,fname) = os.path.split(fpath_model)
            odir_prefix = "results"

            odir = "%s/%s" % (fdir,odir_prefix)
            print("Output directory is ", odir)
            if not os.path.exists(odir):
                cmd = "mkdir -p %s" % odir
                os.system(cmd)

            # run calculations on the mode, R times
            # todo simon: replace ls by the name of the executable called
            self.run_model(fpath_model, odir)



##===============================================================================
#options
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter, allow_abbrev=False)

# parser.add_argument("-pm", "--parallel-mode", default="map", dest="pm", help="Parallel mode: map, imap, map_async")

#parser.add_argument("-D", "--Idir", default=None, dest="Idir", help="Directory of directories")
# parser.add_argument("-a", "--action", dest="action", default='arity', help="Actions: pLDDT/plddt arity/packing null/UF null model")
# parser.add_argument("--quant", nargs='+', default=[], type=float, dest="quantiles", help="Quantiles")

parser.add_argument("-f", "--ifpaths", nargs='*', default=[], dest="ifpaths", help="List of input file names ie finishing with --start.txt")
parser.add_argument("-d", "--idirs",  nargs='+', default=[], dest="idirs", help="input directory with input PDB/mmcif files")
parser.add_argument("-R", "--repeats", type=int, default=3, dest="R", help="Number of repeats")
parser.add_argument("--kspec", type=int, nargs='+', default=[5,100,5], dest="kspec", help="kspec:kmin, kmax, num-k")

options = parser.parse_args()
proj = Project(options)
proj.run()
