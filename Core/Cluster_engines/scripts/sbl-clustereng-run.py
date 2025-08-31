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
from collections import defaultdict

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
        print("here",commands)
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
    def run_model(self, fpath_model, fname, odir):
        R = self.m_options.R
        print(R)

        kmin = self.m_options.kspec[0]; kmax = self.m_options.kspec[1];  knum = self.m_options.kspec[2]
        tmp = [int(i) for i in np.linspace(kmin,kmax,knum, dtype=int)]

        kvals = sorted(list(set(tmp))) # to avoid duplicates if any
        rvals = [i for i in range(0, R)]
        pairs = tuple(itertools.product(kvals, rvals))

        if self.m_options.verbose:
            print("kvals ", kvals)

        commands = []
        for k,r in pairs:
            suffix = "%s-k%d-rep%d" % (re.sub(r"\.*","",fname), k,r)

            commands.append( [self.m_exe, "--points-file", fpath_model, "--k-means-k", str(k), "-d", odir, "-o", str(suffix)] )
            if self.m_options.dry:
                print( ' '.join(commands[-1]))

        if not self.m_options.dry:
            parallel_calculation_of_repeats(commands)
        else:
            msg = "Num runs to be executed is %d" % len(commands)
            print(msg)


    def get_stat(self, files_fixed_k):
        values = []
        for f in files_fixed_k:
            # k:2000 cost_ave:0.004063 dist_ratio_d1_d2:2.277256 num_num_empty_clusters:223
            line = open(f).readlines()[0]

            pattern = re.compile(r"[-+]?\d*\.?\d+")
            numbers = pattern.findall(line)

            values.append( float(numbers[1]) )

        # compute mu and sigma
        return (np.mean(values), np.std(values))

    def run_stats(self):
        where = ("%s/*__scores.txt" % self.m_options.idirs[0])
        files = glob.glob( where )
        print("Num files: ", len(files))

        # peptide_uniprot_50_embeddings_esm2_t33_650M_UR50D-norm-k2000-rep9__scores.txt
        pattern = re.compile(r".*norm-k(\d+)-rep\d+__scores\.txt")

        groups = defaultdict(list)
        for f in files:
            match = pattern.search(f)
            if match:
                k_tag = match.group(1)  # e.g. 'k3'
                groups[k_tag].append(f)


        keys = list(groups.keys())
        values = list(groups.values())
        kvals = []
        mu_k = []; sigma_k = []
        for i in range(0, len(keys)):
            kvals.append(int(keys[i]))
            (mu, sigma) = self.get_stat(values[i])
            mu_k.append(mu)
            sigma_k.append(sigma)
        print(kvals)
        print(mu_k)
        print(sigma_k)


        plt.errorbar(
            kvals, mu_k, yerr=sigma_k,
            fmt='o',             # marker style ('o' = circle)
            ecolor='black',      # color of error bars
            elinewidth=1,        # line width of error bars
            capsize=4,           # add little end caps
            markersize=6,        # size of scatter points
            color='blue'         # marker color
        )

        plt.xlabel("k")
        plt.ylabel("Average (ave_k)")
        plt.title("Average vs k with Std Dev Error Bars")
        plt.grid(True)
        plt.show()

    def run_calcs(self):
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
            fname = re.sub(r"\..*$","", fname)
            odir_prefix = "results-%s" % fname

            odir = "%s/%s" % (fdir,odir_prefix)
            print("Output directory is ", odir)
            if not os.path.exists(odir):
                cmd = "mkdir -p %s" % odir
                os.system(cmd)

            # run calculations on the mode, R times
            # todo simon: replace ls by the name of the executable called
            self.run_model(fpath_model, fname, odir)


    def run(self):
        if self.m_options.mode == "run":
            self.run_calcs()
        elif self.m_options.mode == "stats":
            self.run_stats()
        else:
            sys.exit("Specify mode:run stats")

##===============================================================================
#options
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter, allow_abbrev=False)
parser.add_argument("--dry", action="store_true", dest="dry", default=False, help="Dry run: print commands")
parser.add_argument("-v", "--verbose", action="store_true", dest="verbose", default=False, help="Verbose")

parser.add_argument("--mode", dest="mode", help="Mode: run stats")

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
