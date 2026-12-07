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

from SBL import PALSE
from PALSE import *

from SBL import SBL_plots
from SBL_plots import *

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
        self.m_exe = shutil.which(self.m_options.executable) # "sbl-cluster-k-means-cosinedist.exe"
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


    def run_stats(self):
        if len(self.m_options.idirs) != 1:
            sys.exit("Provide the directory containing the xml files with option -d")

        # 1. collect all files in the directory passed as argument
        print(self.m_options.idirs[0])
        where = ("%s/*__stats.xml" % self.m_options.idirs[0])
        files = glob.glob( where )
        print("Num files: ", len(files))

        # 2. find out: list of values of k; list of list of files with a given k
        pattern = re.compile(r".*-k(\d+)-rep\d+__stats\.xml")
        groups = defaultdict(list)
        for f in files:
            match = pattern.search(f)
            if match:
                k_tag = match.group(1)  # e.g. 'k3' yields 3
                groups[k_tag].append(f)
        k_values = list(groups.keys())       # list of values of
        files_with_k = list(groups.values()) # list of list of files having the same value k

        # zip(k_values, files_with_k): does not work since k_values are strings. form sorted pairs
        pairs = [ (int(k_values[i]), files_with_k[i]) for i in range(0, len(k_values))]
        pairs = sorted(pairs, key = lambda x: x[0])

        # 3. using PALSE, extract the stats of interest
        # pattern = r".*k5.*\.xml$" # pass regexp to load/create the DB
        # database.load_from_directory(self.m_options.idirs[0], pattern)
        # vals = PALSE_DS_manipulator.convert_listoflists_to_list(cost_ave)
        mu_k = []; sigma_k = []
        map_k2list_of_values = defaultdict(list)
        for (k, files_k) in pairs:
            database = PALSE_xml_DB()
            database.load_from_files( files_k )
            cost_ave_values  = database.get_all_data_values_from_database("cost_ave", float) # no parsing
            # xfc: use PALSE
            flat = [x[0] for x in cost_ave_values]

            cost_ave_mu = np.mean(cost_ave_values); mu_k.append(cost_ave_mu)
            cost_ave_sigma = np.std(cost_ave_values); sigma_k.append(cost_ave_sigma)
            map_k2list_of_values[int(k)] = flat

        SBL_plots.plot_x_y_stdevy( map_k2list_of_values.keys(), mu_k, sigma_k, "k", "Average (ave_k)", "Average SphericalKM++ cost vs k,  with Std Dev Error Bars", view=True)

        ks = list(map_k2list_of_values.keys())

        values = [map_k2list_of_values[k] for k in ks]

        with_bounds=True
        SBL_plots.plot_x_y_boxplot(ks, values, with_bounds,  "k", "Phi_k", "SphericalKM++ cost vs k", view=True)
        SBL_plots.plot_x_y_violinplot(ks, values, "k", "Phi_k", "SphericalKM++ cost vs k", view=True)

        # # --- Boxplot (moustache plot) ---
        # plt.figure(figsize=(8, 4))
        # plt.boxplot(values, labels=ks, showmeans=True)
        # plt.xlabel("k")
        # plt.ylabel("Values")
        # plt.title("Boxplot (moustache plot)")

        # # --- Compute minima ---
        # mins = [min(v) for v in values]
        # maxs = [max(v) for v in values]
        # # --- Overlay minima ---
        # plt.plot(range(1, len(ks)+1), mins, "ro-", label="Min values")
        # plt.plot(range(1, len(ks)+1), maxs, "ro-", label="Max values")

        # # "ro-" = red dots connected by line
        # plt.show()

        # --- Violin plot ---
        # plt.figure(figsize=(8, 4))
        # plt.violinplot(values, positions=range(1, len(ks) + 1), showmeans=True, showmedians=True)
        # plt.xticks(range(1, len(ks) + 1), ks)
        # plt.xlabel("k")
        # plt.ylabel("Values")
        # plt.title("Violin plot")
        # plt.show()

    def run_calculations(self):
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
            if fdir == "":
                fdir = "."
            fname = re.sub(r"\..*$","", fname)
            odir_prefix = "results-%s--repeats%s" % (fname, self.m_options.R)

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
            self.run_calculations()
        elif self.m_options.mode == "stats":
            self.run_stats()
        else:
            sys.exit("Specify mode:run stats")

##===============================================================================
#options
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter, allow_abbrev=False)

parser.add_argument("--exe", dest="executable", default="sbl-cluster-k-means-euclid.exe", help="Executable: sbl-cluster-k-means-euclid.exe sbl-cluster-k-means-cosinedist.exe sbl-cluster-k-means-euclid-eigen.exe sbl-cluster-k-means-lrmsd.exe...")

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
