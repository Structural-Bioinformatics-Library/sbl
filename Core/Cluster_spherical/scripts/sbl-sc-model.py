#!/usr/bin/env python3

import pdb
import re  # regular expressions
import sys  # misc system
import os
import argparse
import subprocess
import random
import numpy as np
import warnings
import shutil
import subprocess
import os
import time
import glob
from pathlib import Path
import statistics

from multiprocess import Pool
import multiprocessing
import matplotlib.pyplot as plt
import itertools

from SBL.SESC_model import *
from SBL.SESC_prod import *
from SBL.PALSE import *
from SBL.SESC_visu import *
from SBL.Params_base import *

# prepare the commands corresponding to the R repeats
def run_one_calculation(params_run):
    return SESC_model.analysis_SESC(params_run)


# write 2 lists of x and y coords into a file, by increasing x values
def write_xy_coords_file(xx, yy, ofpath):
    pairs = sorted(zip(xx, yy), key=lambda p: p[0])
    with open(ofpath, "w") as f:
        for x, y in pairs:
            f.write(f"{x} {y}\n")

# Main
# i ##############################################################################
class Project:
    def __init__(self, options):
        # warnings.simplefilter("ignore")
        self.m_options = options

        self.m_options.m_bfgs = self.m_options.m_bfgs.upper()

    def prepare_eta_values(self):
        etas = None
        a=0.1; b=0.9; n=None
        if self.m_options.m_etas_n is not None:

            if len(self.m_options.m_etas_n)==3:
                a = self.m_options.m_etas_n[0]; b = self.m_options.m_etas_n[1]; n = self.m_options.m_etas_n[2]
            elif len(self.m_options.m_etas_n)==1:
                n = int(self.m_options.m_etas_n[0])
            assert(n >= 2);
            etas = np.linspace(a, b, n)

        elif self.m_options.m_etas_g is not None:
            if len(self.m_options.m_etas_g)==3:
                a = self.m_options.m_etas_g[0]; b = self.m_options.m_etas_g[1]; gap = self.m_options.m_etas_g[2]
            elif len(self.m_options.m_etas_g)==1:
                gap = self.m_options.m_etas_g[0]
            n = int(np.floor((b - a) / gap)) + 1
            assert(n >= 2);
            etas = np.linspace(a, b, n)
        else:
            etas = self.m_options.m_etas
        return etas

    def prepare_params_run(self, ifpaths, etas):
        params_run_list = []
        for eta in etas:
            assert(eta>0 and eta<1)
            for ifpath in ifpaths:
                ioi_tuple = IOI_tuple(ifpath, self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
                params_run = Params_run_SESC(ioi_tuple, eta, self.m_options)
                # store params_run if (i) we resume and the log does not exist (ii) we are not in resume mode
                if self.m_options.m_resume is False or not params_run.log_exists():
                    params_run_list.append( params_run )
                    if self.m_options.m_resume:
                         params_run.write( ("Combo %s and eta=%.2f was missing" % (ifpath, eta) ) )
        if self.m_options.m_resume:
            print("Number of new calculations:", len(params_run_list))
        return params_run_list


    def prepare_ifpaths(self):
        ifpaths = []
        if len(self.m_options.m_ifpaths)>0:
            ifpaths = [f for f in self.m_options.m_ifpaths if os.path.exists(f)]
        elif self.m_options.m_idpath:
            ifpaths = glob.glob( ("%s/*.txt" % self.m_options.m_idpath) )
        else:
            sys.exit("I need a spec for input files, with -f or -F. exiting.")
        return ifpaths

    # assemble one tex file per input file/cluster
    def stats_mode(self, dpath):
        ioi_tuple = IOI_tuple(None, dpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
        params_base = Params_base(ioi_tuple)

        ifpaths = self.prepare_ifpaths()
        fnames = [re.sub(r"\.[\w]+", "", os.path.basename(f), ) for f in ifpaths]
        for fname_ns in fnames:
            SESC_prod.per_file_plot(dpath, params_base, fname_ns)
            SESC_prod.per_file_tex_report(dpath, fname_ns)

    # combines the input params {input files, eta values, etc} and run
    def run_mode(self):
        clusters_stats = []
        etas = self.prepare_eta_values()
        ifpaths = self.prepare_ifpaths()

        params_run_list = self.prepare_params_run(ifpaths, etas)
        # clusters_stats = pool.starmap(run_one_calculation, params_run_list) # an entry must be a tuple
        #clusters_stats = pool.map(run_one_calculation, params_run_list)
        if self.m_options.m_noparflag is False:
            pool = multiprocessing.Pool()  # Create a multiprocessing Pool
            clusters_stats = pool.map(SESC_model.analysis_SESC, params_run_list)
            pool.close()  # Close the pool
            pool.join()  # Wait for all processes to finish
        else:
            for p in params_run_list:
                print(p.get_ifname())
                clusters_stats.append(SESC_model.analysis_SESC(p))

        # NB:
        #input file name:  clusters_stats[0].m_ifpath
        #traj file name: clusters_stats[0].m_stats_exact.m_traj_ofpath
        if self.m_options.m_mode == "run-stats":
            traj_list = [c.m_stats_exact.m_traj_ofpath for c in clusters_stats]
            visu = SESC_visu(traj_list, self.m_options.m_odpath)
            visu()

    def run(self):
        # fix the tag for scipy
        method = self.m_options.m_bfgs.upper()
        assert(method == "LBFGS" or method == "L-BFGS-B")

        if self.m_options.m_mode == "run" or self.m_options.m_mode == "run-stats":
            self.run_mode()

        elif self.m_options.m_mode == "stats":
            assert(self.m_options.m_idpath is not None)
            self.stats_mode(self.m_options.m_idpath) # , self.m_options.m_pattern)

        elif self.m_options.m_mode == "glob":
            SESC_prod.glob_analysis(self.m_options.m_odpath)

        elif self.m_options.m_mode == "visu":
            assert(len(self.m_options.m_etas)>0)
            assert(len(self.m_options.m_ifpaths)>0)

            visu = SESC_visu(self.m_options.m_trajectories, self.m_options.m_odpath)
            visu()


##===============================================================================
# options
base_parser = SBL_base_parser.get_base_parser()
parser = argparse.ArgumentParser(description="My specific parser", parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)

parser.add_argument("--eta", type=float, nargs="+", default=[0.5], dest="m_etas", help="Eta values")
parser.add_argument("--etan", type=float, nargs="+", default=None, dest="m_etas_n", help="Num of values equally spaced; nargs=n or nargs=[a,b,n]")
parser.add_argument("--etag", type=float, nargs="+", default=None, dest="m_etas_g", help="Gap to sample eta values; nargs=gap or nargs=[a,b,gap]")
parser.add_argument("--resume",  action="store_true", dest="m_resume",  default=False, help="Resume calculations: combinations model/eta processed iff log file absent")

parser.add_argument("--trajectories", nargs="+", default="m_trajs", help="Trajectories")
parser.add_argument("--cells",  action="store_true", dest="m_scan_cells",  default=False, help="Statistics on the cells traversed during the optim")
parser.add_argument("--rand-init",  action="store_true", dest="m_random_init", default=False, help="Use random init instead of the c.o.m.")

parser.add_argument("--mode",  default = "run", dest="m_mode", help="Mode: run stats run-stats glob visu")
parser.add_argument("--dsname",  default = None, dest="m_dsname", help="Dataset name for caption in figures")
parser.add_argument("--bfgs",  default = 'lbfgs', dest="m_bfgs", help="bfgs/BFGS or lbfgs/LBFGS")

options = parser.parse_args()
proj = Project(options)
proj.run()
