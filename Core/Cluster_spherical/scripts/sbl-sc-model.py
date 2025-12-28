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
from SBL.SESC_prod_perfile import *
from SBL.SESC_prod_dataset import *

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

def get_models(fpaths_list):
    models = []
    lines = open(fpaths_list).readlines()
    for line in lines:
        if re.search("^#", line):
            continue
        mods = line.rstrip().split()
        models.extend(mods)
    dirname = os.path.dirname(fpaths_list)
    models = [ os.path.join(dirname, mod) for mod in models]
    return models

# Main
# i ##############################################################################
class Project:
    def __init__(self, options):
        # warnings.simplefilter("ignore")
        self.m_options = options

        self.m_options.m_bfgs = self.m_options.m_bfgs.upper()
        self.m_etas = []
        self.m_ifpaths = []

    def prepare_eta_values(self):
        a=0.1; b=0.9; n=None
        if self.m_options.m_etas_n is not None:
            if len(self.m_options.m_etas_n)==3:
                a = self.m_options.m_etas_n[0]; b = self.m_options.m_etas_n[1]; n = int(self.m_options.m_etas_n[2])
            elif len(self.m_options.m_etas_n)==1:
                n = int(self.m_options.m_etas_n[0])
            assert(n >= 2);
            self.m_etas = np.linspace(a, b, n)

        elif self.m_options.m_etas_g is not None:
            if len(self.m_options.m_etas_g)==3:
                a = self.m_options.m_etas_g[0]; b = self.m_options.m_etas_g[1]; gap = self.m_options.m_etas_g[2]
            elif len(self.m_options.m_etas_g)==1:
                gap = self.m_options.m_etas_g[0]
            n = int(np.floor((b - a) / gap)) + 1
            assert(n >= 2);
            self.m_etas = np.linspace(a, b, n)
        elif len(self.m_options.m_etas)>0:
            self.m_etas = self.m_options.m_etas


    def prepare_params_run(self, ifpaths, etas):

        rd_list = [-1] # deterministic run starting at the COM
        if self.m_options.m_random_init > 0:
            rd_list = random.sample(range(100), self.m_options.m_random_init)
            rd_list[0] = 0
        params_run_list = []

        for eta in etas:
            assert(eta>0 and eta<1)
            for ifpath in ifpaths:
                for i, rd_index in enumerate(rd_list):
                    ioi_tuple = IOI_tuple(ifpath, self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
                    params_run = Params_run_SESC(ioi_tuple, eta, self.m_options)
                    if i ==0:
                        params_run.set_rd_index(0)
                    else:
                        params_run.set_rd_index(rd_index+1) #Add one to keep 0 as base index for the barycenter.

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
            self.m_ifpaths = [f for f in self.m_options.m_ifpaths if os.path.exists(f)]

        elif self.m_options.m_ifpaths_list:
            assert(os.path.exists(self.m_options.m_ifpaths_list))
            self.m_ifpaths = get_models(self.m_options.m_ifpaths_list)

        elif self.m_options.m_idpath:
            self.m_ifpaths = glob.glob( ("%s/*.txt" % self.m_options.m_idpath) )

        else:
            sys.exit("I need a spec for input files, with -f or -F. exiting.")

    # assemble one tex file per input file/cluster
    def stats_mode(self, dpath):
        ioi_tuple = IOI_tuple(None, dpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
        params_base = Params_base(ioi_tuple)

        self.prepare_ifpaths()
        fnames = [re.sub(r"\.[\w]+", "", os.path.basename(f), ) for f in self.m_ifpaths]

        # report per file/cluster/dataset
        tex_reports = []
        for fname_ns in fnames:
            print("Processing ",fname_ns)
            SESC_prod_perfile.perfile_plot(dpath, params_base, fname_ns)
            tex_reports.append(SESC_prod_perfile.perfile_tex_report(dpath, fname_ns))

        # main tex file
        texfname_main = f"{dpath}/{self.m_options.m_dsname}-report.tex"
        fp = open(texfname_main, "w")
        fp.write( SBL_pytools_latex.latex_begin() )

        fp.write(r"\newcommand{\timeexact}{t_\text{Exact}}"+"\n")
        fp.write(r"\newcommand{\timebfgs}{ t_\text{BFGS} }"+"\n")
        fp.write(r"\newcommand{\timelbfgs}{ t_\text{LBFGS} }"+"\n")
        fp.write(r"\newcommand{\Feta}{F_{\eta}}"+"\n")

        fp.write(fr"\title{{  Report for the dataset {self.m_options.m_dsname} }}" + "\n\n")
        fp.write(r"\maketitle" + "\n")
        fp.write(r"\tableofcontents" + "\n" + r"\clearpage" + "\n\n")

        # First, some global stats
        # global analysis
        (ofname_times_tex, ofname_times_plot, ofname_values_tex, ofname_values_plot) = \
            SESC_prod_dataset.dataset_analysis(self.m_options.m_idpath, self.m_options.m_ifpaths_list, self.m_ifpaths, self.m_options.m_dsname)

        SBL_pytools_latex.latex_input(ofname_times_tex)
        fp.write( SBL_pytools_latex.tex_figure(ofname_times_plot, f"Dataset  {self.m_options.m_dsname}: ratios of running times"))

        SBL_pytools_latex.latex_input(ofname_values_tex)
        fp.write( SBL_pytools_latex.tex_figure(ofname_values_plot, f"Dataset {self.m_options.m_dsname}: ratios of function values"))

        fp.write(r"\clearpage" + "\n")

        # Second, one report per file
        for tex_file in tex_reports:
            fp.write( SBL_pytools_latex.latex_input( tex_file ) )
        fp.write( SBL_pytools_latex.latex_end() )
        fp.close()


    def run_mode(self):
        clusters_stats = []
        params_run_list = self.prepare_params_run(self.m_ifpaths,self.m_etas)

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
            visu = SESC_visu(traj_list, self.m_options.m_odpath, self.m_options.m_sphere_visu)
            visu()

    def run(self):
        self.prepare_eta_values()
        self.prepare_ifpaths()
        assert(len(self.m_ifpaths)>0)

        # fix the tag for scipy
        method = self.m_options.m_bfgs.upper()
        assert(method == "BFGS" or method == "LBFGS" or method == "L-BFGS-B")

        #if self.m_options.m_mode == "run" or self.m_options.m_mode == "run-stats":
        if len(self.m_etas)>0:
            self.run_mode()

        elif self.m_options.m_idpath is not None:
            self.stats_mode(self.m_options.m_idpath) # , self.m_options.m_pattern)

        #elif self.m_options.m_mode == "glob":
        #    SESC_prod.glob_analysis(self.m_options.m_odpath)

        elif self.m_options.m_mode == "visu":
            assert(len(self.m_options.m_etas)>0)
            assert(len(self.m_options.m_ifpaths)>0)
            visu = SESC_visu(self.m_options.m_trajectories, self.m_options.m_odpath, self.m_options.m_sphere_visu)
            visu()


##===============================================================================
# options
#base_parser = SBL_base_parser.get_base_parser()
#parser = argparse.ArgumentParser(description="My specific parser", parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)

# Select the specific arguments of interest by specifying the set of discarded options
discarded = {"--repeats", "--inclfig"}
base_parser = SBL_base_parser.get_base_parser( discarded )
parser = argparse.ArgumentParser(description="My specific parser", parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)

parser.add_argument("-F", "--Fnames", dest="m_ifpaths_list", help="fname containing clusters' names")
parser.add_argument("--eta", type=float, nargs="+", default=[], dest="m_etas", help="Eta values")
parser.add_argument("--etan", type=float, nargs="+", default=None, dest="m_etas_n", help="Num of values equally spaced; nargs=n or nargs=[a,b,n]")
parser.add_argument("--etag", type=float, nargs="+", default=None, dest="m_etas_g", help="Gap to sample eta values; nargs=gap or nargs=[a,b,gap]")
parser.add_argument("--resume",  action="store_true", dest="m_resume",  default=False, help="Resume calculations: combinations model/eta processed iff log file absent")

#parser.add_argument("--trajectories", nargs="+", default="m_trajs", help="Trajectories")
parser.add_argument("--cells",  action="store_true", dest="m_scan_cells",  default=False, help="Report statistics on the cells traversed during the optim and dump the trajectory file")
parser.add_argument("--spheres", action="store_true", dest="m_sphere_visu", default=False, help="Display sphere configurations for different etas")
parser.add_argument("--rand-init", dest="m_random_init", type=int, default=0, help="Number of trajectories randomly initialized among centers.")

parser.add_argument("--mode",  default = "run", dest="m_mode", help="Mode: run stats run-stats glob visu")
parser.add_argument("--bfgs",  default = 'lbfgs', dest="m_bfgs", help="bfgs/BFGS or lbfgs/LBFGS")

parser.add_argument("--dsname", dest="m_dsname", default="NoName", help="Dataset name--for plots at the dataset level")

options = parser.parse_args()
proj = Project(options)
proj.run()
