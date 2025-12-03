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

    def stats_mode(self, dpath):
        ioi_tuple = IOI_tuple(None, dpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
        params_base = Params_base(ioi_tuple)

        # pattern_str = fr"^{pattern}.*\.xml"
        # regex = re.compile(pattern_str)
        # files1 = [p for p in Path(dpath).iterdir() if regex.match(p.name)]
        # files2 = [p for p in os.listdir(dpath) if regex.match(p)]
        # print(len(files1), len(files2))

        #where = "%s/*%s*.xml" % (dpath, pattern)
        where = f"{dpath}/*xml"
        files3 = glob.glob(where)

        etas_unique=[]
        for f in files3:
            m = re.search(r'sesceta(\d+dot\d+)', f)
            if m:
                val = m.group(1); val = float(val.replace("dot", "."))
                etas_unique.append(val)
        etas_unique = sorted(list(set(etas_unique)))
        #print(etas_unique)

        database = PALSE_xml_DB()
        database.load_from_files(files3)
        etas = [x[0] for x in database.get_all_data_values_from_database("eta", float)]

        if len(etas)==0:
            sys.exit("no eta values found: exiting. check the input direcotry and the xml files.")

        bfgs_algo = [x[0] for x in database.get_all_data_values_from_database("algo-xBFGS")]
        assert(len(set(bfgs_algo))==1)

        fnames = [x[0] for x in database.get_all_data_values_from_database("fname")]
        values_bfgs  = [x[0] for x in database.get_all_data_values_from_database("xBFGS-value", float)]
        values_exact  = [x[0] for x in database.get_all_data_values_from_database("Exact-value", float)]
        time_ratios = [x[0] for x in database.get_all_data_values_from_database("Ratio-time-exact-xBFGS", float)]
        values_ratios =  [x[0] for x in database.get_all_data_values_from_database("Ratio-values-exact-xBFGS", float)]
        outlier_SESC_mean_cost =  [x[0] for x in database.get_all_data_values_from_database("Outlier-SESC-ave-cost", float)]
        outlier_SESC_num       =  [x[0] for x in database.get_all_data_values_from_database("Outlier-SESC-num", int)]
        outlier_COM_mean_cost =  [x[0] for x in database.get_all_data_values_from_database("Outlier-COM-ave-cost", float)]
        outlier_COM_num       =  [x[0] for x in database.get_all_data_values_from_database("Outlier-COM-num", int)]
        outlier_num_ratio     = [outlier_COM_num[i]/float(outlier_SESC_num[i]) for i in range(0, len(outlier_COM_num))]

        R2_bfgs  = [x[0] for x in database.get_all_data_values_from_database("xBFGS-R2", float)]
        R2_exact  = [x[0] for x in database.get_all_data_values_from_database("Exact-R2", float)]

        dist_exact_to_bfgs = [x[0] for x in database.get_all_data_values_from_database("Distance-exact-xBFGS", float)]
        dist_exact_to_pm = [x[0] for x in database.get_all_data_values_from_database("Distance-exact-PM", float)]

        print(etas)
        print(values_exact)
        print(values_bfgs)

        # Comparison of BFGS and exact
        title = f"{self.m_options.m_dsname}: comparison of F_eta and squared radius R2"
        ofpath = f"{dpath}/{self.m_options.m_dsname}-SC-values-R2-function-of-eta.png"
        SESC_prod.plot_eva_four_curves(etas,values_bfgs, values_exact, R2_bfgs, R2_exact, params_base, title, ofpath)

        # stacked barplot
        title = f"{self.m_options.m_dsname}: num. steps by type in Exact"
        ofpath = f"{dpath}/{self.m_options.m_dsname}-SC-stacked-barplot.png"

        xml_data_list = []
        for fpath in files3:
            lines = open(fpath).readlines()
            traj = [line for line in lines if re.search(r"^<traj-segments>", line.rstrip())]
            print(fpath, len(traj))
            assert(len(traj)==1)
            xml_data_list.append(traj[0])
        SESC_prod.eta_to_stacked_barplot(etas, xml_data_list, params_base, title, ofpath)

        ## Time ratios
        title = f"{self.m_options.m_dsname}: time ratio Exact/%s" % bfgs_algo[0]
        ofpath = f"{dpath}/{self.m_options.m_dsname}-SC-time-ratios.png"
        SESC_prod.eta_to_scatter(etas, time_ratios, params_base, "eta", "Time ratio", title, ofpath)

        ## Outliers
        title = f"Average SESC outlier cost for {self.m_options.m_dsname}"
        ofpath = f"{dpath}/{self.m_options.m_dsname}-SC-mean-SESC-outlier-cost.png"
        SESC_prod.eta_to_scatter(etas, outlier_SESC_mean_cost, params_base, "eta", "Mean SESC outlier cost", title, ofpath)
        #ofpath_ascii = f"{dpath}/{self.m_options.m_dsname}-SC-mean-SESC-outlier-cost-ascii.txt"
        # write_xy_coords_file(etas, outlier_SESC_mean_cost, ofpath_ascii)

        title = f"Average COM outlier cost for {self.m_options.m_dsname}"
        ofpath = f"{dpath}/{self.m_options.m_dsname}-SC-mean-COM-outlier-cost.png"
        SESC_prod.eta_to_scatter(etas, outlier_COM_mean_cost, params_base, "eta", "Mean SESC outlier cost", title, ofpath)

        title = f"Num. of outliers: num(COM)/num(SESC) for {self.m_options.m_dsname}"
        ofpath = f"{dpath}/{self.m_options.m_dsname}-SC-outlier-num-ratio.png"
        SESC_prod.eta_to_scatter(etas, outlier_num_ratio, params_base, "eta", "#Outliers(COM)/#Outliers(SESC)", title, ofpath)

        # Useless: all Feta values \sim 1
        # title = f"Values ratio Exact/BFGS for {self.m_options.m_dsname}"
        # ofpath = f"{dpath}/{self.m_options.m_dsname}-SC-Feta-ratios.png"
        # SESC_prod.eta_to_scatter(etas, values_ratios, params_base, "eta", "Value ratio", title, ofpath)

        # Distances
        title = rf"Distances OptExact x (OptBFGS,ProjMedian) to OptExact for {self.m_options.m_dsname}"
        ofpath = f"{dpath}/{self.m_options.m_dsname}-SC-dist-comparisons.png"
        SESC_prod.eta_to_scatter_two(etas, dist_exact_to_bfgs,dist_exact_to_pm , params_base, title, ofpath)
        SESC_prod.tex_report(dpath, self.m_options.m_dsname)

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

    def run_mode(self):
        clusters_stats = []
        etas = self.prepare_eta_values()

        ifpaths = []
        if len(self.m_options.m_ifpaths)>0:
            ifpaths = [f for f in self.m_options.m_ifpaths if os.path.exists(f)]
        elif self.m_options.m_idpath:
            ifpaths = glob.glob( ("%s/*.txt" % self.m_options.m_idpath) )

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
            if self.m_options.m_dsname is None:
                sys.exit("Dataset name mandatory for plot and figs in the latex report. exiting.")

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
