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
import glob

from multiprocess import Pool
import multiprocessing
import matplotlib.pyplot as plt
import itertools

import pandas as pd

from SBL.AF_pLDDT import *
from SBL.AF_filtrations import *
from SBL.Union_find_null_model import *

from SBL.Params_cmdl_parser import *
from SBL.AF_filtrations_batch import *

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

# tmp
#i################################################################################

# class AF_imode:
#     def __init__(self, verb, dpm, view):
#         self.m_verbose = verb
#         self.m_dump_per_model = dpm
#         self.m_viewflag = view

#  rf = AF_filtrations_analysis(fname, self.m_options.radii, self.m_options.quantiles, af_imode, self.m_options.B_factor_range, self.m_options.pval_alpha, self.m_options.odir)

# main
#i################################################################################

class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.m_options = options
        self.m_file_to_chains = dict()

    def run(self):
        odpath = None

        # Preparation: collect directories
        idirs = []
        if len(self.m_options.m_idpaths)>0:
            idirs = self.m_options.m_idpaths
            odpath = os.path.split(idirs[0])[0]# os.path.dirname(idirs[0])
        elif self.m_options.m_Idir is not None:
            odpath = self.m_options.m_Idir
            for fd in os.listdir(self.m_options.m_Idir):
                dpath = self.m_options.m_Idir + "/" + fd
                if not os.path.isdir(dpath):
                    continue
                idirs.append( dpath )

        # Null model, no file needed
        if self.m_options.m_mode.lower() == "null":
            if len(self.m_options.m_idpaths)==1:
                odpath = self.m_options.m_idpaths[0]
            else:
                odpath = "/tmp"

            fpath = "%s/N%s-range%d-%s.pdb" % (odpath, self.m_options.m_N, self.m_options.m_nm_range, self.m_options.m_nm_mode)
            cmd = "touch %s" % fpath
            os.system(cmd)

            # old
            #params_run = Params_run_AF(fpath, self.m_options.radii, self.m_options.quantiles, self.m_options.B_factor_range, self.m_options.dump_per_model)
            #params_run.set_params_int(params_int)
            # old rf = AF_filtrations_analysis(fpath, self.m_options.radii, self.m_options.quantiles, af_imode, self.m_options.B_factor_range, self.m_options.odpath)
            params_run = Params_run_AF(None, odpath, self.m_options.verbose_level, self.m_options.view, self.m_options.log, self.m_options)
            #params_run.set_params(self.m_options.m_radii, self.m_options.m_quantiles, self.m_options.m_B_factor_range, self.m_options.m_pval_alpha, self.m_options.m_dump_per_model)

            rf = AF_filtrations_analysis(params_run)
            rf.set_persistence_thresholds([0.5]) # do not plot persistent points for the null model simulation
            rf.UF_null_model(self.m_options.m_N, self.m_options.m_nm_range, self.m_options.m_nm_mode)

            cmd = "rm %s" % fpath
            os.system(cmd)

        # Null model: p-values
        elif self.m_options.m_pval_N_range is not None:
            B=2000
            if  len(self.m_options.m_pval_N_range) != 2:
                print("Provide the values for nmin and nmax")
                files  = glob.glob( ("%s/pval-B%s/*" % (getenv_or_die("afdb"), B) ))
                files_str = ' '.join(files)
                #nums = re.findall(r"-n[\d+]\.txt", files_str)
                nums = [int(n) for n in re.findall(r"-n(\d+)\.txt", files_str)]
                nmin = min(nums); nmax = max(nums)
                print("min and max values available in the database are ", nmin, nmax)
                return

            nmin = min(self.m_options.m_pval_N_range[0], self.m_options.m_pval_N_range[1])
            nmax = max(self.m_options.m_pval_N_range[0], self.m_options.m_pval_N_range[1])
            UF_null_model.compute_max_Ck_muk_table(nmin, nmax, B)


        # Work on a list of PDB files
        elif self.m_options.m_ifpaths:
            # af_imode = AF_imode(self.m_options.m_verbose, True, self.m_options.m_view_per_model)

            for fpath in self.m_options.m_ifpaths:
                if self.m_options.m_mode.lower() == "plddt":
                    AF_pLDDT_parallel.AF_pLDDT_one_file(fpath, True, True)

                elif re.search("^filt", self.m_options.m_mode.lower()):
                    params_run = Params_run_AF(fpath, odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag, self.m_options)
                    #params_run.set_params(self.m_options.m_radii, self.m_options.m_quantiles, self.m_options.m_B_factor_range, self.m_options.m_pval_alpha, self.m_options.m_dump_per_model)
                    rf = AF_filtrations_analysis(params_run)
                    rf.run()

        # Work on a list of directories
        elif len(idirs)>0:
            # used to pass the interaction params to be used to create the params_run
            #params_interaction = Params_interaction(odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
            params_run = Params_run_AF(None, odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag, self.m_options)
            #params_run.set_params(self.m_options.m_radii, self.m_options.m_quantiles, self.m_options.m_B_factor_range, self.m_options.m_pval_alpha, self.m_options.m_dump_per_model)

            tex = ""
            for idpath in idirs:
                idpath = re.sub("/$", "", idpath) #remove last /, if any
                if self.m_options.m_mode.lower() == "plddt":
                    AF_pLDDT_parallel.AF_pLDDT_directory_parallel(idpath)

                elif re.search("^filt", self.m_options.m_mode):
                    AF_filtrations_static.AF_filtrations_directory(idpath, params_run, self.m_options.m_no_parallelism)

                elif self.m_options.m_mode == "cluster":
                    AF_filtrations_static.AF_filtrations_directory_EMD_clustering(idpath, self.m_options.m_filtered_structures, params_run)

                elif self.m_options.m_mode == "sample-arity-map":
                    AF_filtrations_static.AF_filtrations_directory_sample_arity_map(idpath,  params_run, self.m_options.m_no_parallelism)

                elif self.m_options.m_mode == "aacount":
                    AA_count.protein_size_per_genome(idpath)

                else:
                    print( ("Action " + self.m_options.m_mode + " is unknown") )



##================================================================================
#options
# parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter, allow_abbrev=False)
# parser.add_argument("-f", "--fnames", nargs='*', default=[], dest="fnames", help="List of PDB fnames")
# parser.add_argument("-d", "--idirs", nargs='+', default=[], dest="idirs", help="Input directory with input PDB/mmcif files")
# parser.add_argument("--odpath", default=None, dest="odpath", help="Output directory")
# parser.add_argument("-v", action="store_true", dest="verbose", default=False, help="Verbose")
# parser.add_argument("-pm", "--parallel-mode", default="map", dest="pm", help="Parallel mode: map, imap, map_async")
#parser.add_argument("--idpaths", nargs='+', default=[], dest="idpaths", help="Input directory with input PDB/mmcif files")


base_parser = SBL_base_parser.get_base_parser()
parser = argparse.ArgumentParser(description="My specific parser", parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)

base_parser = SBL_base_parser.get_base_parser()
parser = argparse.ArgumentParser(description="My specific parser",  formatter_class=argparse.ArgumentDefaultsHelpFormatter)
# pickup options of interest
for action in base_parser._actions:
    # replaced by --idpaths
    if '--idpath' in action.option_strings:
        continue
    if '--repeats' in action.option_strings:
        continue

    parser._add_action(action)


parser.add_argument("--idpaths", nargs='+',  dest="m_idpaths", default=[], help="Input directory with input PDB/mmcif files")
parser.add_argument("-r", "--radii", nargs='*',  dest="m_radii", type=int, default=[10],  help="Radii for UF based persistence analysis")
parser.add_argument("--quant", nargs='+', dest="m_quantiles", default=[0.25, 0.75], type=float,  help="Quantiles")
parser.add_argument("--dpm",  dest="m_dump_per_model", action="store_true", default=False, help="View per model")
parser.add_argument("--BFR", nargs='+', dest="m_B_factor_range", type=float, default=None,   help="B factor range to select a.a. in the structure. NB: pLDDT stored in the B factor column.")
parser.add_argument("--pval-alpha", dest="m_pvalue_alpha", type=float, default=0.05,  help="pvalue alpha level")


parser.add_argument("-D", "--Idir", dest="m_Idir",  default=None, help="Directory of directories")
parser.add_argument("--filter", dest="filtered_structures", help="List of PDB fnames used to restrain a directory")



parser.add_argument("--nm-N", dest="m_N", type=int, default=100,  help="Number of nodes N for the null model")
parser.add_argument("--nm-mode", dest="m_nm_mode", default='flat', help="Null model predefined types: flat twins stairs")
parser.add_argument("--nm-val-range", dest="m_nm_range", type=int,  default=100, help="Range of values sampled uniformly to define the null model")

parser.add_argument("--pval-N-range", nargs='+', dest="m_pval_N_range", type=int,  help="Range of values for which the B values of the test statistic are computed")

parser.add_argument("--mode", dest="m_mode", default='filtrations', help="Modes offered: filtrations pLDDT/plddt null pval(-table) cluster")



options = parser.parse_args()
proj   = Project(options)
proj.run()
