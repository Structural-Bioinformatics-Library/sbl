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

from SBL.Params_base import *
from SBL.AF_filtrations_batch import *

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

# main
#i################################################################################

class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.m_options = options
        self.m_file_to_chains = dict()

    def run(self):

        # Null model, no file needed
        if self.m_options.m_mode.lower() == "null":
            if self.m_options.m_no_per_entry_files is None:
                self.m_options.m_no_per_entry_files = False
            self.m_options.m_dump_per_model = True
            self.m_options.m_verbose_level = 1

            if len(self.m_options.m_idpaths)==1:
                odpath = self.m_options.m_idpaths[0]
            else:
                odpath = "/tmp"
            fpath = "%s/N%s-range%d-%s.pdb" % (odpath, self.m_options.m_N, self.m_options.m_nm_range, self.m_options.m_nm_mode)
            cmd = "touch %s" % fpath
            os.system(cmd)

            ofname = "nullModel-N%d" % self.m_options.m_N

            ioi_tuple = IOI_tuple(ofname, self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
#                                  ofname, odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag, self.m_options)
            params_run = Params_run_AF(ioi_tuple, self.m_options)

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
                files  = glob.glob( ("%s/pval-B%s/*" % (getenv_or_die("AFDB"), B) ))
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
            # per-entry files are produced by default for each file passed
            if self.m_options.m_no_per_entry_files is None:
                self.m_options.m_no_per_entry_files = False
            # force per file dump for each file passed, unless per-entry files are disabled
            self.m_options.m_dump_per_model = not self.m_options.m_no_per_entry_files

            for fpath in self.m_options.m_ifpaths:
                if self.m_options.m_mode.lower() == "plddt":
                    AF_pLDDT_parallel.AF_pLDDT_one_file(fpath, True, True)

                elif re.search("^filt", self.m_options.m_mode.lower()):
                    ioi_tuple = IOI_tuple(fpath, self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
                    params_run = Params_run_AF(ioi_tuple, self.m_options)
                    rf = AF_filtrations_analysis(params_run)
                    rf.run()

        # Work on a list of directories
        elif len(self.m_options.m_idpaths)>0:
            # no per-entry files by default when processing directories
            if self.m_options.m_no_per_entry_files is None:
                self.m_options.m_no_per_entry_files = True
            self.m_options.m_dump_per_model = False
            self.m_options.m_verbose_level = 0

            for idpath in  self.m_options.m_idpaths:
                #ioi_tuple = IOI_tuple(idpath+"/fake.pdb", self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
                ioi_tuple = IOI_tuple(idpath, self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
                params_run = Params_run_AF(ioi_tuple, self.m_options)

                # default here is no dump per file
                self.m_options.m_dump_per_model = False

                idpath = re.sub("/$", "", idpath) #remove last /, if any
                if self.m_options.m_mode.lower() == "plddt":
                    AF_pLDDT_parallel.AF_pLDDT_directory_parallel(idpath)

                elif re.search("^filt", self.m_options.m_mode):
                    AF_filtrations_directory_static.filtrations(params_run)

                elif self.m_options.m_mode == "cluster":
                    AF_filtrations_directory_static.EMD_clustering(params_run, self.m_options.m_filtered_structures)

                elif self.m_options.m_mode == "sample-arity-map":
                    AF_filtrations_directory_static.sample_arity_map(params_run)

                elif self.m_options.m_mode == "aacount":
                    AA_count.protein_size_per_genome(idpath)

                else:
                    print( ("Action " + self.m_options.m_mode + " is unknown") )


##================================================================================

def main():
    discarded = {"--idpath", "--repeats"}
    base_parser = SBL_base_parser.get_base_parser(discarded)
    parser = argparse.ArgumentParser(description="My specific parser",  parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)


    parser.add_argument("--idpaths", nargs='+',  dest="m_idpaths", default=[], help="Input directory with input PDB/mmcif files")
    parser.add_argument("--radii", nargs='*',  dest="m_radii", type=int, default=[10], help="Radii for UF based persistence analysis")
    parser.add_argument("--quantiles", nargs='+', dest="m_quantiles", default=[0.25, 0.75], type=float,  help="Quantiles")
    parser.add_argument("--dpm",  dest="m_dump_per_model", action="store_true", default=False, help="View per model")
    # default None: resolved to True with --idpaths, False otherwise (see Project.run)
    parser.add_argument("--no-per-entry-files", dest="m_no_per_entry_files", action="store_true", default=None, help="Do not write any per-entry figure/pdf/txt file; only the Abstraqt .pdb is kept. Default: on with --idpaths, off otherwise")
    parser.add_argument("--per-entry-files", dest="m_no_per_entry_files", action="store_false", help="Force writing per-entry files (overrides the --idpaths default)")
    parser.add_argument("--BFR", nargs='+', dest="m_B_factor_range", type=float, default=None,   help="B factor range to select a.a. in the structure. NB: pLDDT stored in the B factor column.")
    parser.add_argument("--pval-alpha", dest="m_pvalue_alpha", type=float, default=0.05,  help="pvalue alpha level")
    parser.add_argument("--pval-cc-size", dest="m_pvalue_cc_size", type=int, default=20,  help="Min cc size triggering a pvalue calculation")
    parser.add_argument("--AIU", "--aiu",   dest="m_AIU_pred", action="store_true", default=False, help="Perform the AIU pred analysis per c.c.")

    parser.add_argument("--filter", dest="m_filtered_structures", help="List of PDB fnames used to restrain a directory")
    parser.add_argument("--nm-N", dest="m_N", type=int, default=100,  help="Number of nodes N for the null model")
    parser.add_argument("--nm-mode", dest="m_nm_mode", default='flat', help="Null model predefined types: flat twins stairs")
    parser.add_argument("--nm-val-range", dest="m_nm_range", type=int,  default=100, help="Range of values sampled uniformly to define the null model")

    parser.add_argument("--pval-N-range", nargs='+', dest="m_pval_N_range", type=int,  help="Range of values for which the B values of the test statistic are computed")

    parser.add_argument("--mode", dest="m_mode", default='filtrations', help="Modes offered: filtrations pLDDT/plddt null pval(-table) cluster")


    options = parser.parse_args()
    proj   = Project(options)
    proj.run()

if __name__ == '__main__':
    main()
