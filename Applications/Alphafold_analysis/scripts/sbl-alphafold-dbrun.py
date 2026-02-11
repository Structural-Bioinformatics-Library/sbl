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
from SBL.AF_scoring import *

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

        # secure the access to the file containing the weights of the scoring function
        if self.m_options.weights_path is not None:
            self.m_joblib = self.m_options.weights_path
        else:
            self.m_sbl = getenv_or_die("SBL_DIR")
            tmp = f"{self.m_sbl}/Applications/Alphafold_analysis/scripts/abstraqt.joblib"
            if os.path.exists(tmp):
                self.m_joblib = tmp
        if self.m_joblib is None:
            sys.exit( "Weights scores file could not be found; exiting" )

        # also need to secure the access to reliability.txt
        where  = os.path.dirname(self.m_joblib)
        self.m_reliability = f"{where}/reliability.txt"
        assert(os.path.exists(self.m_reliability))

    def run(self):
        # Instatiate Abstraqt class (and crash if it does not work)
        model = Abstraqt.load(self.m_joblib)
        model.score2d_fn = self.m_reliability

        # Null model, no file needed
        if self.m_options.m_mode.lower() == "null":
            if len(self.m_options.m_idpaths)==1:
                odpath = self.m_options.m_idpaths[0]
            else:
                odpath = "/tmp"
            fpath = "%s/N%s-range%d-%s.pdb" % (odpath, self.m_options.m_N, self.m_options.m_nm_range, self.m_options.m_nm_mode)
            cmd = "touch %s" % fpath
            os.system(cmd)

            ofname = "nullModel-N%d" % self.m_options.m_N
            params_run = Params_run_AF(ofname, odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag, self.m_options)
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
            # force per file dump for each file passed
            self.m_options.m_dump_per_model = True

            for fpath in self.m_options.m_ifpaths:
                if self.m_options.m_mode.lower() == "plddt":
                    AF_pLDDT_parallel.AF_pLDDT_one_file(fpath, True, True)
                    outpdb_path = fpath.replace(".pdb", "-abstraqt.pdb")
                    corr_out_fn = fpath.replace(".pdb", "-abstraqt-corr.pdf")
                    model.predict_pdb(fpath, outpdb_path, corr_out_fn=corr_out_fn)

                elif re.search("^filt", self.m_options.m_mode.lower()):
                    ioi_tuple = IOI_tuple(fpath, self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
                    params_run = Params_run_AF(ioi_tuple, self.m_options)
                    rf = AF_filtrations_analysis(params_run)
                    rf.run()

        # Work on a list of directories
        elif len(self.m_options.m_idpaths)>0:
            for idpath in  self.m_options.m_idpaths:
                ioi_tuple = IOI_tuple(idpath+"/fake.pdb", self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag)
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
    parser.add_argument("--BFR", nargs='+', dest="m_B_factor_range", type=float, default=None,   help="B factor range to select a.a. in the structure. NB: pLDDT stored in the B factor column.")
    parser.add_argument("--pval-alpha", dest="m_pvalue_alpha", type=float, default=0.05,  help="pvalue alpha level")


    parser.add_argument("--filter", dest="m_filtered_structures", help="List of PDB fnames used to restrain a directory")
    parser.add_argument("--nm-N", dest="m_N", type=int, default=100,  help="Number of nodes N for the null model")
    parser.add_argument("--nm-mode", dest="m_nm_mode", default='flat', help="Null model predefined types: flat twins stairs")
    parser.add_argument("--nm-val-range", dest="m_nm_range", type=int,  default=100, help="Range of values sampled uniformly to define the null model")

    parser.add_argument("--pval-N-range", nargs='+', dest="m_pval_N_range", type=int,  help="Range of values for which the B values of the test statistic are computed")

    parser.add_argument("--mode", dest="m_mode", default='filtrations', help="Modes offered: filtrations pLDDT/plddt null pval(-table) cluster")

# Abstraqt options
parser.add_argument("--weights-path", dest="weights_path", default=None, help="Path to Abstraqt weights joblib file")
parser.add_argument("--cutoffs", nargs='+',  dest="cutoffs", default=[6, 8, 10, 12, 14], help="Distance cutoffs for arity calculation")
parser.add_argument("--percentages", nargs='+',  dest="percentages", default=[10, 30, 50, 70, 90], help="Percentages for arity calculation")


    options = parser.parse_args()
    proj   = Project(options)
    proj.run()

if __name__ == '__main__':
    main()
