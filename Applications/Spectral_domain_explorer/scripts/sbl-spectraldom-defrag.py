#! /usr/bin/python3

import os
import sys
import glob
import argparse
import subprocess

from SBL.Spectraldom_VMD_DFAM import Spectraldom_VMD_DFAM
from SBL.Spectraldom_postprocessing import Postprocessing

#i################################################################################

parser = argparse.ArgumentParser(description='My parser')

parser.add_argument("-r", "--results-dir", dest="results_dir", help="Path to results directory")
parser.add_argument("-s", "--pdb-structure", dest="pdb_structure", help="Force postprocessing to consider a different structure than the one in the results directory. Mandatory for MSA mode")
parser.add_argument("-c", "--pdb-chain", dest="pdb_chain", help="Force postprocessing to consider a different pdb chain than the one in the results directory. Mandatory for MSA mode")
parser.add_argument("-kf1", "--k-file1", dest="clust_fn1", help="Clustering filename 1")
parser.add_argument("-kf2", "--k-file2", dest="clust_fn2", help="Clustering filename 2")

options = parser.parse_args()
options_map = vars(options)
proj = Postprocessing(options_map)
