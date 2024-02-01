import os
import sys
import glob
import argparse
import subprocess

from SBL.Spectrus_VMD_DFAM import Spectrus_VMD_DFAM
from SBL.Spectrus_postprocessing import Postprocessing

#i################################################################################

parser = argparse.ArgumentParser(description='My parser')

parser.add_argument("-r", "--results-dir", dest="results_dir", help="Path to results directory")
parser.add_argument("-s", "--pdb-structure", dest="pdb_structure", help="Force postprocessing to consider a different structure than the one in the results directory. Mandatory for MSA mode")
parser.add_argument("-c", "--pdb-chain", dest="pdb_chain", help="Force postprocessing to consider a different pdb chain than the one in the results directory. Mandatory for MSA mode")

options = parser.parse_args()
options_map = vars(options)
proj = Postprocessing(options_map)
