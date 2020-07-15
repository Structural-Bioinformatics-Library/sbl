#!/usr/bin/python3


from argparse import ArgumentParser
import os
from SBL import Molecular_cradle_step1
from Molecular_cradle_step1 import *

# Options
##================================================================================
parser = ArgumentParser()

# Specfile containing directory
#parser.add_option("-s", "--sdir", dest="sdir", metavar="FILE", help="Directory containing specfiles") #TODO put default as sdir == idir

# Input directory
parser.add_argument("-d", "--idir", dest="idir", metavar="FILE", help="Directory containing pdbs")

# Executable directory
#parser.add_argument("-e", "--edir", dest="edir", metavar="FILE", help="Directory containing Molecular_distances_flexible executables")

# Executable algorithme
parser.add_argument("-x", "--exe_type", dest="exe", metavar="FILE", help="Choice between kpax or apurva") #TODO default value

# Input info file
parser.add_argument("-c", "--csv_file_info", dest="csv_file_info", metavar="FILE", help="CSV file containing information about input pdb files (pdb;Protein;chains)")

args = parser.parse_args()

#step1_options = Cradle_step1_options(args.idir, args.edir, args.csv_file_info, args.exe)
step1_options = Cradle_step1_options(args.idir, args.csv_file_info, args.exe)
step1 = Cradle_step1(step1_options)
step1.run()

#setenv PYTHONPATH  ${PYTHONPATH}:${SBL_DIR}/python/SBL
#setenv PYTHONPATH  ${PYTHONPATH}:${SBL_DIR}/python
