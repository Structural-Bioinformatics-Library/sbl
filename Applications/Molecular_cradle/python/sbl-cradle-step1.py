#!/usr/bin/python3

# python3 ./sbl-cradle-step1.py  -d ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data -x kpax -c ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/input.csv -cf ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/clusters.csv


from argparse import ArgumentParser
import os
from SBL import Molecular_cradle_step1
#from SBL import Molecular_cradle_utils_dendogram
from Molecular_cradle_step1 import *
#from Molecular_cradle_utils_dendogram import *

# Options
##================================================================================
parser = ArgumentParser()

# Specfile containing directory
#parser.add_option("-s", "--sdir", dest="sdir", metavar="FILE", help="Directory containing specfiles") #TODO put default as sdir == idir

# Input directory
parser.add_argument("-d", "--idir", dest="idir", metavar="DIRECTORY", help="Directory containing all input files")

# Executable directory
#parser.add_argument("-e", "--edir", dest="edir", metavar="FILE", help="Directory containing Molecular_distances_flexible executables")

# Executable algorithme
parser.add_argument("-x", "--exe_type", dest="exe", metavar="NAME", help="Choice between kpax or apurva") #TODO default value

# Input info file
parser.add_argument("-c", "--csv_file_info", dest="csv_file_info", metavar="FILE", help="CSV file containing information about input pdb files (pdb;Protein;chains)")

# Input cluster info if known (Molecular_cradle_utils_dendo)
parser.add_argument("-cf", "--clusterfile", dest="clusterfile", metavar="FILE", help="CSV file conataining color code for clusters (pdb_chain;cluster)") #TODO optional

#TODO option linkage to choose the linkage method (Molecular_cradle_utils_dendo)

args = parser.parse_args()

#step1_options = Cradle_step1_options(args.idir, args.edir, args.csv_file_info, args.exe)
step1_options = Cradle_step1_options(args.idir, args.csv_file_info, args.exe, args.clusterfile)
step1 = Cradle_step1(step1_options)
step1.run()

#setenv PYTHONPATH  ${PYTHONPATH}:${SBL_DIR}/python/SBL
#setenv PYTHONPATH  ${PYTHONPATH}:${SBL_DIR}/python
