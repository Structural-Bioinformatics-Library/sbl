#!/usr/bin/python3

# python3 ./sbl-cradle-step1.py  -d ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle_step1/ -c ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle-input-structures.csv

from argparse import ArgumentParser
import os
import sys
from SBL import Molecular_cradle_step1
from Molecular_cradle_step1 import *

# Options
##================================================================================
parser = ArgumentParser()

# Input directory
parser.add_argument("-d", "--idir", dest="idir", metavar="DIRECTORY", help="directory containing all input files (required)")

# Executable algorithme
parser.add_argument("-x", "--exe", dest="exe", metavar="NAME", nargs='?', default="kpax", help="alignment type used in case of multiple protein comparisons (default: kpax)")

# Input info file
parser.add_argument("-c", "--csv_file_info", dest="csv_file_info", metavar="FILE", help="CSV file containing the database specification (pdb;Protein;chains) (required)")

# Input cluster info if known (Molecular_cradle_utils_dendo)
parser.add_argument("-cf", "--clusterfile", dest="clusterfile", nargs='?', default=None, metavar="FILE", help="CSV file providing the chain-to-state mapping (pdb_chain;cluster) (optional)")

# Used linkage for the clustering. Can be "average" (default), "single", "complete", "ward"
parser.add_argument("-l", "--linkage", dest="linkage", metavar="STRING", nargs='?', default="average", help='Linkage type for the hierarchical clustering:  "average" (default), "single", "complete", "ward"')

# Type of Workflow: just rmsd computation (computation), just analysis (analysis), both (both)
parser.add_argument("-w", "--workflow", dest="workflow", metavar="STRING", nargs='?', default="both", help="Workflow type: lRMSD  computation (computation), clustering  (analysis), both (both, default)") 

# Verbose
parser.add_argument("-v", "--verbosity", nargs='?', default=2, type=int, help="increase output verbosity")

args = parser.parse_args()

# Check if there is an issue with any of the argument
if args.idir == None:
    print('Missing argument "idir"')
    sys.exit()
if args.csv_file_info == None:
    print('Missing argument "csv_file_info"')
    sys.exit()
if args.exe not in ['kpax', 'apurva']:
    print('Wrong argument. Exe type has to be either "kpax" or "apurva" (%s given)' % args.exe)
    sys.exit()
if args.workflow not in ['both', 'computation', 'analysis']:
    print('Wrong argument. Workflow type has to be either "both", "computation" or "analysis" (%s given)' % args.workflow)
    sys.exit()
    
# Launch the script
print('Molecular cradle step 1 on going...')
step1_options = Cradle_step1_options(args.idir, args.csv_file_info, args.exe, args.clusterfile, args.workflow, args.linkage, args.verbosity)
step1 = Cradle_step1(step1_options)
step1.run()
print('Molecular cradle step 1 done.')
