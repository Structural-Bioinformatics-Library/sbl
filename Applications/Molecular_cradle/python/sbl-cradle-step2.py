#!/usr/bin/python3

#python3 ./sbl-cradle-step2.py  -d ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle_step1/PDB/ -s ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle_step2/spec_files/ -c ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle-input-structures.csv -cf ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle-chain-instance-to-state-map.csv -lc ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle_step2/label_coordinates.csv

from argparse import ArgumentParser
import os
import sys
from SBL import Molecular_cradle_step2
from Molecular_cradle_step2 import *

# Options
##================================================================================
parser = ArgumentParser()

# Input pdb directory
parser.add_argument("-d", "--pdbdir", dest="pdbdir", metavar="DIRECTORY", help="directory containing input pdb files (required)")

# Input spec directory
parser.add_argument("-s", "--specdir", dest="specdir", metavar="DIRECTORY", help="directory containing input spec files (required)")

# Executable algorithme
parser.add_argument("-x", "--exe", dest="exe", metavar="NAME", nargs='?', default="kpax", help="alignment type used in case of multiple protein comparisons (default: kpax)")

# Input info file
parser.add_argument("-c", "--csv_file_info", dest="csv_file_info", metavar="FILE", help="CSV file containing the database specification (pdb;Protein;chains) (required)")

# Input cluster info if known (Molecular_cradle_utils_dendo)
parser.add_argument("-sf", "--statefile", dest="statefile", nargs='?', default=None, metavar="FILE", help="CSV file providing the chain-to-state mapping (pdb_chain;state id) (optional)")

# Input label_coordinates (Molecular_cradle_utils_label_selection)
parser.add_argument("-lc", "--label_coord", dest="label_coord", metavar="FILE", help="CSV file conataining coordinates for every subdomain (required)")

# Used linkage for the clustering. Can be "average" (default), "single", "complete", "ward"
parser.add_argument("-l", "--linkage", dest="linkage", metavar="STRING", nargs='?', default="average", help='Linkage type for the hierarchical clustering:  "average" (default), "single", "complete", "ward"')

# Type of Workflow: just rmsd computation (computation), just analysis (analysis), both (both)
parser.add_argument("-w", "--workflow", dest="workflow", metavar="STRING", nargs='?', default="both", help=" Workflow type: lRMSD  computation (computation), clustering  (analysis), both (both, default)")

# Verbose
parser.add_argument("-v", "--verbosity", nargs='?', default=2, type=int, help="increase output verbosity")

args = parser.parse_args()

# Check if there is an issue with any of the argument
if args.pdbdir == None:
    print('Missing argument "pdbdir"')
    sys.exit()
if args.specdir == None:
    print('Missing argument "specdir"')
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
if args.statefile == None:
    print('Missing argument "statefile"')
    sys.exit()
if args.label_coord == None:
    print('Missing argument "label_coord"')
    sys.exit()

# Launch the script
print('Molecular cradle step 2 on going...')
step2_options = Cradle_step2_options(args.pdbdir, args.specdir, args.csv_file_info, args.exe, args.statefile, args.label_coord, args.workflow, args.linkage, args.verbosity)
step2 = Cradle_step2(step2_options)
step2.run()
print('Molecular cradle step 2 done.')
