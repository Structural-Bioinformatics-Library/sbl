#!/usr/bin/python3


#python3 ./sbl-cradle-step3.py  -d ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle_step1/PDB/ -s ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle_step3/spec_files/ -c ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle-input-structures.csv -cf ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle-chain-instance-to-state-map.csv -lc ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/cradle_step2/label_coordinates.csv

from argparse import ArgumentParser
import os
import sys
from SBL import Molecular_cradle_step3
from Molecular_cradle_step3 import *

# Options
##================================================================================
parser = ArgumentParser()

# Input pdb directory
parser.add_argument("-d", "--pdbdir", dest="pdbdir", metavar="DIRECTORY", help="directory containing input pdb files (required)")

# Input spec directory
parser.add_argument("-s", "--specdir", dest="specdir", metavar="DIRECTORY", help="directory containing input spec files (required)")

# Input info file
parser.add_argument("-c", "--csv_file_info", dest="csv_file_info", metavar="FILE", help="CSV file containing the database specification (pdb;Protein;chains) (required)")

# Input cluster info if known (Molecular_cradle_utils_dendo)
parser.add_argument("-sf", "--statefile", dest="statefile", nargs='?', default=None, metavar="FILE", help="CSV file providing the chain-to-state mapping (pdb_chain;state id) (optional)")

# Input label_coordinates (Molecular_cradle_utils_label_selection)
parser.add_argument("-lc", "--label_coord", dest="label_coord", metavar="FILE", help="CSV file conataining coordinates for every subdomain (required)")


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
if args.statefile == None:
    print('Missing argument "statefile"')
    sys.exit()
if args.label_coord == None:
    print('Missing argument "label_coord"')
    sys.exit()

# Launch the script
print('Molecular cradle step 3 on going...')
step3_options = Cradle_step3_options(args.pdbdir, args.specdir, args.csv_file_info, args.statefile, args.label_coord, args.verbosity)
step3 = Cradle_step3(step3_options)
step3.run()
print('Molecular cradle step 3 done.')
