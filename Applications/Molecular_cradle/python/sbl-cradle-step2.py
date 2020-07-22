#!/usr/bin/python3

#python3 ./sbl-cradle-step2.py  -d ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/PDB/ -s ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/step2/spec_files/ -c ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/input_structures.csv -cf ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/state_color_map_file.csv

#python3 ./sbl-cradle-step2.py  -d ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/PDB/ -s ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/step2/spec_files/ -c ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/input_structures.csv -cf ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/state_color_map_file.csv

from argparse import ArgumentParser
import os
import sys
from SBL import Molecular_cradle_step2
from Molecular_cradle_step2 import *

# Options
##================================================================================
parser = ArgumentParser()

# Input pdb directory
parser.add_argument("-d", "--pdbdir", dest="pdbdir", metavar="DIRECTORY", help="Directory containing all pdb files")

# Input spec directory
parser.add_argument("-s", "--specdir", dest="specdir", metavar="DIRECTORY", help="Directory containing all spec files")

# Executable algorithme
parser.add_argument("-x", "--exe", dest="exe", metavar="NAME", nargs='?', default="kpax", help="Choice between kpax or apurva")

# Input info file
parser.add_argument("-c", "--csv_file_info", dest="csv_file_info", metavar="FILE", help="CSV file containing information about input pdb files (pdb;Protein;chains)")

# Input cluster info if known (Molecular_cradle_utils_dendo)
parser.add_argument("-cf", "--clusterfile", dest="clusterfile", metavar="FILE", help="CSV file conataining color code for clusters (pdb_chain;cluster)")

# Input label_coordinates (Molecular_cradle_utils_label_selection)
parser.add_argument("-lc", "--label_coord", dest="label_coord", metavar="FILE", help="CSV file conataining coordinates for every subdomain")

# Used linkage for the clustering. Can be "average" (default), "single", "complete", "ward"
parser.add_argument("-l", "--linkage", dest="linkage", metavar="STRING", nargs='?', default="average", help='Used linkage for the clustering. Can be "average" (default), "single", "complete", "ward"')

# Type of Workflow: just rmsd computation (computation), just analysis (analysis), both (both)
parser.add_argument("-w", "--workflow", dest="workflow", metavar="STRING", nargs='?', default="both", help="Type of Workflow: just rmsd computation (computation), just analysis (analysis), both (both)") 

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
if args.clusterfile == None:
    print('Missing argument "clusterfile"')
    sys.exit()
if args.label_coord == None:
    print('Missing argument "label_coord"')
    sys.exit()
    
# Launch the script
step2_options = Cradle_step2_options(args.pdbdir, args.specdir, args.csv_file_info, args.exe, args.clusterfile, args.label_coord, args.workflow, args.linkage, args.verbosity)
step2 = Cradle_step2(step2_options)
step2.run()
