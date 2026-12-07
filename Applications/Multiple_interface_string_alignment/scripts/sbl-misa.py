#!/usr/bin/env python3
import argparse
import os
from SBL import Multiple_interface_string_alignment as MISA
from SBL import Colored_MISA as cMISA
from SBL import iRMSD as irmsd


def positive_int(value: str) -> int:
    parsed_value = int(value)
    if parsed_value <= 0:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return parsed_value


####################################################################
##                            Main class which handle the calls to the different steps of the script.,
##                            It contains all the arguments for the whole program.
##

class MISA_project:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, args):
        self.pdir, self.odir, self.ifile, self.idir, self.rdir, self.adir, self.vdir = args.pdir, args.odir, args.ifile, args.idir, args.rdir, args.adir, args.vdir
        self.run_intervor       = args.run_intervor # A boolean to decide if intervor must be recomputed
        self.run_vorlume        = args.run_vorlume # A boolean to decide if vorlume must be recomputed
        self.load_water         = args.load_water # A boolean to decide if water molecules are loaded
        self.verbose            = args.verbose # An int between 0 (= no output) and 3 (=maximal output)
        self.bool_legend        = args.legend # (bool) if True (default), the legend will be displayed
        self.prefix             = args.prefix # A prefix to put on outputfiles, default is ""
        self.all_iop            = [] # To record all the Intervor_output_parser -> intermediary step before converting them to MISA_id_group_processor
        self.all_MISA           = {} # all_MISA['A1'] = MISA_id_group_processor('A1') To record all the MISA_id_group_processor : allow to pdb_complex structure by same chain_ID
        self.pdb_id2path        = {} # pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
        self.windows            = {} # windows['rbd'] = (410, 503)
        self.p                  = str(args.p) # occupancy-policy (int between 1 and 5 -> string )
        self.to_align           = args.to_align if args.to_align else [] # ['rbd', 'ace2'...] list with the MISA_id requiring an alignment because for each of them, the chains composing it don't share the same numbering. If it's empty, we replace it by an empty list.
        self.provided_alignment = args.provided_alignment if args.provided_alignment else [] # ['rbd', ...] list with the MISA_id for which a MSA is provided. If it's empty, we replace it by an empty list.
        self.normalize_b_factor = args.normalize_b_factor # (int) Normalization of the b-factor
        self.xrange_length      = getattr(args, 'xrange', None) # Minimum interface-free run length omitted from plots

    ## @}


# Compute the i-rmsd for each MISA_id = each MISA
    ## \name Compute iRMSD
    ## @{
    ## Call the iRMSD module for each MISA
    def compute_irmsd(self):
        if self.verbose in [1,3]:
            print('Computing i-RMSD')
        for MISA in self.all_MISA.values():
            irmsd.Create_And_Compute_iRMSD(MISA, self.rdir, self.prefix, self.verbose, self.p).run()
    ## @}

############### Global run

    ## \name Internal Methods
    ## @{

    ## Handle the call to each function
    def run(self):
        # Parse input data
        isp = MISA.MISA_preprocessor(self.ifile, self.idir, self.pdir, self.run_intervor, self.vdir, self.run_vorlume, self.verbose, self.p, load_water=self.load_water)
        file_specs, pdb_complexes, self.pdb_id2path, self.windows = isp.run()

        # Construct the MISA_id_group_processor
        MISA_constructor  = MISA.MISA_constructor(self.pdir, self.idir, self.odir, self.adir, self.verbose, self.prefix, self.to_align, file_specs, pdb_complexes, self.pdb_id2path, self.windows)
        self.all_MISA     = MISA_constructor.run()

        # Add the color, by creating colored MISA_id_group_processor (cMISA)
        cMISA_constructor = cMISA.cMISA_constructor(self.verbose, self.all_MISA, self.idir, self.vdir, self.odir, self.pdb_id2path, self.normalize_b_factor)
        self.all_cMISA    = cMISA_constructor.run()

        # Record the colored MISA_id_group_processor in both .pdf and .html formats
        cMISA_recorder    = cMISA.cMISA_recorder(self.verbose, self.prefix, self.all_cMISA, self.odir, self.bool_legend, self.xrange_length)
        cMISA_recorder.run()

        # Compute the iRMSD from the MISA_id_group_processor
        # self.compute_irmsd()
    ## @}
####################################################################

"""
# This script constructs the Multiple_interface_string_alignment from an ifile.txt constructed as follows (cf. User Manual for more detailed explanations) :
# Each line either corresponds to :
#  - one window  in the format    : [MISA_id (begin_index1, end_index1) (begin_index2, end_index2) ...]
#  - or one complex in the format : path_to_pdbfile interface_string_specification1 interface_string_specification2...
# where interface_string_specification denotes the four-tuple : (intervor_partner_id, chain_name, MISA_id, tag).
# Example of a line associated to a complex : ./data/6m17.pdb (A, E, rbd, bound) (B, B, ace2, bound)
# The other main input parameter is -idir, the directory where the intervor output files should be located (if the option --no_intervor is activated). Otherwise, where to create the intervor ouput files.
#
# It creates one i-string alignment per MISA_id, and compute the iRMSD between all the structures having the same MISA_id (as well as the associated hierarchical clustering).
"""
# print('Running sbl-misa.py')
parser = argparse.ArgumentParser(description="Multiple_interface_string_alignment parser",  formatter_class=argparse.ArgumentDefaultsHelpFormatter)
parser.add_argument('-odir', '--odir', default='/MISA', help="Where to create the new MISA file. Default is ./[prefix_dir]/MISA ")
parser.add_argument('-pdir', '--pdir', default='/input-data/intervor/parsing-intervor', help='Where to store the files created by the parsing of intervor. Default is ./[prefix_dir]/input-data/intervor/parsing-intervor')
parser.add_argument('-rdir', '--rdir', default='/iRMSD', help='RMSD directory : where to create the files associated to the computing from the i-RMSD. Default is ./[prefix_dir]/iRMSD')
parser.add_argument('-ifile', '--ifile', required=True, help="Input .txt file which each line organized as follows : \n path_to_pdb_file (intervor_partner_id, chain_of_interest, MISA_id, tag_for_this_chain) (...) ... etc \n (for example a line could be './data/6m17.pdb (A, E, rbd, bound) (B, B, ace2, bound). See the paper for more details.")
parser.add_argument('-prefix', '--prefix', default='', help="(str) prefix for the output filenames. Default is empty string")
parser.add_argument('--no_intervor', '--no-intervor', dest='run_intervor', default=True, action='store_false',help= 'Do not run intervor. Default is run intervor.')
#parser.set_defaults(run_intervor=True)
parser.add_argument('-prefix_dir', '--prefix-dir', default='.', help='Prefix path to append to every output directory (-odir, -pdir, -rdir, -idir, -vdir, -adir. Default is . ')
parser.add_argument('--no_vorlume', '--no-vorlume', dest='run_vorlume', default=True, action='store_false', help='Do not run vorlume. Default is run vorlume.')
parser.add_argument('--no-water', dest='load_water', default=True, action='store_false', help='Do not load water molecules for Intervor and VORLUME calculations. Default is load water.')
parser.add_argument('-idir', '--idir', default='/input-data/intervor',help="If --no_intervor, where the intervor output files (run with --output-prefix) should be located. Otherwise, where to create the intervor ouput files. Default is ./[prefix_dir]/input-data/intervor")
parser.add_argument('-vdir', '--vdir', default='/input-data/vorlume',help="If --no_vorlume, where the vorlume output files (run with --output-prefix) should be located. Otherwise, where to create the vorlume ouput files. Default is ./[prefix_dir]/input-data/vorlume")
parser.add_argument('--verbose', dest='verbose', nargs='?', metavar='0..3', type=int, choices=range(0, 4), default=0, help='Dump high level statistics : \n 0 (default) : no output get printed \n 1 (run level) : the program prints intermediate statistics on the task performed. \n 2 (final statistics) : the program prints the final statistics. \n 3 (all, implicit behavior if -v is used) : run level + final statistics.')
parser.add_argument('-v', '--v', dest='max_verbose', default=False, action='store_true')
parser.add_argument('--no_legend', '--no-legend', dest='legend', default='True', action='store_false',help='If --no_legend, the legend will not be displayed. By default, the legend is displayed at the beginning')
parser.add_argument('--xrange', metavar='L', type=positive_int, default=None, help='Omit every run of at least L displayed residues containing no interface residue in any complex from the MISA plots. Residues sharing one sequence number through insertion codes are kept together.')
parser.add_argument('-p', '--p', type=int, choices=range(1,5), default=3, help=' Selection policy in intervor and lRMSD for atoms with no alternate location and occupancy not equal to 1. Allowed values are: \n -p 1 (all) \n -p 2 (none) \n -p 3 (max, default) \n -p 4 (min)')
parser.add_argument('-to_align', '--to-align', nargs='*', help="MISA_id that require a renumbering of the residues (based on an alignment with the homologous chains), as some homologous chains do not share the same numbering of the residues.")
parser.add_argument('-provided_alignment', '--provided-alignment', nargs='*', help= 'The MISA_id(s) for which you already provide an Multiple Sequence Alignment (MSA) in adir, in the .aln format with the chain identifier in the format pdbid-chain_name (ex: 6lzg-B). (WARNING : the provided MSA has to match exactly the chains sharing the same MISA_id (one line for each chain)). For the other MISA_id in -to_align, a MSA will be computed thanks to ClustalO.')
parser.add_argument('-adir', '--adir', default='/input-data/MSA', help="Where to store / read the MSA (Multiple Sequence Alignment) files, either created or provided. Default is ./[prefix_dir]/input-data/MSA")
parser.add_argument('-normalize_b_factor', '--normalize-b-factor', nargs='?', metavar='0..2', dest='normalize_b_factor', type=int, choices=range(0,3), default=0, help='Normalization (centering + standardization of the variance) of the B-factor : \n 0 (default) No normalization \n 1 Normalization with respect to the displayed residues \n 2 Normalization with respect to all the residues of the chain')


args = parser.parse_args()
# Older generated GUIs pass this literal value to represent an empty prefix.
if args.prefix == '""':
    args.prefix = ''
if args.max_verbose:
    args.verbose = 3
# Creation of the default directories
input_dir = '/input-data'
raw_dir   = '/raw-data'

input_dir = args.prefix_dir + input_dir
args.idir = args.prefix_dir + args.idir
args.pdir = args.prefix_dir + args.pdir
args.odir = os.path.join(args.prefix_dir, args.odir.lstrip('/\\')) if args.prefix_dir else args.odir
args.rdir = args.prefix_dir + args.rdir
args.vdir = args.prefix_dir + args.vdir
args.adir = args.prefix_dir + args.adir

for directory in [input_dir, args.idir, args.pdir, args.odir, args.rdir, args.vdir, args.odir + raw_dir, args.adir]:
    if args.verbose in [1, 3] and not os.path.exists(directory):
        print("mkdir -p %s" % directory)
    os.makedirs(directory, exist_ok=True)
proj = MISA_project(args)
proj.run()
print('Done')
