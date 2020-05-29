#!/usr/bin/python3
from argparse import ArgumentParser
from SBL import Multiple_interface_string_alignment as MISA
import sys

"""
## This script constructs the Multiple_interface_string_alignment from an ifile.txt constructed as follows (cf. User Manual for more detailed explanations) :
## Each line either corresponds to :
##  - one window  in the format    : [MISA_chain_id (begin_index1, end_index1) (begin_index2, end_index2) ...]
##  - or one complex in the format : path_to_pdbfile interface_string_specification1 interface_string_specification2...
## where interface_string_specification denotes the four-tuple : (intervor_partner_id, chain_name, misa_chain_identifier, tag).
## Example of a line associated to a complex : ./data/6m17.pdb (A, E, rbd, bound) (B, B, ace2, bound)
## The other main input parameter is -idir, the directory where the intervor output files should be located (if the option --no_intervor is activated). Otherwise, where to create the intervor ouput files. 
## 
## It creates one i-string alignment per misa_chain_identifier, and compute the iRMSD between all the structures having the same misa_chain_identifier (as well as the associated hierarchical clustering).
"""

parser = ArgumentParser()
parser.add_argument('-odir', default='.', help="Where to create the new alignement file. Default is . ")
parser.add_argument('-pdir', default='.', help='Where to store the files created by the parsing of intervor. Default is .')
parser.add_argument('-rdir', default='.', help='RMSD directory : where to create the files associated to the computing from the i-RMSD. Default is .')
parser.add_argument('-ifile', required=True, help="Input .txt file which each line organized as follows : \n path_to_pdb_file (intervor_partner_id, chain_of_interest, MISA_chain_id, tag_for_this_chain) (...) ... etc \n (for example a line could be './data/6m17.pdb (A, E, rbd, bound) (B, B, ace2, bound). See the paper for more details.")
parser.add_argument('-prefix', default='""', help="(str) prefix for the output filenames. Default is empty string")
parser.add_argument('--no_intervor', dest='run_intervor', default=True, action='store_false',help= 'Do not run intervor. Default is run intervor.')
#parser.set_defaults(run_intervor=True)
parser.add_argument('--no_vorlume', dest='run_vorlume', default=True, action='store_false', help='Do not run vorlume. Default is run vorlume.')
parser.add_argument('-idir', default='.',help="If --no_intervor, where the intervor output files (run with --output-prefix) should be located. Otherwise, where to create the intervor ouput files. Default is .")
parser.add_argument('-vdir', default='.',help="(only useful if you use the coloring method 'asa' or 'delta_asa'). If --no_vorlume, where the vorlume output files (run with --output-prefix) should be located. Otherwise, where to create the vorlume ouput files. Default is .")
parser.add_argument('--verbose', dest='verbose', nargs='?', metavar='0..3', type=int, choices=range(0, 4), default=0, help='Dump high level statistics : \n 0 (default) : no output get printed \n 1 (run level) : the program prints intermediate statistics on the task performed. \n 2 (final statistics) : the program prints the final statistics. \n 3 (all, implicit behavior if -v is used) : run level + final statistics.')
parser.add_argument('-v', dest='max_verbose', default=False, action='store_true')
parser.add_argument('--no_legend', dest='legend', default='True', action='store_false',help='If --no_legend, the legend will not be displayed. By default, the legend is displayed at the beginning')
parser.add_argument('-p', type=int, choices=range(1,6), default=2, help=' Selection policy in intervor and lRMSD for atoms with no alternate location and occupancy not equal to 1. Allowed values are: \n -p 1 (all) \n -p 2 (forbbiden, default) \n -p 3 (none) \n -p 4 (max) \n -p 5 (min)')
parser.add_argument('-to_renumber', nargs='*', help="Misa_chain_identifier that require a renumbering of the residues (based on an alignment with the homologous chains), as some homologous chains do not share the same numbering of the residues.")
parser.add_argument('-provided_alignment', nargs='*', help= 'The misa_chain_identifier(s) for which you already provide an Multiple Sequence Alignment (MSA) in adir, in the .aln format with the chain identifier in the format pdbid-chain_name (ex: 6lzg-B). (WARNING : the provided MSA has match exactly the chains sharing the same misa_chain_identifier (one line for each chain)). For the other misa_chain_identifier in -to_renumber, a MSA will be computed thanks to ClustalO.')
parser.add_argument('-adir',default='.', help="Where to store / read the MSA files, either created or provided")
parser.add_argument('-coloring',default='sse', help="Coloring method : \n - sse : according to the secondary structure \n - bsa : according to the buried surface area of the residues at the interface (computed with 'intervor' using option --bsa) \n - asa : according to the accessible surface area of the residues (computed with 'vorlume') \n - delta_asa : according to the variation of accessible surface area between the bound form and the unbound form (computed with 'vorlume') \n - b_factor : according to the B-factor of each residue")
parser.add_argument('-normalize_b_factor', nargs='?', metavar='0..2', dest='normalize_b_factor', type=int, choices=range(0,3), default=0, help='Normalization (centering + standardization of the variance) of the B-factor : \n 0 (default) No normalization \n 1 Normalization with respect to the displayed residues \n 2 Normalization with respect to all the residues of the chain')
parser.add_argument('-max_col_val', type=float, help="A numerical value for the maximal value of surface area per residue in the color scale for ASA and BSA coloring modes") 

args = parser.parse_args()
if args.max_verbose:
    args.verbose = 3
proj = MISA.MISA_project(args)
proj.run()
