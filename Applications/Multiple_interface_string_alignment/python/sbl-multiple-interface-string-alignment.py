#!/usr/bin/python3
from argparse import ArgumentParser
from SBL import Multiple_interface_string_alignment as MISA

"""
xfc
comment on the input/output
recall briefly the format of the ifile
"""

parser = ArgumentParser()
parser.add_argument('-odir', default='.', help="Where to create the new alignement file. ")
parser.add_argument('-pdir', default='.', help='Where to store the files created by the parsing of intervor.')
parser.add_argument('-rdir', default='.', help='RMSD directory : where to create the files associated to the computing from the i-RMSD')
parser.add_argument('-ifile', help="Input .txt file which each line organized as follows : \n path_to_pdb_file (partner_id, chain_of_interest, chain_id, tag_for_this_chain) (...) ... etc \n (for example a line could be './data/6m17.pdb (A, E, rbd, bound) (B, B, ace2, bound)")
parser.add_argument('-prefix', default='""', help="(str) prefix for the output filenames")
feature_parser = parser.add_mutually_exclusive_group(required=False)

feature_parser.add_argument('--no_intervor', dest='run_intervor', default=True, action='store_false',help= 'Do not run intervor -- default is true')

parser.set_defaults(run_intervor=True)
parser.add_argument('-idir', default='.',help="If --run_intervor is True, where to create the intervor ouput files. Otherwise, where the intervor output files should be located.")

args = parser.parse_args()
proj = MISA.Project(args)
proj.run()
