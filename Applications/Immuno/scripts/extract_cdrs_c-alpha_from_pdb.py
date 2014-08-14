#! /usr/bin/python
from __future__ import print_function
import sys
import os.path
import PDB

if len(sys.argv) < 4:
    sys.exit("Usage: %s file.pdb h_chain l_chain" % \
             os.path.basename(sys.argv[0]))

h_chain = sys.argv[2]
l_chain = sys.argv[3]

def is_in_cdr(n):
    cdr_lims = ((27, 38), (56, 65), (105, 117))
    for elt in cdr_lims:
        if n >= elt[0] and n <= elt[1]:
            return True
    return False

with open(sys.argv[1]) as fh:
    for line in fh:
        if line[0:4] != "ATOM":
            continue
        record = PDB.get_record_from_pdbline(line)
        chain_id = record["chain_id"]
        atom_name = record["atom_name"]
        resnum = int(record["res_seqnum"])
        if (chain_id == h_chain or chain_id == l_chain) and \
           (atom_name == "CA") and is_in_cdr(resnum):
            print(line, end="")
                
