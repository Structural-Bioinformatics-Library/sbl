#! /usr/bin/python
from __future__ import print_function
import sys
import os.path
import os
import re

import PDB


if len(sys.argv) < 1:
    sys.exit("Usage: %s ids_and_chains.txt" % \
             os.path.basename(sys.argv[0]))

def is_in_cdr(n):
    cdr_lims = ((27, 38), (56, 65), (105, 117))
    for elt in cdr_lims:
        if n >= elt[0] and n <= elt[1]:
            return True
    return False

def prepare_file(imgt_dir, fname):
    candidate = ""
    find_cmd = "find %s -iname \"*%s*\" " % (imgt_dir,fname)

    for f in os.popen(find_cmd).readlines(): # run find command
        candidate = f.strip()
        if re.search("\.gz", candidate):
            cmd = "gunzip %s" % candidate
            os.system(cmd)
            candidate = re.sub("\.gz", "", candidate)
    return candidate

fhids = open(sys.argv[1], "r")

imgt_dir = ""
try:
    imgt_dir = os.environ["IMGT_DIR"] + "/IMGT3DFlatFiles/" 
except KeyError:
    sys.exit("$IMGT_DIR environment variable not set")

for id_line in fhids:
    if id_line.strip == "" or id_line[0] == "#":
        continue
    elts = id_line.strip().split(" ")
    fname = "IMGT-" + elts[0] + ".pdb"
    h_chain = elts[1]
    l_chain = elts[2]

    print(fname, h_chain, l_chain)

    fpath = prepare_file(imgt_dir, fname)
    out_fname = fname.replace(".pdb", "_cdr_ca.pdb")

    print(out_fname, fpath)
    with open(fpath, "r") as fhi:
        with open(out_fname, "w") as fho:
            for line in fhi:
                if line[0:4] != "ATOM":
                    continue
                record = PDB.get_record_from_pdbline(line)
                chain_id = record["chain_id"]
                atom_name = record["atom_name"]
                resnum = int(record["res_seqnum"])
                if (chain_id == h_chain or chain_id == l_chain) and \
                   (atom_name == "CA") and is_in_cdr(resnum):
                    fho.write(line)
                
fhids.close()
