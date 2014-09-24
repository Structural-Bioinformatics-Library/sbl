#! /usr/bin/python

import sys

fh = open("PDB_stucture_MAP.out", "r")
for line in fh:
    elts = line.strip().split("\t")
    pdb_id = elts[0]
    # is a ligand
    # always set the receptor in first
    if "_l_" in elts[2]:
        aux = elts[3]
        elts[3] = elts[1]
        elts[1] = aux
        aux = elts[4]
        elts[4] = elts[2]
        elts[2] = aux
    if "_l_" in elts[8]:
        aux = elts[9]
        elts[9] = elts[6]
        elts[6] = aux
        aux = elts[10]
        elts[10] = elts[7]
        elts[7] = aux
        aux = elts[11]
        elts[11] = elts[8]
        elts[8] = aux
    print("\t".join(elts))
fh.close()
