# OLD 

#! /usr/bin/python

# Inputs: 
# a fasta file containing sequences from PDB. Header format:
# >1G9M:C|PDBID|CHAIN|SEQUENCE
# KKVVLGKKGDTVELTCTASQKKSIQFHWKNSNQIKILGNQGSFLTKGPSKLNDRADSRRSLWDQGNFPLIIKNLKIEDSD
# ...
# >1G9M:H|PDBID|CHAIN|SEQUENCE
# QVQLLESGAEVKKPGSSVKVSCKASGDTFIRYSFTWVRQAPGQGLEWMGRIITILDVAHYAPHLQGRVTITADKSTSTVY
# ...
# a file containing the PDB IDs and chains  to be kept, in the following format (chain igL igH):
# 1G9M L H
# 1G9N L H
# 1GC1 L H 
# 1RZJ L H
# 1RZK L H
# ...
#
# Output:
# one file containing the selected L chains and one file containing the selected H chains 

import sys
import os
import Bio.PDB


### Main 

if len(sys.argv) < 3:
    sys.exit("Please give a filename containing the IDs and chains to be kept and a fasta file")

try:
    id_file = open(sys.argv[1], "r")
except IOError:
    sys.exit("Could not open file: %s" % sys.argv[1])

try:
    seq_file = open(sys.argv[2], "r")
except IOError:
    sys.exit("Could not open file: %s" % sys.argv[2])

try:
    l_chain_file = open("filtered_L_chains.fasta", "w")    
    h_chain_file = open("filtered_H_chains.fasta", "w")
except IOError:
    sys.exit("Could not open output files")


map = {}

# build the dictionnary of IDs and chains to be kept
for line in id_file:
    if line[0] ==  '#' or not line.strip():
        continue
                
    elts = line.strip().split(' ')
    pdb_id = elts[0]
    chains = (elts[1], elts[2]) # (L, H)
    map[pdb_id] = chains
    
id_file.close()


do_print_l = False
do_print_h = False
ret_chains = []

for line in seq_file:
    # fasta header
    if line[0] == '>':
        try:
            # the ID is known, we keep it
            ret_chains = map[line[1:5]]
        except KeyError:  
            continue

        if line[6] == ret_chains[0]:
            # L chain
            do_print_l = True
            do_print_h = False
        elif line[6] == ret_chains[1]:
            # H chain
            do_print_h = True
            do_print_l = False
        else:
            do_print_l = False
            do_print_h = False

    if do_print_l:
        l_chain_file.write(line)
    elif do_print_h:
        h_chain_file.write(line)

seq_file.close()
l_chain_file.close()
h_chain_file.close()

