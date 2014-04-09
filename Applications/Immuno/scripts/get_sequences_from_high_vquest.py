#! /usr/bin/python
"""
Parses a junction file from IMGT/HIghV-Quest and extract both
sequences (fasta) and IDS in separate files.
Only productive sequences are kept.
"""

import sys
import os.path

if len(sys.argv) < 2:
    sys.exit("Usage: %s IMGT_HighV-Quest_junctions_file.txt" %  \
             os.path.basename(sys.argv[0]))

# Junction  = CDR + conserved Cys and Trp
# ARYGVYYFDY
CDR3 = 80
# CARDRNNAFDYW
JUNCTION = 82

for fn in sys.argv[1:]:
    out_file = open(fn + ".seq", "w") # sequences
    ids_file = open(fn + ".ids", "w") # IDs
    with open(fn, "r") as fh: # junction file
        line_nb = 0
        for line in fh:
            line_nb += 1
            # skip header
            if line_nb == 1:
                continue
            values = line.split("\t")
            # skip non-productive sequences
            if values[2].strip() != "productive":
                continue
            # write out junction sequence
            try:
                # out_file.write(values[JUNCTION] + "\n")
                # sid = " ".join(values[1].split()[0:2])
                sid = values[1].split()[1]
                out_file.write(">" + sid + "\n" + values[JUNCTION] + "\n\n")
                ids_file.write(sid + "\n")
            except IndexError: # not enough fields
                pass
                
    out_file.close()
    ids_file.close()
            

        
