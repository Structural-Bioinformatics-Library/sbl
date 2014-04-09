#! /usr/bin/python

# converts a PDB file into fasta format.

import sys
import os
import Bio.PDB

dico = { 'ALA':'A',
         'ARG':'R',
         'ASN':'N',
         'ASP':'D',
         'CYS':'C',
         'GLU':'E',
         'GLN':'Q',
         'GLY':'G',
         'HIS':'H',
         'ILE':'I',
         'LEU':'L',
         'LYS':'K',
         'MET':'M',
         'PHE':'F',
         'PRO':'P',
         'SER':'S',
         'THR':'T',
         'TRP':'W',
         'TYR':'Y',
         'VAL':'V' }

def get_one_letter_code(str):
        return dico[str.upper()] 

### Main 

data_path = os.environ["IMGT_DIR"] + "/IMGT3DFlatFiles/"
parser = Bio.PDB.PDBParser()
ppb = Bio.PDB.CaPPBuilder()


if len(sys.argv) == 1:
    sys.exit("Please give a filename containing the IDs to be processed")
try:
    fh = open(sys.argv[1], "r")
except IOError:
    sys.exit("Could not open file: %s" % sys.argv[1])


for line in fh:
    if line[0] ==  '#' or not line.strip():
        continue
    
    elts = line.strip().split(' ')

    name = "IMGT-" + elts[0]
    filename = name + ".pdb"
    #print filename

    structure = parser.get_structure('struct', data_path + filename)
    model = structure[0]
    chains = (elts[1], elts[2])

    for chain in chains:
        seq = ''
        print ">" + name + "_" +  chain
        for residue in  model[chain].get_residues():
            # TODO do not include HETATM
            try:
                seq += get_one_letter_code(residue.get_resname())
            except KeyError:
                sys.stderr.write("Warning, unknowm residue %s, set to X in the sequence." % residue.get_resname())
                seq += 'X'



        print seq + "\n"
        
fh.close()
