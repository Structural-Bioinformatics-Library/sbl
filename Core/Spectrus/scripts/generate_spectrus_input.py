#!python3

import sys
import Bio.PDB as pdb
import os
import subprocess


muscle_path = "muscle"

parser = pdb.PDBParser(QUIET=False)




def main(pdb_file_path):
    with open(pdb_file_path,"r") as file:
        lines = file.readlines()

    line_dict = {}
    to_align_file = []
    for line in lines :
        if (line[0]=="#"):
            continue
        # read pdb file
        [path,chain] = line.split()
        id = os.path.basename(path).split(".")[0]+"_"+chain
        line_dict[id] = line
        to_align_file.append(">"+id)
        # load it with bio pdb
        structure = parser.get_structure(
            id,
            path)
        polypeptide = structure[0][chain]
        # extract the sequence by iterating over Calphas
        seq = ""
        for residue in polypeptide.get_residues() :
            if residue.id[0] == ' ' and "CA" in residue:
                seq+=pdb.Polypeptide.protein_letters_3to1[residue.get_resname()]
        # write the sequence in to_align_file
        to_align_file.append(seq)

    print(to_align_file)

    #write to_align_file in file system
    with open("to_align.fa","w") as file:
        file.write( "\n".join(to_align_file))
    # call muscle on to_align_file
    result = subprocess.run(
        [muscle_path, '-align', "to_align.fa",
        "-output", "aligned.afa"])
    
    with open("aligned.afa","r") as aligned_file:
        aligned = aligned_file.readlines()
    

    sorted_aligned = []
    for line in aligned:
        if line[0] == ">":
            sorted_aligned.append(line_dict[line[1:-1]])

    with open("sorted_"+pdb_file_path,'w') as file:
        file.write("".join(sorted_aligned))




if __name__=="__main__":
    pdb_file_path = sys.argv[1]
    print(pdb_file_path)

    main(pdb_file_path)

