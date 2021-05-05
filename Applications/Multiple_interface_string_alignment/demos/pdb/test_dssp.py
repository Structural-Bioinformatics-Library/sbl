from Bio.PDB.DSSP import dssp_dict_from_pdb_file

pdbfile = '2ajf.pdb'
DSSP = 'mkdssp'
dssp_dict, dssp_list = dssp_dict_from_pdb_file(pdbfile, DSSP)

with open("out.txt", "w") as ofile:
    ofile.write(str(dssp_dict))
    ofile.write('\n')
    ofile.write(str(dssp_list))

