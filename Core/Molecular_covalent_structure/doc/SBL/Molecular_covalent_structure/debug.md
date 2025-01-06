
ATOM   2992  P     U F  -4     -11.398   2.363  52.597  0.56 66.10           P  
gdb) p s1  / $10 = 70 'F'
(gdb) p s2 / $11 = -4
(gdb) p s3 / $12 = 32 ' '
(gdb) p s4 / $13 = "P"



$63 = {atom = 0x0, res_id = 2, ins_code = 32 ' ', res_name = "NALA", atom_name = "HB3", chain_id = 88 'X'}
10 -> 11

$64 = {atom = 0x0, res_id = 2, ins_code = 32 ' ', res_name = "ALA", atom_name = "N", chain_id = 88 'X'}
11 -> 11
$65 = {atom = 0x0, res_id = 2, ins_code = 32 ' ', res_name = "ALA", atom_name = "CA", chain_id = 88 'X'}
11 -> 11


gdb) p m_particleInfo_to_particleRep
$28 = std::map with 14 elements = {[{
atom = 0x0, res_id = 2, ins_code = 32 ' ', res_name = "NALA", 
    atom_name = "C", chain_id = 88 'X'}] = 2, [{
atom = 0x0, res_id = 2, ins_code = 32 ' ', 
    res_name = "NALA", atom_name = "CA", chain_id = 88 'X'}] = 1, [{
atom = 0x0, res_id = 2, 
    ins_code = 32 ' ', res_name = "NALA", atom_name = "CB", chain_id = 88 'X'}] = 6, [{
atom = 0x0, 
    res_id = 2, ins_code = 32 ' ', res_name = "ALA", atom_name = "H", chain_id = 88 'X'}] = 15, [{
    
atom = 0x0, res_id = 2, ins_code = 32 ' ', res_name = "NALA", atom_name = "H1",     chain_id = 88 'X'}] = 4, [{
atom = 0x0, res_id = 2, ins_code = 32 ' ', res_name = "NALA",     atom_name = "H2", chain_id = 88 'X'}] = 5, [{
atom = 0xa34748, res_id = 2, ins_code = 32 ' ',     res_name = "NALA", atom_name = "H3", chain_id = 88 'X'}] = 52, [{
atom = 0x0, res_id = 2,     ins_code = 32 ' ', res_name = "NALA", atom_name = "HA", chain_id = 88 'X'}] = 7, [{
atom = 0x0,  res_id = 2, ins_code = 32 ' ', res_name = "NALA", atom_name = "HB1", chain_id = 88 'X'}] = 8, [{
    
atom = 0x0, res_id = 2, ins_code = 32 ' ', res_name = "NALA", atom_name = "HB2",     chain_id = 88 'X'}] = 9, [{
atom = 0x0, res_id = 2, ins_code = 32 ' ', res_name = "NALA",     atom_name = "HB3", chain_id = 88 'X'}] = 10, [{
atom = 0x0, res_id = 2, ins_code = 32 ' ',     res_name = "NALA", atom_name = "N", chain_id = 88 'X'}] = 0, [{
atom = 0x0, res_id = 2,     ins_code = 32 ' ', res_name = "NALA", atom_name = "O", chain_id = 88 'X'}] = 3, [{
atom = 0x0,     res_id = 2, ins_code = 32 ' ', res_name = "CALA", atom_name = "OXT", chain_id = 88 'X'}] = 45}


# code

 T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    load_molecular_covalent_structures()

int index = Self::make_covalent_structure_conformation_mapping(model, mcs);
break Molecular_covalent_structure_loader.hpp:551

then
	 int index = Self::make_covalent_structure_conformation_mapping(model, mcs);



# "ala5.pdb"

* pb are the terminal H

# 1vfb.cif






Number of loaded PDB files: 1
Details for each file:
-- file 1 ../../data/1vfb.cif.gz:
-- -- File exists: Yes
-- -- File is valid: Yes
-- -- Number of models: 1
-- -- Number of loaded atoms (of model with lowest index): 3408
-- -- Number of loaded SS bonds: 6
-- -- Number of discarded atoms based on model id (all models): 0
-- -- Number of discarded atoms based on chain id (all models): 0
-- -- Number of discarded atoms based on b factor beeing too high (all models): 0
-- -- Number of discarded waters (all models): 48
-- -- Number of discarded hetatoms (all models): 48
-- -- Number of discarded hydrogens (all models): 0
-- -- Number of discarded alternate location atoms (all models): 0
-- -- Number of actually discarded atoms (all models): 48
Number of embedded particles is 0
Covalent Structure File Loader statistics: 
-- -- Number of molecular covalent structures: 1
-- Molecular covalent structure 0:
-- -- Number of particles: 5405
-- -- Number of embedded particles: 3408
-- -- Number of bonds: 5468
-- -- Number of embedded bonds: 3471
-- -- Number of disulfide bonds: 6
Number of loaded PDB files: 1
Details for each file:
-- file 1 ../../data/1vfb.cif.gz:
-- -- File exists: Yes
-- -- File is valid: Yes
-- -- Number of models: 1
-- -- Number of loaded atoms (of model with lowest index): 3456
-- -- Number of loaded SS bonds: 6
-- -- Number of discarded atoms based on model id (all models): 0
-- -- Number of discarded atoms based on chain id (all models): 0
-- -- Number of discarded atoms based on b factor beeing too high (all models): 0
-- -- Number of discarded waters (all models): 0
-- -- Number of discarded hetatoms (all models): 0
-- -- Number of discarded hydrogens (all models): 0
-- -- Number of discarded alternate location atoms (all models): 0
-- -- Number of actually discarded atoms (all models): 0
Number of embedded particles is 0
Covalent Structure File Loader statistics: 
-- -- Number of molecular covalent structures: 1
-- Molecular covalent structure 0:
-- -- Number of particles: 5549
-- -- Number of embedded particles: 3456
-- -- Number of bonds: 5564
-- -- Number of embedded bonds: 3471
-- -- Number of disulfide bonds: 6
Number of loaded PDB files: 1
Details for each file:
-- file 1 ../../data/test_data_2.pdb:
-- -- File exists: Yes
-- -- File is valid: Yes
-- -- Number of models: 1
-- -- Number of loaded atoms (of model with lowest index): 32
-- -- Number of loaded SS bonds: 0
-- -- Number of discarded atoms based on model id (all models): 0
-- -- Number of discarded atoms based on chain id (all models): 0
-- -- Number of discarded atoms based on b factor beeing too high (all models): 0
-- -- Number of discarded waters (all models): 0
-- -- Number of discarded hetatoms (all models): 0
-- -- Number of discarded hydrogens (all models): 0
-- -- Number of discarded alternate location atoms (all models): 4
-- -- Number of actually discarded atoms (all models): 0
Number of embedded particles is 0
The molecular covalent structure displays incomplete chains. Skipping file.
Covalent Structure File Loader statistics: 
-- -- Number of molecular covalent structures: 0
Number of loaded PDB files: 1
Details for each file:
-- file 1 ../../data/test_data_2.pdb:
-- -- File exists: Yes
-- -- File is valid: Yes
-- -- Number of models: 1
-- -- Number of loaded atoms (of model with lowest index): 32
-- -- Number of loaded SS bonds: 0
-- -- Number of discarded atoms based on model id (all models): 0
-- -- Number of discarded atoms based on chain id (all models): 0
-- -- Number of discarded atoms based on b factor beeing too high (all models): 0
-- -- Number of discarded waters (all models): 0
-- -- Number of discarded hetatoms (all models): 0
-- -- Number of discarded hydrogens (all models): 0
-- -- Number of discarded alternate location atoms (all models): 4
-- -- Number of actually discarded atoms (all models): 0
Number of embedded particles is 0
Covalent Structure File Loader statistics: 
-- -- Number of molecular covalent structures: 1
-- Molecular covalent structure 0:
-- -- Number of particles: 49
-- -- Number of embedded particles: 32
-- -- Number of bonds: 47
-- -- Number of embedded bonds: 30
-- -- Number of disulfide bonds: 0
Number of loaded PDB files: 1
Details for each file:
-- file 1 ../../data/1bbi.pdb:
-- -- File exists: Yes
-- -- File is valid: Yes
-- -- Number of models: 1
-- -- Number of loaded atoms (of model with lowest index): 536
-- -- Number of loaded SS bonds: 6
-- -- Number of discarded atoms based on model id (all models): 0
-- -- Number of discarded atoms based on chain id (all models): 0
-- -- Number of discarded atoms based on b factor beeing too high (all models): 0
-- -- Number of discarded waters (all models): 0
-- -- Number of discarded hetatoms (all models): 0
-- -- Number of discarded hydrogens (all models): 0
-- -- Number of discarded alternate location atoms (all models): 0
-- -- Number of actually discarded atoms (all models): 0
Number of embedded particles is 0
Covalent Structure File Loader statistics: 
-- -- Number of molecular covalent structures: 1
-- Molecular covalent structure 0:
-- -- Number of particles: 1025
-- -- Number of embedded particles: 536
-- -- Number of bonds: 1040
-- -- Number of embedded bonds: 551
-- -- Number of disulfide bonds: 6
Number of loaded PDB files: 1
Details for each file:
-- file 1 ../../data/1bbi.pdb:
-- -- File exists: Yes
-- -- File is valid: Yes
-- -- Number of models: 1
-- -- Number of loaded atoms (of model with lowest index): 536
-- -- Number of loaded SS bonds: 6
-- -- Number of discarded atoms based on model id (all models): 0
-- -- Number of discarded atoms based on chain id (all models): 0
-- -- Number of discarded atoms based on b factor beeing too high (all models): 0
-- -- Number of discarded waters (all models): 0
-- -- Number of discarded hetatoms (all models): 0
-- -- Number of discarded hydrogens (all models): 0
-- -- Number of discarded alternate location atoms (all models): 0
-- -- Number of actually discarded atoms (all models): 0
Number of embedded particles is 0
Covalent Structure File Loader statistics: 
-- -- Number of molecular covalent structures: 1
-- Molecular covalent structure 0:
-- -- Number of particles: 1023
-- -- Number of embedded particles: 536
-- -- Number of bonds: 1039
-- -- Number of embedded bonds: 552
-- -- Number of disulfide bonds: 6
-- -- Number of addional disulfide bonds built upon geometrical search: 1
Number of loaded PDB files: 1
Details for each file:
-- file 1 ../../data/2wfu.cif.gz:
-- -- File exists: Yes
-- -- File is valid: Yes
-- -- Number of models: 1
-- -- Number of loaded atoms (of model with lowest index): 334
-- -- Number of loaded SS bonds: 3
-- -- Number of discarded atoms based on model id (all models): 0
-- -- Number of discarded atoms based on chain id (all models): 0
-- -- Number of discarded atoms based on b factor beeing too high (all models): 0
-- -- Number of discarded waters (all models): 37
-- -- Number of discarded hetatoms (all models): 37
-- -- Number of discarded hydrogens (all models): 0
-- -- Number of discarded alternate location atoms (all models): 0
-- -- Number of actually discarded atoms (all models): 37
Number of embedded particles is 0
Covalent Structure File Loader statistics: 
-- -- Number of molecular covalent structures: 1
-- Molecular covalent structure 0:
-- -- Number of particles: 655
-- -- Number of embedded particles: 334
-- -- Number of bonds: 661
-- -- Number of embedded bonds: 340
-- -- Number of disulfide bonds: 3
