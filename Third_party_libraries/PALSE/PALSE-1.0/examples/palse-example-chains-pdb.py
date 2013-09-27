#! /usr/bin/python

from PALSE import *

# Step 1: Create the database of XML trees
pdb_handler = PALSE_xml_DB()
pdb_handler.add_namespace("PDBx", "http://pdbml.pdb.org/schema/pdbx-v40.xsd")
pdb_handler.load_from_directory("data-pdb-xml")

# Step 2: List the chains and atoms of all pdb entries
chains = pdb_handler.get_all_data_values_from_database("PDBx:struct_asymCategory/PDBx:struct_asym[@id]")
atoms = pdb_handler.get_all_elements_from_database("PDBx:atom_siteCategory/PDBx:atom_site")

# Step 3: Count the number of atoms per chain
nb_atoms_per_chain = []
for i in range(len(atoms)):
    atoms[i] = pdb_handler.filter_elements_by_data_values_equal_to(atoms[i], "PDBx:group_PDB", "ATOM")
    for chain in chains[i]:
        n = len(pdb_handler.filter_elements_by_data_values_equal_to(atoms[i], "PDBx:auth_asym_id", chain))
        if n > 0:
            nb_atoms_per_chain.append(n)

# Step 4: Plot a 2D histogram using R
PALSE_statistic_handle.Rhist2d(nb_atoms_per_chain, "hist-atoms-per-chain.eps", 'atoms_per_chain')

