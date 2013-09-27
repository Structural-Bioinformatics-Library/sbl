#! /usr/bin/python

from PALSE import *
from BioPALSE import *

print "Using PDB and BioPALSE"

pdb_handler_2 = BioPDB_vs_XML_Etree.load_PDB_files_from_directory("/user/tdreyfus/home/mols_archives/mols_complexes_gallery/1igt_immunoglobulin_complete")

chains_2 = pdb_handler_2.get_all_data_values_from_database("structure/model/chain[@id]")

nb_atoms_per_chain_2 = []
for i in range(len(chains_2)):
    for chain in chains_2[i]:
        print "structure/model/chain[@id='%s']/residue/atom" % chain
        atoms_2 = pdb_handler_2.get_all_elements_from_database("structure/model/chain[@id='%s']/residue/atom" % chain)
        nb_atoms_per_chain_2.append(len(atoms_2[i]))

PALSE_statistic_handle.Rhist2d(nb_atoms_per_chain_2, "hist-atoms-per-chain-2.eps")










print "Using PDBML and PALSE"

pdb_DB = PALSE_xml_DB()
pdb_DB.add_pdb_namespaces()
pdb_DB.load_from_directory("data-pdbml")


fifth_atom_sites = pdb_DB.get_all_elements_from_database("PDBx:atom_siteCategory/PDBx:atom_site[@id='5']")
atom_sites = pdb_DB.get_all_elements_from_database_as_one_list("PDBx:atom_siteCategory/PDBx:atom_site")
Ca_sites = pdb_DB.filter_elements_by_data_values_equal_to(atom_sites, "PDBx:auth_atom_id", 'CA')

print "Number of fifth atoms: " 
print len(fifth_atom_sites)
print "Number of atom sites: " 
print len(atom_sites)
print "Number of C alpha sites: " 
print len(Ca_sites)
