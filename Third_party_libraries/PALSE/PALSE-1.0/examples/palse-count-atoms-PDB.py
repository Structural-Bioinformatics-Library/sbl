#! /usr/bin/python

from PALSE import *

pdb_DB = PALSE_xml_DB()
pdb_DB.add_pdb_namespaces()
pdb_DB.load_from_directory("/net/proj/abs/tempdata/mols_archives/PDB/28november2012/data-pdbml/Janin")

atom_sites = pdb_DB.get_all_elements_from_database("PDBx:atom_siteCategory/PDBx:atom_site")

nb_atoms = []
for l in atom_sites:
    nb_atoms.append(len(l))

nb_atoms.sort()
print "Minimal number of atoms"
print min(nb_atoms)
print "Maximal number of atoms"
print max(nb_atoms)

print "Median:"
print nb_atoms[int(len(nb_atoms)/2)]
