#! /usr/bin/python

from PALSE import *

#create the xml parser
pdb_handler = PALSE_xml_DB()
#add namespaces specific to XML files from the PDB
pdb_handler.add_pdb_namespaces()
#load all xml files from the input directory
pdb_handler.load_from_directory("data-pdb-xml")

#keep all nodes in the data structure corresponding to an atom, and store them in a list
atoms = pdb_handler.get_all_nodes_from_database_as_one_list("PDBx:atom_siteCategory/PDBx:atom_site")

#keep only the carbons. Note that xpath query is the relative path from PDBx:atom_siteCategory/PDBx:atom_site
carbons = pdb_handler.filter_nodes_by_values(atoms, "PDBx:auth_atom_id", "C")

for i in atoms[0].iter():
    print i.tag

#we separate the carbons in the first 1000 atoms and the others
first_carbons = pdb_handler.filter_nodes_by_values_leq_than(carbons, "[@id]", 1000)
last_carbons = pdb_handler.filter_nodes_by_values_greater_than(carbons, "[@id]", 1000)

#keep the B_iso_or_equiv value of carbons as floats
b_iso_or_equiv_of_first_carbons = pdb_handler.get_all_float_from_nodes(first_carbons, "PDBx:B_iso_or_equiv")
b_iso_or_equiv_of_last_carbons = pdb_handler.get_all_float_from_nodes(last_carbons, "PDBx:B_iso_or_equiv")
#keep the id value of carbons as integers
id_first_carbons = pdb_handler.get_all_int_from_nodes(first_carbons, "[@id]")
id_last_carbons = pdb_handler.get_all_int_from_nodes(last_carbons, "[@id]")

#draw a graph using gnuplot from carbon id to B_iso_or_equiv value
PALSE_statistic_handle.gnuplot2d([id_first_carbons, id_last_carbons], \
                                     [b_iso_or_equiv_of_first_carbons, \
                                          b_iso_or_equiv_of_last_carbons], \
                                     "carbon-to-b-iso-or-eq.eps", \
                                     "Carbon Id vs B Iso or Equiv", \
                                     "Carbon Id", "B Iso or Equiv", \
                                     ["Id <= 1000", "Id > 1000"])
