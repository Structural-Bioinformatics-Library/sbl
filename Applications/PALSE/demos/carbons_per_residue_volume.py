from SBL import PALSE
from PALSE import *

database = PALSE_xml_DB()

database.load_from_directory("data",".*volumes.xml")

particles = database.get_all_elements_from_database("restrictions/item")
particles = PALSE_DS_manipulator.convert_listoflists_to_list(particles)

residue_names = database.get_all_data_values_from_elements(particles, "particle/residue_name")
residue_names = sorted(set(PALSE_DS_manipulator.convert_listoflists_to_list(residue_names)))

for resname in residue_names:
    particles_of_residue = database.filter_elements_by_data_values_equal_to(particles, "particle/residue_name", resname)
    carbons_of_residue = database.filter_elements_by_data_values_equal_to(particles_of_residue, "particle/atom_name", "C")
    volumes = database.get_all_data_values_from_elements(carbons_of_residue, "total_volume", float)
    volumes = PALSE_DS_manipulator.convert_listoflists_to_list(volumes)
    if len(volumes) > 0:
        print(resname, sum(volumes)/float(len(volumes)))
    else:
        print(resname, 0)
