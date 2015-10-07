from SBL import PALSE
from PALSE import *

database = PALSE_xml_DB()

database.load_from_directory("data",".*volumes.xml")

residue_volumes = []

particles = database.get_all_elements_from_database("restrictions/item")

for particles_per_file in particles:

    chain_identifiers = database.get_all_data_values_from_elements(particles_per_file, "particle/chain_identifier")
    chain_identifiers = sorted(set(PALSE_DS_manipulator.convert_listoflists_to_list(chain_identifiers)))
    for chain in chain_identifiers:
        particles_per_chain = database.filter_elements_by_data_values_equal_to(particles_per_file, "particle/chain_identifier", chain)
        residue_sequence_numbers = database.get_all_data_values_from_elements(particles_per_chain, "particle/residue_sequence_number", int)
        residue_sequence_numbers = sorted(set(PALSE_DS_manipulator.convert_listoflists_to_list(residue_sequence_numbers)))
        for i in residue_sequence_numbers:
            particles_of_residue = database.filter_elements_by_data_values_equal_to(particles_per_chain, "particle/residue_sequence_number", str(i))
            volumes_of_particles = database.get_all_data_values_from_elements(particles_of_residue, "total_volume", float)
            volumes_of_particles = PALSE_DS_manipulator.convert_listoflists_to_list(volumes_of_particles)
            residue_volumes.append(sum(volumes_of_particles))

PALSE_statistic_handle.Rhist2d(residue_volumes, "results/residue_volumes_histogram.ps", 'Volume_of_Residues', 16, 20)
