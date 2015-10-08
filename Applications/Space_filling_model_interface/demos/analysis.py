from SBL import PALSE
from PALSE import *

data_base = PALSE_xml_DB()
data_base.load_from_directory("results", ".*ABW.*interfaces.*")
number_of_atoms_at_AB = data_base.get_leftmost_data_values_from_database("AB_interface_output/AB_interface_statistics/number_of_particles", int)
PALSE_statistic_handle.Rhist2d(number_of_atoms_at_AB, "hist-interface-atoms-AB.eps")

surface_areas_at_AB_with_A = data_base.get_leftmost_data_values_from_database("AB_interface_output/total_area_with_A", float)
surface_areas_at_AB_with_B = data_base.get_leftmost_data_values_from_database("AB_interface_output/total_area_with_B", float)

surface_areas_at_AB = []
for i in range(len(surface_areas_at_AB_with_A)):
    surface_areas_at_AB.append(surface_areas_at_AB_with_A[i] + surface_areas_at_AB_with_B[i])
PALSE_statistic_handle.Rhist2d(surface_areas_at_AB, "hist-interface-areas-AB.eps")
