#! /usr/bin/python

from PALSE import *

intervor_interf_DB = PALSE_xml_DB()
intervor_interf_DB.load_from_directory(".",".*iar-IV\.xml")
intervor_log_DB = PALSE_xml_DB()
intervor_log_DB.load_from_directory(".",".*log\.xml")

nb_interface_atoms_A_AB = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer("interface_atoms_statistics/average_connectivity/IE_A_B/number_of_atoms_type_1")
nb_interface_atoms_B_AB = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer("interface_atoms_statistics/average_connectivity/IE_A_B/number_of_atoms_type_2")

nb_interface_atoms_Wi_AB= intervor_interf_DB.get_leftmost_data_values_from_database_as_integer("interface_atoms_statistics/interface_atoms/IA_Wi/nb_interface_atoms")

nb_atoms_A = intervor_log_DB.get_leftmost_data_values_from_database_as_integer("intervor_statistics/Partners/number_of_A_atoms_kept")
nb_atoms_B = intervor_log_DB.get_leftmost_data_values_from_database_as_integer("intervor_statistics/Partners/number_of_B_atoms_kept")

#area of interface AB corresponds to the leftmost value
area_AB = intervor_log_DB.get_leftmost_data_values_from_database_as_float("intervor_statistics/interf_data_structures_stats/interface_area")

nb_interface_atoms_AB = []
nb_atoms_AB = []
for i in range(len(nb_interface_atoms_A_AB)):
    nb_interface_atoms_AB.append(nb_interface_atoms_A_AB[i] + nb_interface_atoms_B_AB[i])
    nb_atoms_AB.append(nb_atoms_A[i] + nb_atoms_B[i])



PALSE_statistic_handle.gnuplot2d(nb_atoms_AB, nb_interface_atoms_AB, "q1.eps")
PALSE_statistic_handle.gnuplot2d(nb_interface_atoms_AB, nb_interface_atoms_Wi_AB, "q2.eps")
PALSE_statistic_handle.gnuplot2d(nb_atoms_AB, area_AB, "q3.eps")
