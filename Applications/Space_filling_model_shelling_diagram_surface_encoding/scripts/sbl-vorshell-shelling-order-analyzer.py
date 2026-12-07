#! /usr/bin/env python3

from PALSE import *

data_base = PALSE_xml_DB()
data_base.load_from_directory(".","_ball_shelling_forest.xml")

shelling_orders = data_base.get_all_data_values_from_database("shelling_diagram/shelling_order_of_shell", int)
number_of_atoms = data_base.get_all_data_values_from_database("shelling_diagram/cells_of_shell/count", int)

for i in range(len(shelling_orders)):
    PALSE_statistic_handle.gnuplot2d(shelling_orders[i], number_of_atoms[i], "shelling-diagram-%i.eps" % i, "shelling orders", "number of atoms")
