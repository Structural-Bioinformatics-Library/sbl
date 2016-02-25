#! /usr/bin/python
import numpy
import pylab
from PALSE import PALSE_xml_DB
from matplotlib import pyplot

palse_DB = PALSE_xml_DB()
palse_DB.load_from_directory("landscapes/bln/version3/results/xml_cpts","tomato__d_results_s_bln_46_10000_s1_dot_dat_k_20.xml")
energy_list = palse_DB.get_all_float_from_database_as_one_list("sigma_1/item/energy")


print max(energy_list)
print min(energy_list)
print numpy.mean(energy_list)
print numpy.median(energy_list)
print energy_list
energy_list.sort()
energy_list.pop()
pyplot.hist(energy_list, bins=100)
pylab.show()


