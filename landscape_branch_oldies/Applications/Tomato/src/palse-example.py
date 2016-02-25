#! /usr/bin/python
import numpy
import pylab
from PALSE import PALSE_xml_DB
from matplotlib import pyplot

palse_DB = PALSE_xml_DB()
palse_DB.load_from_directory("landscapes/bln/version3/results/xml_cpts",".*bln_10_1000_.*")
energy_list = palse_DB.get_all_float_from_database_as_one_list("sigma_1/item/energy")

print max(energy_list)
print min(energy_list)
print numpy.mean(energy_list)
print numpy.median(energy_list)
pyplot.hist(energy_list, bins=10)
pylab.figure()


palse_DB = PALSE_xml_DB()
palse_DB.load_from_directory("results","tomato_date_4_11_13_s_bln_10_1000_s1_m_bln_10_1000_m2_m_bln_10_1000_t_k_3_nng.xml")
x = palse_DB.get_all_float_from_database_as_one_list("el_graph/sample/energy")
print x
print max(x)
print min(x)
print numpy.mean(x)
print numpy.median(x)
x.sort()
print x
y= []
for i in range(len(x)):
    if x[i]< 20000:
        y.append(x[i])
#n, bins, patches = pylab.hist(y, 50, histtype='stepfilled')
#pylab.hist(x, bins=numpy.logspace(0.1, 1.0, 50))
#pylab.gca().set_xscale("log")
#bins = (50,100)

#pyplot.xticks(bins, ["e^%s" % i for i in bins])
#pyplot.hist(y, bins=100)
#pylab.figure()
pylab.show()
