#! /usr/bin/env python


# Note:  the XML files have been generated with the C++ code from
# abs-soft-common/skeletons/project_skeleton_cgal_alpha_shape_3_esbtl_ABW_interface_atoms


#command line option parser
from optparse import OptionParser

#import palse
from PALSE import *

import math

# Matplotlib
#import matplotlib.pyplot as plt
import Gnuplot

import pdb

## Accessing environment variable
#i################################################################################

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    



# Parsing the command line
parser = OptionParser()
(options, args) = parser.parse_args()



#
# Load all xml files


# Step 2: Create the database of XML trees
Lo_Conte_etal_analysis = PALSE_xml_DB()
Lo_Conte_etal_analysis.load_from_directory("./data-LoConte")

# Step 3: retrieve list of data from the concatenated tags of the nodes of the XML trees
# Step 4: void, since we do not perform any filtering
atoms_str = Lo_Conte_etal_analysis.get_leftmost_values_from_database("PDB_file_statistics/nb_atoms")


ds_tool = PALSE_data_handle()
all_atoms = ds_tool.convert_txtlist_to_intlist( atoms_str )

exposed_atoms_str = Lo_Conte_etal_analysis.get_leftmost_values_from_database("PDB_file_statistics/nb_exposed_atoms")
exposed_atoms  = ds_tool.convert_txtlist_to_intlist( exposed_atoms_str )

buried_atoms_str = Lo_Conte_etal_analysis.get_leftmost_values_from_database("PDB_file_statistics/nb_buried_atoms")
buried_atoms  = ds_tool.convert_txtlist_to_intlist( buried_atoms_str )


interface_atoms_str = Lo_Conte_etal_analysis.get_leftmost_values_from_database("PDB_file_statistics/nb_interface_atoms")
interface_atoms  = ds_tool.convert_txtlist_to_intlist( interface_atoms_str )

## print len(all_atoms)," ",len(buried_atoms)," ",len(exposed_atoms)



# Plots
#i################################################################################

# Step 5: perform the plots, compute the statistics

g_atoms = Gnuplot.Gnuplot()

g_atoms('set xlabel \"Number of atoms\" ')
g_atoms('set ylabel \"Number of exposed atoms\" ')
data_at_exp_at = Gnuplot.Data(all_atoms, exposed_atoms, title='Exposed f(atoms)',with_='points lw 2')
g_atoms.plot(data_at_exp_at)
g_atoms.hardcopy('all_atoms_versus_exposed_atoms.eps',enhanced=1,color=0,fontsize=24)


#g('set logscale y')
# g_atoms('set xlabel \"Number of atoms in the complex\" ')
# g_atoms('set ylabel \"Number of interface atoms\" ')

# data1 = Gnuplot.Data(all_atoms, interface_atoms, title='Exposed f(atoms)',with_='points lw 2')
# g_atoms.plot(data1)
# g_atoms.hardcopy('all_atoms_versus_interface_atoms.eps',enhanced=1,color=0,fontsize=24)

# Some correlations
#i################################################################################

correlate = PALSE_statistic_handle()
correlate.pearson(all_atoms, exposed_atoms, 'atoms', 'exposed')

#complex_name	= affinity_data.get_all_values_from_tree("complex/name", affinity_data.database[0])
#affinity_value	= ds_tool.convert_txtlist_to_floatlist(affinity_data.get_all_values_from_tree("complex/Kd", affinity_data.database[0]))

# Manipulations with lists and dicos
#i################################################################################

# make a dico mapping the filename to the total number of atoms                           filename_partner_code
filenames = Lo_Conte_etal_analysis.get_leftmost_values_from_database("PDB_file_statistics/filename_partner_code")
fname_to_nb_exposed_atoms = ds_tool.make_dictionnary(filenames, all_atoms)

dico_R = {}
dico_R['root'] = fname_to_nb_exposed_atoms

# converting the dico to an XML Etree
tree_R = Python_dico_vs_XML_Etree.convert_python_dictionary_to_XML_Etree(dico_R)

pdb.set_trace()

# saving it into an XML file
ofp = open("partner_to_nb_atoms.xml", "w")
ofp.write(etree.tostring(tree_R, pretty_print=True))
ofp.close()




# Histograms
#i################################################################################

freq_b = [0.2, 0.1, 0.4, 0.1, 0.2]
freq_e = [0.1, 0.2, 0.4, 0.1, 0.2]
freq_i = [0, 0.1, 0.4, 0.1, 0.3]

g_freq=Gnuplot.Gnuplot()


x_b = [0,3,6,9,12]
x_e = [1,4,7,10,13]
x_i = [2,5,8,11,14]

# returns a list of lists of size 5
x_b_lists = Lo_Conte_etal_analysis.get_all_values_from_database("PDB_file_statistics/AA_buried_count_by_group/item")
print x_b_lists

print ds_tool.convert_txt_listoflists_to_int_listoflists( x_b_lists )



# add ls for line-style to remove dashes
# tune xrange to shift to the right
# play with xtics to plut the names of the groups

data_b = Gnuplot.Data(x_b, freq_b, with_='imp lw 40')
data_e = Gnuplot.Data(x_e, freq_e, with_='imp lw 40')
data_i = Gnuplot.Data(x_i, freq_i, with_='imp lw 40')

g_freq("set xrange [-1:15]")
g_freq.plot(data_b, data_e, data_i)
g_freq.hardcopy('BEI.eps',enhanced=1,color=1,fontsize=24)


