#! /usr/bin/env python

#import palse
from PALSE import *

# Matplotlib
#import matplotlib.pyplot as plt

# Parsing the command line



# Create a DB from a directory. 
# Then, get the  #exposed_interface_atoms
#i################################################################################

my_xml_db = PALSE_xml_DB()
my_xml_db.load_from_directory("./data-Noel", "")

txtl1 = my_xml_db.get_leftmost_values_from_database("Exposed_Atoms/Partner_Level/NB_Interface_Atoms")
my_data = PALSE_data_handle()
l1 = my_data.convert_txtlist_to_intlist(txtl1)
print l1


#finding which XML document associate 100 to the number of exposed_interface_atoms
#question xfc: the 2 files 2DQT__HL-1__cdr.xml and 1IQD__BA-C__cdr.xml are ok with 100:
# why do we get only one?
print my_xml_db.get_data_source_file("Exposed_Atoms/Partner_Level/NB_Interface_Atoms", 100)

# conversions XML etree <-> python dico <-> archive
#i################################################################################
#retrieving the first XML etree and converting it to dict of dict
#xfc-suggestion: rename the functions as 
# convert_XML_Etree_to_python_dictionary  and convert_python_dictionary_to_XML_Etree ???

## dic_xml = my_xml_db.convert_XML_Etree_to_dict(my_xml_db.database[0]) # etree to dico
dic_xml = Python_dico_vs_XML_Etree.convert_XML_Etree_to_python_dictionary(my_xml_db.database[0]) # etree to dico
new_tree = Python_dico_vs_XML_Etree.convert_python_dictionary_to_XML_Etree(dic_xml)           # dico to etree

#fancy output of XML etree into a file
f = open("./new_xml.xml", "w")
f.write(etree.tostring(new_tree, pretty_print=True))
f.close()

#add new XML etree into the database (at the last position)
my_xml_db.add_XML_etree(new_tree, "xp2")

#query again the number of exposed_interface_atoms, 1st and last value should be the same
txtl2 = my_xml_db.get_leftmost_values_from_database("Exposed_Atoms/Partner_Level/NB_Interface_Atoms")

l2 = my_data.convert_txtlist_to_intlist(txtl2)
print l2


## Saving a python dictionary into an XML archive
#i################################################################################


# direct declaration of a dictionary
dico_A = {'root': {"A":"1", "B":2, "C": {"D":4, "E":5}, "D":4}}

# incremental declaration of a dictionary
dico2 = {"D":4, "E":5}
dico1 = {"A":"1", "B":2, "C": dico2, "D":4}

dico_B = {}
dico_B['root'] = dico1


tree_A =  Python_dico_vs_XML_Etree.convert_python_dictionary_to_XML_Etree(dico_A)
tree_B =  Python_dico_vs_XML_Etree.convert_python_dictionary_to_XML_Etree(dico_B)


print( etree.tostring(tree_A) )
print( etree.tostring(tree_B) )

fp = open("./xml_1.xml", "w")
fp.write(etree.tostring(tree_A, pretty_print=True))
fp.close()
