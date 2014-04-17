# SOFTWARE LICENSE AGREEMENT

# PLEASE READ THIS SOFTWARE LICENSE AGREEMENT CAREFULLY BEFORE 
# USING THE SOFTWARE

# 1- Scope of the license: Software PALSE v0.9

# Initial software by 
# F. Cazals and T. Dreyfus and A. Lheritier and N. Malod-Dognin
# Copyright  Inria, All Rights Reserved, 2012.

# hereinafter "the Software".

# This Software has been developed by researchers of the ABS project
# team at Inria (Institut National de Recherche en Informatique et
# Automatique - Domaine de Voluceau, Rocquencourt - BP 105, 78153 Le
# Chesnay Cedex, FRANCE).

# Inria holds all the ownership rights on the Software. 

# 2- Delivery of the Software 

# The Software is provided as Python source code.  The Software is still
# being currently developed. It is Inria's aim for the Software to be
# used by the scientific community so as to test it, evaluate it and
# improve it.

# 3- Rights granted

# Inria freely grants, for the duration of the copyright, the worldwide
# non-exclusive right to use the Software for non-commercial research
# purposes only.

# NO SOURCE CODE MODIFICATION IS AUTHORIZED WITHOUT INRIA
# APPROVAL. PLEASE CONTACT THE MAIN DEVELOPER (Frederic.Cazals@inria.fr)
# IF SUCH USE IS DESIRED.

# NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. PLEASE CONTACT INRIA IF SUCH USE IS DESIRED (rev-ppi@inria.fr).

# 4- Users commitment 

# User undertakes to comply with the terms of the license.  Every user
# of the Software can communicate to the developers of PALSE v0.9
# (Frederic.Cazals@inria.fr) his/her remarks as to the use of the
# Software.

# 5- Publication

# In case of using the Software for a publication or other results
# obtained through the use of the Software, user should contact
# Frederic.Cazals@inria.fr.  User undertakes to retain the copyright
# notices, as well as the name of the authors, in their initial form.

# 6- Liability

# This Software is provided "as is" and user undertakes to use the
# software on its own and entire liability. Any express or implied
# warranties, including, but not limited to, the implied warranties of
# merchantability and fitness for a particular purpose are disclaimed.

# User recognizes that the Software is a research prototype, and may
# therefore comprise defects or errors, for which Inria is not bound to
# ensure any guarantee nor maintenance services.

# In noevent shall Inria or the Software's authors be liable for any
# direct, indirect, incidental, special, exemplary, or consequential
# damages (including, but not limited to loss of use, data, or profits
# or business interruption) suffered by the users as a result of the use
# of the Software, as well as for any difficulty experienced while using
# them or for it being impossible to use.

# 7- Disputes

# This license shall be construed according to and governed by French
# law. Any dispute relating to the interpretation or the performance of
# this license shall be referred to the competent French Court.

#from xml.dom import minidom
from lxml import etree
import xml.etree.ElementTree as ET

#regular expressions
import re

#system dependent 
import sys

#os depedent
import os

# R 
import rpy2.robjects as robjects

#Stats
from scipy import stats

#Gnuplot
import Gnuplot


##\addPackageComponent{PALSE, Python_dico_vs_XML_Etree, PALSE.py, A class performing manipulations between python dictionaries and XML Etrees.}
class Python_dico_vs_XML_Etree:

	##Recursive function that converts an etree node tree into a dict. Should not be called directly !
	@staticmethod
	def elem_to_dict(node):
		
		d = {}
		key = node.tag
		if node.text.strip()!='':
			d[key] = node.text.strip()
			return d
		value = {}
		for e in node.iterchildren():
			value = dict(value.items() + Python_dico_vs_XML_Etree.elem_to_dict(e).items())
		d[key] = value
		return d

	@staticmethod
	def dict_to_elem(dic):
		"""
		Recursive function that convert a dict of dict into an element tree
		Should not be called directly !
		"""
		node_list=[]
		for key,val in dic.iteritems():
			# try to create an element with a specific
			# key. If the key is not valid, replace it by
			# a possibly good one
			try:
				my_elem = etree.Element(key)
			except:
				my_elem = etree.Element("tag" + key)
			if type(val)!=type({}):
				my_elem.text = str(val)
			else:
				elist = Python_dico_vs_XML_Etree.dict_to_elem(val)
				for e in elist:
					my_elem.append(e)
			node_list.append(my_elem)
		return node_list
	
	@staticmethod
	def convert_python_dictionary_to_XML_Etree(dic):
		"""
		Function that convert a dict of dict into an element tree
		"""
		my_forest = Python_dico_vs_XML_Etree.dict_to_elem(dic)
		if len(my_forest)==1:
			print "rooted tree\n"
			return(etree.ElementTree(my_forest[0]))
		
	@staticmethod
	def convert_XML_Etree_to_python_dictionary(my_tree):
		"""
		Function that converts an etree node tree into a dict.
		"""
		return Python_dico_vs_XML_Etree.elem_to_dict(my_tree.getroot())

# class PALSE_xml_DB
# xfc: formerly PALSE_xml_handle
#i################################################################################
class PALSE_xml_DB:

	"""
	This class parses a list of xml files, returns one Element Tree (ETree)
	for each of them, and allows selecting specific nodes of
	a given ETree thanks to a so-called XPath query.
	
	xfc-comment: possibly pass the filter string to build_Document_Object_Models(self)
	"""
	
	def __init__(self):
		"""
		Constructor
		"""
		self.database = []
		self.filenames = []
		self.input_dir = ""
		self.input_file_filter_str = "" # string for the regexp used to filter the input files
		self.re_attrib = re.compile("\[@(.+)\]$")

	def __len__(self):
		return len(self.database)

	def append(self, et):
		"""
		Add a etree to the database.
		"""
		self.database.append(et)
		
	def add_pdb_namespaces(self):
		"""
		Add all namespaces specific to xml files from PDB.
		"""
		self.add_namespace("PDBx", "http://pdbml.pdb.org/schema/pdbx-v40.xsd")
		
	def add_namespace(self, prefix, uri):
		"""
		Add a namespace represented by a URI and its prefix.
		"""
		ET._namespace_map[uri] = prefix
	
	def convert_prefix_to_uri(self, xpath_query):
		"""
		Convert all registered prefixes in the query to their associated URI.
		"""
		new_query = xpath_query
		for uri in ET._namespace_map:
			new_query = re.sub("%s:" % ET._namespace_map[uri], "{%s}" % uri, new_query)
		return new_query

	def get_attribute(self, xpath_query):
		"""
		Returns the following pair: first, a boolean that is
		True iff the XPath query points to the attribute of a
		tag; second, if first is True, it is the attribute.
		"""
		rem_attrib = self.re_attrib.search(xpath_query)
		if rem_attrib:
			return [True, rem_attrib.group(1)]
		else:
			return [False, ""]
		

	def load_from_directory(self, input_dir, regex=""):
		"""
		Parse the input directory, possibly filter the filenames, and build one ETree
		for each file retained.
		"""
		self.input_dir = input_dir
		self.input_file_filter_str = regex
		re_filter = re.compile("")
		if self.input_file_filter_str != "":
			re_filter = re.compile(self.input_file_filter_str)

		#ls_cmd = "ls %s/*.xml" % self.input_dir
		#list_of_files =  os.popen(ls_cmd).readlines()
		
		list_of_files = os.listdir(self.input_dir)
		xml_counter = 0
		for fname in list_of_files:
			#dir_fname = list_of_files[i][:-1]
			#fname = os.path.split(dir_fname)[1]
			dir_fname = self.input_dir+"/"+fname
			#only consider .xml or .XML files
			
			splitted_name = fname.split('.')
			ext = splitted_name[ len(splitted_name)-1 ]
			
			if ext=="xml" or ext=="XML":
				xml_counter+=1
				# if a filter has been passed, make sure that the file name matches the constraint
				if self.input_file_filter_str != "":
					rem = re_filter.search(fname)
					if not rem:
						continue
				#print "XML: Loading "+fname
				try:
					xml1 = etree.parse(dir_fname)
					self.database.append(xml1)
					self.filenames.append(dir_fname)
				except:
					print "--> XML Error: Cannot load "+fname+"\n"

		print "XML: "+str(len(self.database))+" / "+str(xml_counter)+" files were loaded\n"
		
	
	def add_XML_etree(self, my_tree, tree_name):
		"""
		Add the given Element tree into the database (at the last position)
		"""
		self.database.append(my_tree)
		self.filenames.append(tree_name)

	def get_leftmost_data_value_from_tree(self, xpath_query, my_tree):
		"""
		Retrieves the first (leftmost) data_value matching the XPath query in the given ETree
		"""
		root=my_tree.getroot()
		data_value_list=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for node in root.iterfind(new_query):
			p = self.get_attribute(xpath_query)
			if p[0]:
				data_value_list.append(node.attrib[p[1]])
			else:
				data_value_list.append(node.text)
		return data_value_list[0]

	def get_rightmost_data_value_from_tree(self, xpath_query, my_tree):
		"""
		Retrieves the last (rightmost) data_value matching the XPath query in the given ETree
		"""
		root=my_tree.getroot()
		data_value_list=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for node in root.iterfind(new_query):
			p = self.get_attribute(xpath_query)
			if p[0]:
				data_value_list.append(node.attrib[p[1]])
			else:
				data_value_list.append(node.text)
		return data_value_list[-1]
	
	def get_leftmost_data_values_from_database(self, xpath_query):
		"""
		Retrieves list of leftmost data_values matching the XPath query over all the ETrees of the database
		(one leftmost data_value per ETree)
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			try:
				data_value = self.get_leftmost_data_value_from_tree(new_query, self.database[i])
				L.append(data_value)
			
			except:
				print "Cannot find: "+xpath_query+" in XML "+str(i)
				exit(1)
		return(L)
	
	def get_rightmost_data_values_from_database(self, xpath_query):
		"""
		Retrieves list of rightmost data_values matching the XPath query over all the ETrees of the database
		(one rightmost data_value per ETree)
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			try:
				data_value = self.get_rightmost_data_value_from_tree(new_query, self.database[i])
				L.append(data_value)
			
			except:
				print "Cannot find: "+xpath_query+" in XML "+str(i)
				exit(1)
		return(L)
	
	
	def get_leftmost_data_values_from_database_as_integer(self, xpath_query):
		"""
		Retrieves list of leftmost integer data_values matching the XPath query over all the ETrees of the database
		(one leftmost data_value per ETree)
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			try:
				data_value = self.get_leftmost_data_value_from_tree(new_query, self.database[i])
				L.append(int(data_value))
			
			except:
				print "Cannot find: "+xpath_query+" in XML "+str(i)
				exit(1)
		return(L)
	
	
	
	def get_rightmost_data_values_from_database_as_integer(self, xpath_query):
		"""
		Retrieves list of rightmost integer data_values matching the XPath query over all the ETrees of the database
		(one rightmost data_value per ETree)
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			try:
				data_value = self.get_rightmost_data_value_from_tree(new_query, self.database[i])
				L.append(int(data_value))
			
			except:
				print "Cannot find: "+xpath_query+" in XML "+str(i)
				exit(1)
		return(L)
	
	
	def get_leftmost_data_values_from_database_as_float(self, xpath_query):
		"""
		Retrieves list of leftmost float data_values matching the XPath query over all the ETrees of the database
		(one leftmost data_value per ETree)
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			try:
				data_value = self.get_leftmost_data_value_from_tree(new_query, self.database[i])
				L.append(float(data_value))
			
			except:
				print "Cannot find: "+xpath_query+" in XML "+str(i)
				exit(1)
		return(L)
	
	def get_rightmost_data_values_from_database_as_float(self, xpath_query):
		"""
		Retrieves list of rightmost float data_values matching the XPath query over all the ETrees of the database
		(one rightmost data_value per ETree)
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			try:
				data_value = self.get_rightmost_data_value_from_tree(new_query, self.database[i])
				L.append(float(data_value))
			
			except:
				print "Cannot find: "+xpath_query+" in XML "+str(i)
				exit(1)
		return(L)
	
	def get_all_data_values_from_tree(self, xpath_query, my_tree):
		"""
		Retrieves the list of all the data_values matching the XPath query in the given ETree
		"""
		root=my_tree.getroot()
		data_value_list=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for node in root.iterfind(new_query):
			p = self.get_attribute(xpath_query)
			if p[0]:
				data_value_list.append(node.attrib[p[1]])
			else:
				data_value_list.append(node.text)
		return data_value_list
	
	def get_all_data_values_from_tree_as_float(self, xpath_query, my_tree):
		"""
		Retrieves the list of all the float numbers matching the XPath query in the given ETree
		"""
		root=my_tree.getroot()
		data_value_list=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for node in root.iterfind(new_query):
			p = self.get_attribute(xpath_query)
			if p[0]:
				data_value_list.append(float(node.attrib[p[1]]))
			else:
				data_value_list.append(float(node.text))
		return data_value_list
	
	def get_all_data_values_from_tree_as_integer(self, xpath_query, my_tree):
		"""
		Retrieves the list of all the float numbers matching the XPath query in the given ETree
		"""
		root=my_tree.getroot()
		data_value_list=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for node in root.iterfind(new_query):
			p = self.get_attribute(xpath_query)
			if p[0]:
				data_value_list.append(int(node.attrib[p[1]]))
			else:
				data_value_list.append(int(node.text))
		return data_value_list
	
	def is_data_value_in_tree(self, xpath_query, my_tree, data_value):
		"""
		Is the given data_value pointed by the given Xpath query
		"""
		root=my_tree.getroot()
		new_query = self.convert_prefix_to_uri(xpath_query)
		for node in root.iterfind(new_query):
			p = self.get_attribute(xpath_query)
			if p[0]:
				if node.attrib[p[1]] == str(data_value):
					return True
			else:
				if node.text == str(data_value):
					return True
		return False
	
	def get_data_source_file(self, xpath_query, data_value):
		"""
		Retrieves the filename list of all XML documents having the given data_value pointed by the given XPath query
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			if self.is_data_value_in_tree(new_query, self.database[i], data_value):
				L.append( self.filenames[i] )
		return(L)
	
	def get_all_data_values_from_database(self, xpath_query):
		"""
		Retrieves the list of all the data_values matching the XPath query in each ETree, and
		returns them as a list of lists (one list per ETree)
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			try:
				sublist = self.get_all_data_values_from_tree(new_query, self.database[i])
				L.append(sublist)
			except:
				print "Cannot find: "+ xpath_query +" in XML "+str(i)
				exit(1)
		return(L)

	def get_all_float_from_database(self, xpath_query):
		"""
		Retrieves the list of all the float numbers matching the XPath query in each ETree, and
		returns them as a list of lists (one list per ETree)
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			try:
				sublist = self.get_all_data_values_from_tree_as_float(new_query, self.database[i])
				L.append(sublist)
			except:
				print "Cannot find: "+ xpath_query +" in XML "+str(i)
				exit(1)
		return(L)

	def get_all_float_from_database_as_one_list(self, xpath_query):
		"""
		Retrieves the list of all the float numbers matching the XPath query in each ETree, and
		returns them as one list
		"""
		L= self.get_all_float_from_database(xpath_query)
		l = []
		for x in L:
			l += x
		return l

	def get_all_int_from_database(self, xpath_query):
		"""
		Retrieves the list of all the integers matching the XPath query in each ETree, and
		returns them as a list of lists (one list per ETree)
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			try:
				sublist = self.get_all_int_from_tree(new_query, self.database[i])
				L.append(sublist)
			except:
				print "Cannot find: "+ xpath_query +" in XML "+str(i)
				exit(1)
		return(L)

	def get_all_int_from_database_as_one_list(self, xpath_query):
		"""
		Retrieves the list of all the float numbers matching the XPath query in each ETree, and
		returns them as one list
		"""
		L= self.get_all_int_from_database(xpath_query)
		l = []
		for x in L:
			l += x
		return l
	
	
	def get_data_values_from_elements(self, elements, xpath_query):
		"""
		Retrieves the list of all the data_values matching the XPath query in the given list of elements
		"""
		data_value_list=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for element in elements:
			for x in element.iterfind(new_query):
				p = self.get_attribute(xpath_query)
				if p[0]:
					data_value_list.append(x.attrib[p[1]])
				else:
					data_value_list.append(x.text)
		return data_value_list
	
	def get_data_values_from_elements_as_float(self, elements, xpath_query):
		"""
		Retrieves the list of all the data_values matching the XPath query in the given list of elements
		"""
		data_value_list=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for element in elements:
			for x in element.iterfind(new_query):
				p = self.get_attribute(xpath_query)
				if p[0]:
					data_value_list.append(float(x.attrib[p[1]]))
				else:
					data_value_list.append(float(x.text))
		return data_value_list
	
	def get_data_values_from_elements_as_integer(self, elements, xpath_query):
		"""
		Retrieves the list of all the data_values matching the XPath query in the given list of elements
		"""
		data_value_list=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for element in elements:
			for x in element.iterfind(new_query):
				p = self.get_attribute(xpath_query)
				if p[0]:
					data_value_list.append(int(x.attrib[p[1]]))
				else:
					data_value_list.append(int(x.text))
		return data_value_list
		
	
	def get_all_elements_from_tree(self, xpath_query, my_tree):
		"""
		Retrieves the list of all the elements matching the XPath query in the given ETree
		"""
		root=my_tree.getroot()
		element_list=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for element in root.iterfind(new_query):
			element_list.append(element)
		return element_list
	
	def get_all_elements_from_database(self, xpath_query):
		"""
		Retrieves the list of all the elements matching the XPath query in each ETree, and
		returns them as a list of lists (one list per ETree)
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			try:
				sublist = self.get_all_elements_from_tree(new_query, self.database[i])
				L.append(sublist)
			except:
				print "Cannot find: "+ xpath_query +" in XML "+str(i)
                                exit(1)
		return(L)
	
	def get_all_elements_from_database_as_one_list(self, xpath_query):
		"""
		Retrieves the list of all the elements matching the XPath query in each ETree, and
		returns them as a list of lists (one list per ETree)
		"""
		L=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for i in range(len(self.database)):
			try:
				L += self.get_all_elements_from_tree(new_query, self.database[i])
			except:
				print "Cannot find: "+ xpath_query +" in XML "+str(i)
				exit(1)
		return(L)

	def get_leftmost_serialized_list_from_tree(self, xpath_query, my_tree):
		"""
		Retrieves the first (leftmost) boost serialized vector/list matching the XPath query in the given ETree
		"""
		root=my_tree.getroot()
		data_value_list=[]
		new_query = self.convert_prefix_to_uri(xpath_query)
		for element in root.iterfind(new_query):
			if element.tag=="item":
				data_value_list.append(element.text)
                return data_value_list
	
	def filter_elements_by_data_values_compare_to(self, elements, xpath_query, data_value, comp):
		"""
		Filter the input elements and create a list of filtered
		elements as follows: for each element in the input list, if
		there exists a child pointed by the xpath query having
		as text a number positively compared to the input
		data_value with the imput comparator, it is added to the
		filtered output. Note that the pointed data_values have to
		be convertible to float.
		"""
		filtered_elements = []
		new_query = self.convert_prefix_to_uri(xpath_query)
		for element in elements:
			is_ok = False
			for x in element.iterfind(new_query):
				if not is_ok:
					p = self.get_attribute(xpath_query)
					if p[0]:
						if comp(x.attrib[p[1]], data_value):
							filtered_elements.append(element)
							is_ok = True
					else:
						if comp(x.text, data_value):
							filtered_elements.append(element)
							is_ok = True
		return filtered_elements
	
	def filter_elements_by_data_values_equal_to(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the equal comparator.
		"""

		def comp(x, y): return x == y
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
	
	def filter_elements_by_data_values_equal_to_integer(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the equal comparator for integers.
		"""

		def comp(x, y): return int(x) == int(y)
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
	
	def filter_elements_by_data_values_equal_to_float(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the equal comparator for floats.
		"""

		def comp(x, y): return float(x) == float(y)
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
	
	def filter_elements_by_data_values_lower_than(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the less comparator.
		"""

		def comp(x, y): return x < y
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
	
	def filter_elements_by_data_values_lower_than_integer(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the less comparator of integers.
		"""

		def comp(x, y): return int(x) < int(y)
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
	
	def filter_elements_by_data_values_lower_than_float(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the less comparator of floats.
		"""

		def comp(x, y): return float(x) < float(y)
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
	
	
	def filter_elements_by_data_values_leq_than(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the less or equal comparator.
		"""

		def comp(x, y): return x <= y
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)

	def filter_elements_by_data_values_leq_than_integer(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the less or equal comparator of integers.
		"""

		def comp(x, y): return int(x) <= int(y)
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
	
	def filter_elements_by_data_values_leq_than_float(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the less or equal comparator of floats.
		"""

		def comp(x, y): return float(x) <= float(y)
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
	
	def filter_elements_by_data_values_greater_than(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the more comparator.
		"""

		def comp(x, y): return x > y
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
	
	def filter_elements_by_data_values_greater_than_integer(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the more comparator of integers.
		"""

		def comp(x, y): return int(x) > int(y)
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
	
	def filter_elements_by_data_values_greater_than_float(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the more comparator of floats.
		"""

		def comp(x, y): return float(x) > float(y)
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
	

	def filter_elements_by_data_values_geq_than(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the more or equal comparator.
		"""

		def comp(x, y): return x >= y
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)

	def filter_elements_by_data_values_geq_than_integer(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the more or equal comparator of integers.
		"""

		def comp(x, y): return int(x) >= int(y)
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)

	def filter_elements_by_data_values_geq_than_float(self, elements, xpath_query, data_value):
		"""
		Same as previous but with the more or equal comparator of integers.
		"""

		def comp(x, y): return float(x) >= float(y)
		return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)


# class PALSE_DS_manipulator
#i################################################################################
class PALSE_DS_manipulator:
	"""
	A class providing functions to manipulate python Data
	Structures in general, and lists of strings / native python data
	types in particular.
	"""
	
	@staticmethod
	def convert_txtlist_to_floatlist(l):
		"""
		Converts a list of strings into a list of float values
		"""
		float_l = []
		for i in range(len(l)):
			float_l.append( float(l[i]) )
		return float_l
	
	@staticmethod
	def convert_txtlist_to_intlist(l):
		"""
		Converts a list of strings into a list of integer values
		"""
		int_l = []
		for i in range(len(l)):
			int_l.append( int(l[i]) )
		return int_l
	
	@staticmethod
	def convert_txt_listoflists_to_int_listoflists(ll):
		"""
		Returns a list of lists of integers
		"""
		int_ll = []
		for l in ll:
			int_ll.append( PALSE_DS_manipulator.convert_txtlist_to_intlist(l) )
		return int_ll	
	
	
	@staticmethod
	def convert_txt_listoflists_to_float_listoflists(ll):
		"""
		Returns a list of lists of integers
		"""
		float_ll = []
		for l in ll:
			float_ll.append( PALSE_DS_manipulator.convert_txtlist_to_floatlist(l) )
		return float_ll	
	
	@staticmethod
	def print_two_lists(l1, l2, name1, name2, filename):
		"""
		writes the contents of the given two lists into a .csv file
		"""
		my_file = open(filename, "w")
		my_file.write("\""+name1+"\",\""+name2+"\"\n")
		for i in range(len(l1)):
			my_file.write('%.20f,%.20f\n' % ( l1[i], l2[i] ) )
		my_file.close()

	@staticmethod
	def make_dictionnary(key_list, data_list):
		"""
		Builds a dictionnary, using Key_list's elements as key, and data_list's element as data
		"""
		dic={}
		if len(key_list)!=len(data_list):
			return dic
		for i in range(len(key_list)):
			dic[ key_list[i] ] = data_list[i]
		return dic
	
	@staticmethod
	def filter_dictionnary_by_keyvalues(dic, allowed_keys):
		"""
		Creates a dictionnary from the pairs <key,data> in dic such that key is in allowed_keys
		"""
		filtered_dic={}
		for akey in allowed_keys:
			if akey in dic:
				filtered_dic[akey] = dic[akey]
		return filtered_dic
	
	@staticmethod
	def filter_dictionnary_by_keyregexp(dic, regexp_str):
		"""
		Creates a dictionnary from the pairs <key,data> in dic such that key satisfies the regular expression regexp_str
		"""
		filtered_dic={}
		regexp_filter = re.compile(regexp_str)
		for key,val in dic.iteritems():
			if regexp_filter.match(key):
				filtered_dic[key] = val
		return filtered_dic
	
	@staticmethod
	def filter_dictionnary_by_datavalues(dic, allowed_data):
		"""
		Creates a dictionnary from the pairs <key,data> in dic such that data is in allowed_data
		"""
		filtered_dic={}
		for key,data in dic.iteritems():
			if data in allowed_data:
				filtered_dic[key] = data
		return filtered_dic
	
	@staticmethod
	def filter_dictionnary_by_data_less(dic, UB):
		"""
		Creates a dictionnary from the pairs <key,data> in dic such that data is less than UB
		"""
		filtered_dic={}
		for key,data in dic.iteritems():
			if data < UB:
				filtered_dic[key] = data
		return filtered_dic
	
	@staticmethod
	def filter_dictionnary_by_data_geq(dic, LB):
		"""
		Creates a dictionnary from the pairs <key,data> in dic such that data is greater or equal to LB
		"""
		filtered_dic={}
		for key,data in dic.iteritems():
			if data >= LB:
				filtered_dic[key] = data
		return filtered_dic
	
	
	@staticmethod
	def convert_csvfile_to_xmlfile(csvfilename, xmlfilename):
		"""
		Converts a .csv file into a .xml file
		"""
		try:
			incsv  = open(csvfilename, "r")
		except IOError:
			print "Fatal error, as I Could not open ",csvfilename
		try:
			outxml = open(xmlfilename, "w")
		except IOError:
			print "Fatal error, as I Could not open ",xmlfilename
		
		outxml.write( "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n" )
		outxml.write( "<Document>\n" )
		
		# we suppose that the first line contains the tag names
		nb_line=0
		tag_name=[]
		tag_data=[]
		for line in incsv:
			nb_line+=1
			splitted_line = line.split(',')
			if nb_line==1:
				tag_name = splitted_line
			else:
				tag_data = splitted_line
				outxml.write("\t<Row>")
				for i in range(len(tag_data)):
					data = tag_data[i].strip()
					tag = tag_name[i].strip()
					outxml.write("\t<%s>%s</%s>" % (tag, data, tag))
				outxml.write("\t</Row>\n")
		outxml.write( "</Document>\n" )
		outxml.close()
		incsv.close()
	

# class PALSE_statistic_handle
#i################################################################################		
class PALSE_statistic_handle:
	"""
	A class providing elementary statistics and plotting facilities.
	All its functions are static members, and
	resort to low level operations borrowed to R and scientific python.
	"""
	
	@staticmethod
	def gnuplot2d(lx, ly, ofilename, _title = '', namex='x', namey='y', lytitles = [], lywith = []):
		"""
		Plots the data of list L1 against the ones of L2 using
		gnuplot. The arguments are in order: the list of x row data;
		the list of y row data (a list of list), the output
		file name, the main title of the graph, the x axis
		name, the y axis name, a title for each y row data, a
		drawing method for each y row data
		"""
		
		graph = Gnuplot.Gnuplot()
		graph('set xlabel \"%s\"' % namex)
		graph('set ylabel \"%s\"' % namey)
		
		graphs = []
		for i in range(len(lx)):
			if len(lytitles) == 0 and len(lywith) == 0:
				graphs.append(Gnuplot.Data(lx[i], ly[i]))
			elif len(lytitles) == 1 and  len(lywith) == 0:
				graphs.append(Gnuplot.Data(lx[i], ly[i], title = lytitles[0]))
			elif len(lytitles) > 1 and  len(lywith) == 0:
				graphs.append(Gnuplot.Data(lx[i], ly[i], title = lytitles[i]))
			elif len(lytitles) == 0 and  len(lywith) == 1:
				graphs.append(Gnuplot.Data(lx[i], ly[i], title = lytitles[0], with_=lywith[0]))
			elif len(lytitles) == 1 and  len(lywith) == 1:
				graphs.append(Gnuplot.Data(lx[i], ly[i], title = lytitles[1], with_=lywith[0]))
			elif len(lytitles) > 1 and  len(lywith) == 1:
				graphs.append(Gnuplot.Data(lx[i], ly[i], title = lytitles[i], with_=lywith[0]))
			elif len(lytitles) == 0 and  len(lywith) > 1:
				graphs.append(Gnuplot.Data(lx[i], ly[i], title = lytitles[0], with_=lywith[i]))
			elif len(lytitles) == 1 and  len(lywith) > 1:
				graphs.append(Gnuplot.Data(lx[i], ly[i], title = lytitles[1], with_=lywith[i]))
			elif len(lytitles) > 1 and  len(lywith) > 1:
				graphs.append(Gnuplot.Data(lx[i], ly[i], title = lytitles[i], with_=lywith[i]))

		for i in range(len(graphs)):
			if i == 0:
				graph.plot(graphs[i], title = _title)
			else:
				graph.replot(graphs[i])
				
		graph.hardcopy(ofilename, enhanced=1,color=1,fontsize=24)

	@staticmethod
	def Rhist2d(l, ofilename, name1='l', fontsize = 16):
		"""
		Plots the histogram of data in l using R
		"""
		#setting up R object
		rcommand1 = "postscript(\""+ofilename+"\")"
		robjects.r(rcommand1)
		robjects.r("par(ps=%d)" % fontsize)
		x_R = robjects.FloatVector(l)
		robjects.globalenv[name1] = x_R
		string_plot = "hist("+name1+")"
		robjects.r(string_plot)
		robjects.r("dev.off()")

	@staticmethod
	def Rplot2d(l1, l2, ofilename, name1='l1', name2='l2', fontsize = 16):
		"""
		Plots the data of list L1 against the ones of L2 using R
		"""
		#setting up R object
		rcommand1 = "postscript(\""+ofilename+"\")"
		robjects.r(rcommand1)
		robjects.r("par(ps=%d)" % fontsize)
		x_R = robjects.FloatVector(l1)
		y_R = robjects.FloatVector(l2)
		robjects.globalenv[name1] = x_R
		robjects.globalenv[name2] = y_R
		string_plot = "plot("+name1+","+name2+", pch=4)"
		robjects.r(string_plot)
		robjects.r("dev.off()")

	@staticmethod
	def Rspearman(l1, l2, name1='l1', name2='l2'):
		"""
		Computes Spearman's correlation between the data of list L1 and the ones of L2 using R
		"""
		#setting up R object
		x_R = robjects.FloatVector(l1)
		y_R = robjects.FloatVector(l2)
		robjects.globalenv['x_R'] = x_R
		robjects.globalenv['y_R'] = y_R
		robjects.r("correl<-cor(x_R, y_R, method='spearman')")
		spearman_r = robjects.r.correl[0]
		print "Spearman correlation between "+name1+" and "+name2+" = ",spearman_r
		return spearman_r

	@staticmethod
	def spearman(l1, l2, name1='l1', name2='l2'):
		"""
		Computes Spearman's correlation between the data of list L1 and the ones of L2 using Scipy
		"""
		my_stats = stats.spearmanr(l1,l2)
		print "Spearman correlation between "+name1+" and "+name2+"; coef = ",my_stats[0],", p-value = ",my_stats[1]
		return(my_stats)
	
	@staticmethod
	def Rmann_whitney(l1, l2, name1='l1', name2='l2'):
		"""
		Computes the Mann-Whitney's U-test between the data of list L1 and the ones of L2 using R
		"""
		#setting up R object
		x_R = robjects.FloatVector(l1)
		y_R = robjects.FloatVector(l2)
		robjects.globalenv['x_R'] = x_R
		robjects.globalenv['y_R'] = y_R
		robjects.r("pvalue<-wilcox.test(x_R, y_R)[[3]]")
		wilcoxon_r = robjects.r.pvalue[0]
		print "Mann-Whitney U-test between "+name1+" and "+name2+" = ",wilcoxon_r
		return wilcoxon_r

	@staticmethod
	def mann_whitney(l1, l2, name1='l1', name2='l2'):
		"""
		Computes the Mann-Whitney's U-test between the data of list L1 and the ones of L2 using Scipy
		"""
		mann_whitney_u = stats.mannwhitneyu(l1, l2)
		print "Mann-Whitney U-test between "+name1+" and "+name2+": ",mann_whitney_u
		return mann_whitney_u
	@staticmethod	
	def Rwilcoxon(l1, l2, name1='l1', name2='l2'):
		"""
		Computes the Wilcoxon's Rank-Sum-test between the data of list L1 and the ones of L2 using R
		"""
		wilcoxon_r = stats.wilcoxon(l1,l2)
		print "Wilcoxon rank-sum-test between "+name1+" and "+name2+": ",wilcoxon_r
		return wilcoxon_r
	
	@staticmethod
	def kendalltau(l1, l2, name1='l1', name2='l2'):
		"""
		Computes Kendall's tau correlation between the data of list L1 and the ones of L2 using Scipy
		"""
		mykendall = stats.kendalltau(l1,l2)
		print "Kenndall's tau rank test between "+name1+" and "+name2+": ",mykendall
		return mykendall

	@staticmethod
	def pearson(l1, l2, name1='l1', name2='l2'):
		"""
		Computes Pearson's correlation between the data of list L1 and the ones of L2 using Scipy
		"""
		mypearson = stats.pearsonr(l1,l2)
		print "Pearson test between "+name1+" and "+name2+": ",mypearson
		return mypearson


