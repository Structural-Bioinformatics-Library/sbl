# Todo list
# -> conversion from .csv to xml
# -> parsing boost-serialized std::map 
#
#
# XFC
# -- changed PALSE_xml_handle -> PALSE_xml_DB to improve readability / coherence with paper




# xml parser
#from xml.dom import minidom

from lxml import etree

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
	
	
	def get_leftmost_value_from_tree(self, xpath_query, my_tree):
		"""
		Retrieves the first (leftmost) value matching the XPath query in the given ETree
		"""
		root=my_tree.getroot()
		value_list=[]
		for node in root.iterfind(xpath_query):
			value_list.append(node.text)
		#if len(value_list)<1:
		#	print "Query not satisfied\n"
		#	exit()
		return value_list[0]
	
	def get_leftmost_values_from_database(self, xpath_query):
		"""
		Retrieves list of leftmost values matching the XPath query over all the ETrees of the database
		(one leftmost value per ETree)
		"""
		L=[]
		for i in range(len(self.database)):
			try:
				value = self.get_leftmost_value_from_tree(xpath_query, self.database[i])
				L.append(value)
			
			except:
				print "Cannot find: "+xpath_query+" in XML "+str(i)
				exit(1)
		return(L)
	
	def get_all_values_from_tree(self, xpath_query, my_tree):
		"""
		Retrieves the list of all the values matching the XPath query in the given ETree
		"""
		root=my_tree.getroot()
		value_list=[]
		for node in root.iterfind(xpath_query):
			value_list.append(node.text)
		return value_list
	
	def is_value_in_tree(self, xpath_query, my_tree, value):
		"""
		Is the given value pointed by the given Xpath query
		"""
		root=my_tree.getroot()
		for node in root.iterfind(xpath_query):
			if node.text == str(value):
				return True
		return False
	
	def get_data_source_file(self, xpath_query, value):
		"""
		Retrieves the filename list of all XML document having the given value pointed by the given XPath query
		"""
		L=[]
		for i in range(len(self.database)):
			if self.is_value_in_tree(xpath_query, self.database[i], value):
				L.append( self.filenames[i] )
		return(L)
	
	def get_all_values_from_database(self, xpath_query):
		"""
		Retrieves the list of all the values matching the XPath query in each ETree, and
		returns them as a list of lists (one list per ETree)
		"""
		L=[]
		for i in range(len(self.database)):
			try:
				sublist = self.get_all_values_from_tree(xpath_query, self.database[i])
				L.append(sublist)
			except:
				print "Cannot find: "+node_path_spec[i]+" in XML "+str(i)
				exit(1)
		return(L)
	
	def get_leftmost_serialized_list_from_tree(self, xpath_query, my_tree):
		"""
		Retrieves the first (leftmost) boost serialized vector/list matching the XPath query in the given ETree
		"""
		root=my_tree.getroot()
		value_list=[]
		for node in root.iterfind(xpath_query):
			if node.tag=="item":
				value_list.append(node.text)
		return value_list
	
	def elem_to_dict(self, node):
		"""
		Recursive function that converts an etree node tree into a dict.
		Should not be called directly !
		"""
		d = {}
		key = node.tag
		if node.text.strip()!='':
			d[key] = node.text.strip()
			return d
		value = {}
		for e in node.iterchildren():
			value = dict(value.items() + self.elem_to_dict(e).items())
		d[key] = value
		return d
	
	def dict_to_elem(self, dic):
		"""
		Recursive function that convert a dict of dict into an element tree
		Should not be called directly !
		"""
		node_list=[]
		for key,val in dic.iteritems():
			my_elem = etree.Element(key)
			if type(val)!=type({}):
				my_elem.text = str(val)
			else:
				elist = self.dict_to_elem(val)
				for e in elist:
					my_elem.append(e)
			node_list.append(my_elem)
		return node_list
	
	def convert_dict_to_XML_Etree(self, dic):
		"""
		Function that convert a dict of dict into an element tree
		"""
		my_forest = self.dict_to_elem(dic)
		if len(my_forest)==1:
			print "rooted tree\n"
			return(etree.ElementTree(my_forest[0]))
	
	
	def convert_XML_Etree_to_dict(self, my_tree):
		"""
		Function that converts an etree node tree into a dict.
		"""
		return self.elem_to_dict(my_tree.getroot())
	


class PALSE_data_handle:
	"""
	This class handles many list-related tasks
	"""
	
	def convert_txtlist_to_floatlist(self, l):
		"""
		Converts a list of strings into a list of float values
		"""
		float_l = []
		for i in range(len(l)):
			float_l.append( float(l[i]) )
		return float_l
	
	def convert_txtlist_to_intlist(self, l):
		"""
		Converts a list of strings into a list of integer values
		"""
		int_l = []
		for i in range(len(l)):
			int_l.append( int(l[i]) )
		return int_l
	
	def convert_txt_listoflists_to_int_listoflists(self,ll):
		"""
		Returns a list of lists of integers
		"""
		int_ll = []
		for l in ll:
			int_ll.append( self.convert_txtlist_to_intlist(l) )
		return int_ll	
	
	def print_two_lists(self, l1, l2, name1, name2, filename):
		"""
		writes the contents of the given two lists into a .csv file
		"""
		my_file = open(filename, "w")
		my_file.write("\""+name1+"\",\""+name2+"\"\n")
		for i in range(len(l1)):
			my_file.write('%.20f,%.20f\n' % ( l1[i], l2[i] ) )
		my_file.close()
	
	def make_dictionnary(self, key_list, data_list):
		"""
		Builds a dictionnary, using Key_list's elements as key, and data_list's element as data
		"""
		dic={}
		if len(key_list)!=len(data_list):
			return dic
		for i in range(len(key_list)):
			dic[ key_list[i] ] = data_list[i]
		return dic
	
	def filter_dictionnary_by_keyvalues(self, dic, allowed_keys):
		"""
		Creates a dictionnary from the pairs <key,data> in dic such that key is in allowed_keys
		"""
		filtered_dic={}
		for akey in allowed_keys:
			if akey in dic:
				filtered_dic[akey] = dic[akey]
		return filtered_dic
	
	def filter_dictionnary_by_keyregexp(self, dic, regexp_str):
		"""
		Creates a dictionnary from the pairs <key,data> in dic such that key satisfies the regular expression regexp_str
		"""
		filtered_dic={}
		regexp_filter = re.compile(regexp_str)
		for key,val in dic.iteritems():
			if regexp_filter.match(key):
				filtered_dic[key] = val
		return filtered_dic
	
	def filter_dictionnary_by_datavalues(self, dic, allowed_data):
		"""
		Creates a dictionnary from the pairs <key,data> in dic such that data is in allowed_data
		"""
		filtered_dic={}
		for key,data in dic.iteritems():
			if data in allowed_data:
				filtered_dic[key] = data
		return filtered_dic
	
	def filter_dictionnary_by_data_less(self, dic, UB):
		"""
		Creates a dictionnary from the pairs <key,data> in dic such that data is less than UB
		"""
		filtered_dic={}
		for key,data in dic.iteritems():
			if data < UB:
				filtered_dic[key] = data
		return filtered_dic
	
	def filter_dictionnary_by_data_geq(self, dic, LB):
		"""
		Creates a dictionnary from the pairs <key,data> in dic such that data is greater or equal to LB
		"""
		filtered_dic={}
		for key,data in dic.iteritems():
			if data >= LB:
				filtered_dic[key] = data
		return filtered_dic
	
	def convert_csvfile_to_xmlfile(self, csvfilename, xmlfilename):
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
	

# class PALSE_data_handle
#i################################################################################		

class PALSE_statistic_handle:
	"""
	This class plots / computes statistics from two lists of scores.
	The functionalities offered are borrowed from R, and scientific python
	"""
	
	def Rplot2d(self, l1, l2, filename, name1='l1', name2='l2'):
		"""
		Plots the data of list L1 against the ones of L2 using R
		"""
		#setting up R object
		rcommand1 = "postscript(\""+filename+"\")"
		robjects.r(rcommand1)
		x_R = robjects.FloatVector(l1)
		y_R = robjects.FloatVector(l2)
		robjects.globalenv[name1] = x_R
		robjects.globalenv[name2] = y_R
		string_plot = "plot("+name1+","+name2+", pch=4)"
		robjects.r(string_plot)
		robjects.r("dev.off()")
	
	def Rspearman(self, l1, l2, name1='l1', name2='l2'):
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
	
	def spearman(self, l1, l2, name1='l1', name2='l2'):
		"""
		Computes Spearman's correlation between the data of list L1 and the ones of L2 using Scipy
		"""
		my_stats = stats.spearmanr(l1,l2)
		print "Spearman correlation between "+name1+" and "+name2+"; coef = ",my_stats[0],", p-value = ",my_stats[1]
		return(my_stats)
	
	
	def Rmann_whitney(self, l1, l2, name1='l1', name2='l2'):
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
	
	def mann_whitney(self, l1, l2, name1='l1', name2='l2'):
		"""
		Computes the Mann-Whitney's U-test between the data of list L1 and the ones of L2 using Scipy
		"""
		mann_whitney_u = stats.mannwhitneyu(l1, l2)
		print "Mann-Whitney U-test between "+name1+" and "+name2+": ",mann_whitney_u
		return mann_whitney_u
		
	def Rwilcoxon(self, l1, l2, name1='l1', name2='l2'):
		"""
		Computes the Wilcoxon's Rank-Sum-test between the data of list L1 and the ones of L2 using R
		"""
		wilcoxon_r = stats.wilcoxon(l1,l2)
		print "Wilcoxon rank-sum-test between "+name1+" and "+name2+": ",wilcoxon_r
		return wilcoxon_r
	
	def kendalltau(self, l1, l2, name1='l1', name2='l2'):
		"""
		Computes Kendall's tau correlation between the data of list L1 and the ones of L2 using Scipy
		"""
		mykendall = stats.kendalltau(l1,l2)
		print "Kenndall's tau rank test between "+name1+" and "+name2+": ",mykendall
		return mykendall
	
	def pearson(self, l1, l2, name1='l1', name2='l2'):
		"""
		Computes Pearson's correlation between the data of list L1 and the ones of L2 using Scipy
		"""
		mypearson = stats.pearsonr(l1,l2)
		print "Pearson test between "+name1+" and "+name2+": ",mypearson
		return mypearson


