
# -*- coding: utf-8 -*-

# Copyright (c) 2008-2014 Inria Sophia Antipolis - Mediterranee (France).
# All rights reserved.
#
# This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
# Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
# to use this file for non-commercial research purposes only.
# This file remains at your institution and is not published, distributed, 
# or otherwise transferred or made available to other than institution employees
# and students involved in research under your supervision.
#
# NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
# PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
#
# This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
# Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
# and fitness for a particular purpose are disclaimed.
#
# You should have received a copy of the license along with SBL (see LICENSE.txt). 
# If not, see <http://sbl.inria.fr/license>
#
# Author(s)     : Frederic Cazals
#                 Tom Dreyfus
#                 Noel Malod-Dognin 
#                 Alix Lheritier
# Contact       : sbl-contact@inria.fr               


#from xml.dom import minidom
from lxml import etree
import xml.etree.ElementTree as ET

#regular expressions
import re

import copy

#system dependent 
import sys

#os depedent
import os

# R 
import rpy2.robjects as robjects

#Stats
from scipy import stats
import numpy

#Gnuplot
import Gnuplot

#PDB files
from Bio.PDB import PDBParser
from Bio.PDB import parse_pdb_header

##\sbl_add_package_main_class{PALSE, SBL::PALSE::Python_dico_vs_XML_Etree ,
##                            Manipulations between python dictionaries and XML Etrees.,
##                            Manipulations (from python dico to ETRee\, and vice versa) between python dictionaries and XML Etrees.
##                       }
class Python_dico_vs_XML_Etree:

        ## \name Internal Methods
        ## @{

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

        
        ##Recursive function that convert a dict of dict into an element tree. Should not be called directly !
        @staticmethod
        def dict_to_elem(dic):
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

        ## @}
        ## \name Dictionnary vs ETree
        ## @{
        
        ##Function that convert< a dict of dict into an element tree
        @staticmethod
        def convert_python_dictionary_to_XML_Etree(dic):
                my_forest = Python_dico_vs_XML_Etree.dict_to_elem(dic)
                if len(my_forest)==1:
                        return(etree.ElementTree(my_forest[0]))
                
        ##Function that converts an etree element tree into a dict.
        @staticmethod
        def convert_XML_Etree_to_python_dictionary(my_tree):
                return Python_dico_vs_XML_Etree.elem_to_dict(my_tree.getroot())

        ## @}

##\sbl_add_package_main_class{PALSE, SBL::PALSE::BioPDB_vs_XML_Etree , Manipulations between the PDB format from BioPython and XML Etrees.,
##                    \details Manipulations between the PDB format from BioPython and XML Etrees. The class allows loading directly a text PDB file into an ETree\, without using the PDBML format.  }
class BioPDB_vs_XML_Etree:

        ## \name Internal Methods
        ## @{

        ##Convert the header of a PDB file to an XML ETree. Should not be  called directly !
        @staticmethod
        def convert_PDB_header_to_XML_ElementTree(header):
                return Python_dico_vs_XML_Etree.dict_to_elem(header)[0]

        ##Convert a PDB atom to an XML ETree. Should not be  called directly !
        @staticmethod
        def convert_PDB_atom_to_XML_ElementTree(atom):

                e_atom = etree.Element('atom')
                
                e_atom.set('sigatm', str(atom.get_sigatm()))
                e_atom.set('siguij', str(atom.get_siguij()))
                e_atom.set('anisou', str(atom.get_anisou()))
                e_atom.set('serial_number', str(atom.get_serial_number()))
                e_atom.set('name', str(atom.get_name()))
                e_atom.set('id', str(atom.get_id()))
                e_atom.set('full_id', str(atom.get_full_id()))
                e_atom.set('coord', str(atom.get_coord()))
                e_atom.set('bfactor', str(atom.get_bfactor()))
                e_atom.set('occupancy', str(atom.get_occupancy()))
                e_atom.set('fullname', str(atom.get_fullname()))
                e_atom.set('altloc', str(atom.get_altloc()))
                e_atom.set('vector', str(atom.get_vector()))
                e_atom.set('level', str(atom.get_level()))
                e_atom.set('element', str(atom.element))

                return e_atom

        ##Convert a PDB residue to an XML ETree. Should not be  called directly !
        @staticmethod
        def convert_PDB_residue_to_XML_ElementTree(residue):

                e_residue = etree.Element('residue')
                e_residue.set('id', str(residue.get_id()))
                e_residue.set('full_id', str(residue.get_full_id()))
                e_residue.set('level', str(residue.get_level()))
                e_residue.set('resname', str(residue.get_resname()))
                e_residue.set('segid', str(residue.get_segid()))
                for atom in residue:
                        e_residue.append(BioPDB_vs_XML_Etree.convert_PDB_atom_to_XML_ElementTree(atom))

                return e_residue

        ##Convert a PDB chain to an XML ETree. Should not be  called directly !
        @staticmethod
        def convert_PDB_chain_to_XML_ElementTree(chain):

                e_chain = etree.Element('chain')
                e_chain.set('id', str(chain.get_id()))
                e_chain.set('full_id', str(chain.get_full_id()))
                e_chain.set('level', str(chain.get_level()))
                for residue in chain:
                        e_chain.append(BioPDB_vs_XML_Etree.convert_PDB_residue_to_XML_ElementTree(residue))
                        
                return e_chain

        ##Convert a PDB model to an XML ETree. Should not be  called directly !
        @staticmethod
        def convert_PDB_model_to_XML_ElementTree(model):

                e_model = etree.Element('model')
                e_model.set('id', str(model.get_id()))
                e_model.set('full_id', str(model.get_full_id()))
                e_model.set('level', str(model.get_level()))

                for chain in model:
                        e_model.append(BioPDB_vs_XML_Etree.convert_PDB_chain_to_XML_ElementTree(chain))

                return e_model

        ##Convert a PDB structure to an XML ETree. Should not be  called directly !
        @staticmethod
        def convert_PDB_structure_to_XML_ElementTree(structure):

                e_structure =  etree.Element('structure')
                e_structure.set('id', str(structure.get_id()))
                e_structure.set('full_id', str(structure.get_full_id()))
                e_structure.set('level', str(structure.get_level()))

                for model in structure:
                        e_structure.append(BioPDB_vs_XML_Etree.convert_PDB_model_to_XML_ElementTree(model))

                return e_structure

        ##Convert a PDB file to an XML ETree. Should not be  called directly !
        @staticmethod
        def convert_PDB_to_XML_Etree(filename):
                
                e_pdb = etree.Element("PDB")

                header = parse_pdb_header(filename)
                e_pdb.append(BioPDB_vs_XML_Etree.convert_PDB_header_to_XML_ElementTree(header))

                structure = PDBParser().get_structure('MOLECULE',filename)
                e_pdb.append(BioPDB_vs_XML_Etree.convert_PDB_structure_to_XML_ElementTree(structure))

                return etree.ElementTree(e_pdb)

        ## @}
        ## \name Load PDB files
        ## @{

        ##Function that load a PDB file from filename and convert the output dictionary to a XML tree of this database.
        @staticmethod
        def load_PDB_file(filename):
                return BioPDB_vs_XML_Etree.convert_PDB_to_XML_Etree(filename)

        ##Function that load all PDB files in the filelist and convert the output dictionaries to XML trees of this database.
        @staticmethod
        def load_PDB_files(filelist):
                database = PALSE_xml_DB()
                for filename in filelist:
                        database.append(BioPDB_vs_XML_Etree.load_PDB_file(filename))
                return database

        ##Function that load all PDB files in the input        directory matching the regexp.
        @staticmethod
        def load_PDB_files_from_directory(input_dir, regex = ""):
                database =  PALSE_xml_DB()
                re_filter = re.compile("")
                if regex != "":
                        re_filter = re.compile(regex)

                list_of_files = sorted(os.listdir(input_dir))
                pdb_counter = 0
                for fname in list_of_files:
                        dir_fname = input_dir+"/"+fname                        
                        splitted_name = fname.split('.')
                        ext = splitted_name[ len(splitted_name)-1 ]
                        
                        if ext=="pdb" or ext=="PDB":
                                pdb_counter+=1
                                if regex != "":
                                        rem = re_filter.search(fname)
                                        if not rem:
                                                continue
                                try:
                                        database.append(BioPDB_vs_XML_Etree.load_PDB_file(dir_fname))
                                except:
                                        database.append(BioPDB_vs_XML_Etree.load_PDB_file(dir_fname))
                                        #pdb.set_trace()
                                        print("--> XML Error: Cannot load "+fname+"\n")

                print("XML: "+str(len(database))+" / "+str(pdb_counter)+" PDB files were loaded\n")
                return database
                
        ## @}

##\sbl_add_package_main_class{PALSE, SBL::PALSE::PALSE_xml_DB ,
##                     A class to represent XML files having the same hierarchical structure.,
##
##                            This class parses a list of xml files\, returns
##                               one Element Tree (ETree) for each of them\, and
##                               stores these in a DB consistin of a list.
##                               Furthermore\, the class allows selecting
##                               specific elements common to all trees thanks to
##                               so-called XPath queries.
##         
## }
class PALSE_xml_DB:

        ## \name Constructions
        ## @{
        
        ##Default constructor.
        def __init__(self):
                self.database = []
                self.filenames = []
                self.input_dir = ""
                self.input_file_filter_str = "" # string for the regexp used to filter the input files
                self.re_attrib = re.compile("\[@(.+)\]$")

        ## @}
        ## \name Internal Methods
        ## @{

        ##Number of trees in the database.
        def __len__(self):
                return len(self.database)

        ##Add a etree to the database.
        def append(self, et):
                self.database.append(et)
                        
        ##Add the given Element tree into the database (at the last position).
        def add_XML_etree(self, my_tree, tree_name):
                self.database.append(my_tree)
                self.filenames.append(tree_name)

        ## @}
        ## \name Load Files
        ## @{
        
        def _load_from_directory_recursive(self, directory, file_name_re, recursive, filenames):

                for item in os.listdir(directory):
                        if os.path.isfile(os.path.join(directory, item)):
                                if re.search(file_name_re, item):
                                        filenames.append(os.path.join(directory, item))  
                        elif recursive and os.path.isdir(os.path.join(directory, item)):
                                self._load_from_directory_recursive(os.path.join(directory, item), file_name_re, recursive, filenames)
                
        ##Parse the input directory, possibly filter the filenames, and build one ETree for each file retained.
        def load_from_directory(self, input_dir, regex="", subdirs=False):
                self.input_dir = input_dir
                self.input_file_filter_str = regex
                re_filter = re.compile("")
                if self.input_file_filter_str != "":
                        re_filter = re.compile(self.input_file_filter_str)

                #ls_cmd = "ls %s/*.xml" % self.input_dir
                #list_of_files =  os.popen(ls_cmd).readlines()

                list_of_files = []
                self._load_from_directory_recursive(input_dir, re_filter, subdirs, list_of_files)
                list_of_files = sorted(list_of_files)

                xml_counter = 0
                for fname in list_of_files:
                        #dir_fname = list_of_files[i][:-1]
                        #fname = os.path.split(dir_fname)[1]
                        dir_fname = fname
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
                                        print("--> XML Error: Cannot load "+fname+"\n")
                                        raise

                print("XML: "+str(len(self.database))+" / "+str(xml_counter)+" files were loaded\n")
                
        ##Sorts input databases by looking for each of them its
        ##corresponding options.xml file, and sorting following the
        ##value of the described option
        def sort_databases(self, varname, type = str, options_suffix = "__options.xml"):
                options = {}
                i = 0
                for f in self.filenames:
                        basename = f[::-1].split("__", 1)[1][::-1]
                        opt_filename = basename + options_suffix
                        if not os.path.isfile(opt_filename):
                                exit("This options file does not exist : %s" % opt_filename)
                        fp = open(opt_filename)
                        for line in fp:
                                rem_opt = re.search(r"<%s>(.*)</%s>" % (varname, varname), line)
                                if rem_opt:
                                        if type(rem_opt.group(1)) in options.keys():
                                                exit("This option is not uniquely defined and the same value is found in different option files ! (%s, %s)" % (varname, rem_opt.group(1)))
                                                
                                        options[type(rem_opt.group(1))] = i
                                        break
                        fp.close()
                        i += 1

                new_database = []
                new_filenames = []
                for k in sorted(set(options.keys())):
                        new_database.append(self.database[options[k]])
                        new_filenames.append(self.filenames[options[k]])
                self.database = new_database
                self.filenames = new_filenames
                return sorted(set(options.keys()))
        
        ##Add all namespaces specific to xml files from PDB.
        def add_pdb_namespaces(self):
                self.add_namespace("PDBx", "http://pdbml.pdb.org/schema/pdbx-v40.xsd")
                
        ##Add a namespace represented by a URI and its prefix.
        def add_namespace(self, prefix, uri):
                ET._namespace_map[uri] = prefix

        ## @}
        ## \name Boost Archive Identifiers
        ## @{
                
        ##Collect the ids recursively in a tree, exploring all the subtrees
        def __collect_boost_ids_recursive__(self, tree, id_dict):
                
                if type(tree) == etree._ElementTree:
                        tree = tree.getroot()
                object_id = tree.get("object_id")
                if object_id != None:
                        if object_id not in id_dict.keys():
                                id_dict[object_id] = tree

                for element in tree.iterchildren():
                        self.__collect_boost_ids_recursive__(element, id_dict)
                
        ##In a tree, replace the boost id references for which the id exists in the dictionary
        def __duplicate_boost_id_reference_recursive__(self, tree, id_dict):
                
                if type(tree) == etree._ElementTree:
                        tree = tree.getroot()
                        
                object_id = tree.get("object_id_reference")
                if object_id != None:
                        if object_id in id_dict.keys():
                                tree.clear()
                                tree.set("object_id", object_id)
                                for element in id_dict[object_id]:
                                        tree.append(copy.deepcopy(element))
                else:
                        for element in tree.iterchildren():
                                if element != tree:
                                        self.__duplicate_boost_id_reference_recursive__(element, id_dict)

        ##If any references in a boost archive, replace them by copy of initial objects. 
        def duplicate_boost_archive_references(self):

                #Look for all object_id in each file, and make a map
                #from the object_id to the corresponding path (with
                #its id)
                for tree in self.database:
                        id_dict = {}
                        self.__collect_boost_ids_recursive__(tree, id_dict)
                        #for element in tree.iter():
                        #        self.__collect_boost_ids_recursive__(element, id_dict)

                #For each element of a tree, look if there is an
                #attribute object_id_reference: if any, duplicate the object onto the reference
                for tree in self.database:
                        self.__duplicate_boost_id_reference_recursive__(tree, id_dict)
                        #for element in tree.iter():
                        #        self.__duplicate_boost_id_reference_recursive__(element, id_dict)
                                
        ## @}
        ## \name Hierarchy of Dataset
        ## @{
        

        def __get_path_recursive__(self, tree, path, paths):

                is_existing_path = False
                last_path = paths.copy()
                for i in range(len(path) - 1):
                        last_path = last_path[path[i]].copy()
                if tree.tag not in last_path[path[-1]].keys():
                        last_path[path[-1]][tree.tag] = {}
                        path.append(tree.tag)
                        for element in tree:
                                self.__get_path_recursive__(element, path, paths)
                        path.pop()

        def __get_intersection_of_paths__(self, paths_1, paths_2):

                intersection = set(paths_1.keys()).intersection(set(paths_2.keys()))

                paths_intersection = {}
                for p in intersection:
                        paths_intersection[p] = self.__get_intersection_of_paths__(paths_1[p], paths_2[p])

                return paths_intersection        

        def __make_path_strings_as_list_recursive__(self, path, paths):

                str_paths = ""
                
                for tag in paths.keys():
                        elongated_path = "%s/%s" % (path, tag)
                        str_paths += "%s\n" % elongated_path
                        str_paths += self.__make_path_strings_as_list_recursive__(elongated_path, paths[tag])

                return str_paths
        

        def __make_path_strings_as_xml_recursive__(self, deepness, paths):

                str_paths = ""
                
                for tag in paths.keys():
                        if deepness > 0:
                                str_paths += "\n"
                        for i in range(deepness*3):
                                str_paths += " "
                        str_paths += "<%s>" % tag
                        str_sub_paths = self.__make_path_strings_as_xml_recursive__(deepness + 1, paths[tag])
                        if str_sub_paths in "":
                                str_paths += "</%s>" % tag
                        else:
                                str_paths += str_sub_paths
                                str_paths += "\n"
                                for i in range(deepness*3):
                                        str_paths += " "
                                str_paths += "</%s>" % tag

                return str_paths
        
        ##Return the different paths that are common to all XML files in the dataset as a dictionnary. Note that only paths that are identical from the root of each XML file are stored.
        def get_common_hierarchy(self):

                #Collect all the paths
                all_paths = {}
                for i in range(len(self.database)):
                        paths = {}
                        if self.database[i].getroot().tag not in paths:
                                paths[self.database[i].getroot().tag] = {}
                        for element in self.database[i].getroot():
                                self.__get_path_recursive__(element, [self.database[i].getroot().tag], paths)

                        if len(all_paths) == 0:
                                all_paths = copy.deepcopy(paths)
                        else:
                                all_paths = self.__get_intersection_of_paths__(all_paths, paths)

                return all_paths
        
        ##Return the different paths that are common to all XML files in the dataset as a list of paths. Note that only paths that are identical from the root of each XML file are stored.
        def get_common_hierarchy_as_xml(self):

                #Print them as a XML file
                return self.__make_path_strings_as_xml_recursive__(0, self.get_common_hierarchy())
        
        ##Return the different paths that are common to all XML files in the dataset as a XML file. Note that only paths that are identical from the root of each XML file are stored.
        def get_common_hierarchy_as_list(self):

                #Print them as a list
                return self.__make_path_strings_as_list_recursive__("", self.get_common_hierarchy())

                
        ## @}
        ## \name Queries
        ## @{
        
        ##Convert all registered prefixes in the query to their associated URI.
        def convert_prefix_to_uri(self, xpath_query):
                new_query = xpath_query
                for uri in ET._namespace_map:
                        new_query = re.sub("%s:" % ET._namespace_map[uri], "{%s}" % uri, new_query)
                return new_query

        ##Returns the following pair: first, a boolean that is True iff the XPath query points to the attribute of a tag; second, if first is True, it is the attribute.
        def get_attribute(self, xpath_query):
                rem_attrib = self.re_attrib.search(xpath_query)
                if rem_attrib:
                        return [True, rem_attrib.group(1)]
                else:
                        return [False, ""]
        
        ##Retrieves the list of all the elements matching the XPath query from the given root.
        def get_all_elements_from_root(self, xpath_query, root):
                L = []
                new_query = self.convert_prefix_to_uri(xpath_query)

                elements = root.iterfind(new_query)
                for element in elements:
                        L.append(element)
                if len(L) == 0:
                        raise ET.ParseError("No element found with XPath query: " + new_query)
                return L
        
        ##Retrieves the list of all the elements matching the XPath query in the given ETree.
        def get_all_elements_from_tree(self, xpath_query, my_tree):
                
                return self.get_all_elements_from_root(xpath_query, my_tree.getroot())
        
        ##Retrieves the list of all the elements matching the XPath query in each ETree, and returns them as a list of lists (one list per ETree).
        def get_all_elements_from_database(self, xpath_query):

                LL = []

                for i in range(len(self.database)):
                        LL.append(self.get_all_elements_from_tree(xpath_query, self.database[i]))
                return LL
        
        ##Is the given data_value pointed by the given Xpath query.
        def is_data_value_in_tree(self, xpath_query, my_tree, data_value, type = str):

                new_query = self.convert_prefix_to_uri(xpath_query)

                elements = my_tree.iterfind(new_query)
                for element in elements:
                        p = self.get_attribute(xpath_query)
                        if p[0]:
                                if type(element.attrib[p[1]]) == type(data_value):
                                        return True
                        elif type(element.text) == type(data_value):
                                return True
                return False
        
        ##Retrieves the list of all the data_values matching the XPath query from the given root.
        def get_all_data_values_from_root(self, xpath_query, root, type = str):

                elements = self.get_all_elements_from_root(xpath_query, root)
                L = []
                for element in elements:
                        p = self.get_attribute(xpath_query)
                        if p[0]:
                                L.append(type(element.attrib[p[1]]))
                        else:
                                L.append(type(element.text))
                return L
        
        ##Retrieves the list of all the data_values matching the XPath query in the given ETree.
        def get_all_data_values_from_tree(self, xpath_query, my_tree, type = str):

                return self.get_all_data_values_from_root(xpath_query, my_tree.getroot(), type)
        
        ##Retrieves the list of all the data_values matching the XPath query in each ETree, and        returns them as a list of lists (one list per ETree)
        def get_all_data_values_from_database(self, xpath_query, type = str):

                LL = []

                for i in range(len(self.database)):
                        LL.append(self.get_all_data_values_from_tree(xpath_query, self.database[i], type))
                return LL
        
        ##Retrieves the list of all the data_values matching the XPath query in the given list of elements.
        def get_all_data_values_from_elements(self, elements, xpath_query, type = str):
                LL = []
                for element in elements:
                        LL.append(self.get_all_data_values_from_root(xpath_query, element, type))
                return LL

        ##Retrieves the first (leftmost) data_value matching the XPath query in the given ETree.
        def get_leftmost_data_value_from_tree(self, xpath_query, my_tree, type = str):

                L = self.get_all_data_values_from_tree(xpath_query, my_tree, type)
                if len(L) > 0:
                        return L[0]
                else:
                        return None
        
        ##Retrieves list of leftmost data_values matching the XPath query over all the ETrees of the database (one leftmost data_value per ETree).
        def get_leftmost_data_values_from_database(self, xpath_query, type = str):

                L = []

                for i in range(len(self.database)):
                        L.append(self.get_leftmost_data_value_from_tree(xpath_query, self.database[i], type))
                return L

        ##Retrieves the last (rightmost) data_value matching the XPath query in the given ETree.
        def get_rightmost_data_value_from_tree(self, xpath_query, my_tree, type = str):

                L = self.get_all_data_values_from_tree(xpath_query, my_tree, type)
                if len(L) > 0:
                        return L[-1]
                else:
                        return None
        
        ##Retrieves list of rightmost data_values matching the XPath query over all the ETrees of the database (one lrightmost data_value per ETree).
        def get_rightmost_data_values_from_database(self, xpath_query, type = str):

                L = []

                for i in range(len(self.database)):
                        L.append(self.get_rightmost_data_value_from_tree(xpath_query, self.database[i], type))
                return L        
        
        ##Retrieves the filename list of all XML documents having the given data_value pointed by the given XPath query
        def get_data_source_file(self, xpath_query, data_value, type = str):

                L = []

                for i in range(len(self.database)):
                        if self.is_data_value_in_tree(xpath_query, self.database[i], data_value, type):
                                L.append( self.filenames[i] )
                return L
        
        ##Returns the list of filenames
        def get_filenames(self):
                return self.filenames

        ## @}
        ## \name Filtering Elements
        ## @{
        
        def get_all_data_values_from_database_compare_to(self, xpath_query, type, data_value, comp):
                filtered_values = []
                LL = self.get_all_data_values_from_database(xpath_query, type)
                for L in LL:
                        filtered_values.append([])
                        for l in L:
                                if comp(l, data_value):
                                        filtered_values[-1].append(l)

                return filtered_values
        
        def get_all_data_values_from_database_equal_to(self, xpath_query, type, data_value):
                def comp(x, y): return x == y
                return self.get_all_data_values_from_database_compare_to(xpath_query, type, data_value, comp)
        
        def get_all_data_values_from_database_lower_than(self, xpath_query, type, data_value):
                def comp(x, y): return x < y
                return self.get_all_data_values_from_database_compare_to(xpath_query, type, data_value, comp)
        
        def get_all_data_values_from_database_greater_than(self, xpath_query, type, data_value):
                def comp(x, y): return x > y
                return self.get_all_data_values_from_database_compare_to(xpath_query, type, data_value, comp)
        
        ## \brief Filter the input elements and create a list of filtered elements. 
        ## \details For each element in the input list, if
        ##there exists a child pointed by the xpath query having as
        ##text a number positively compared to the input data_value
        ##with the imput comparator, it is added to the filtered
        ##output. Note that the pointed data_values have to be
        ##convertible to float.
        def filter_elements_by_data_values_compare_to(self, elements, xpath_query, data_value, comp):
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

        ##Same as previous but with the equal comparator.
        def filter_elements_by_data_values_equal_to(self, elements, xpath_query, data_value):
                def comp(x, y): return x == y
                return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
        
        ##Same as previous but with the less comparator.
        def filter_elements_by_data_values_lower_than(self, elements, xpath_query, data_value):
                def comp(x, y): return x < y
                return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
        
        ##Same as previous but with the less or equal comparator.
        def filter_elements_by_data_values_leq_than(self, elements, xpath_query, data_value):
                def comp(x, y): return x <= y
                return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)

        ##Same as previous but with the more comparator.
        def filter_elements_by_data_values_greater_than(self, elements, xpath_query, data_value):
                def comp(x, y): return x > y
                return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)
                
        ##Same as previous but with the more or equal comparator.
        def filter_elements_by_data_values_geq_than(self, elements, xpath_query, data_value):
                def comp(x, y): return x >= y
                return self.filter_elements_by_data_values_compare_to(elements, xpath_query, data_value, comp)

        ## @}


##\sbl_add_package_main_class{PALSE, SBL::PALSE::PALSE_DS_manipulator  ,
##                     A class providing functions to manipulate python Data Structures in general\, and lists of strings / native python data types in particular.,
##                     A class providing functions to manipulate (casts and  operations on lists) python Data Structures in general\, and lists of strings / native python data types in particular.
##                       }
class PALSE_DS_manipulator:

        ## \name List Manipulations
        ## @{

        ##Return the transpose of a list of lists. The lists have to share the same length.        
        @staticmethod
        def transpose_listoflists(ll):
                if len(ll) == 0:
                        return ll;

                size = len(ll[0])
                for i in range(len(ll)):
                        if size != len(ll[i]):
                                print("List of lists is not a matrix !")
                                exit(1)
                                
                ll_t = []
                for i in range(len(ll[0])):
                        ll_t.append([])
                        for j in range(len(ll)):
                                ll_t[-1].append(ll[j][i])
                return ll_t
        
        
        ##Converts a list of lists to a unique list containing all the elements.
        @staticmethod
        def convert_listoflists_to_list(ll):
                l = []
                for i in range(len(ll)):
                        for j in range(len(ll[i])):
                                l.append( ll[i][j] )
                return l
                
        ##Writes the contents of the given two lists into a .csv file.
        @staticmethod
        def print_two_lists(l1, l2, name1, name2, filename):
                my_file = open(filename, "w")
                my_file.write("\""+name1+"\",\""+name2+"\"\n")
                for i in range(len(l1)):
                        my_file.write('%.20f,%.20f\n' % ( l1[i], l2[i] ) )
                my_file.close()

        ## @}
        ## \name Dictionnary Manipulations
        ## @{

        ##Builds a dictionnary, using Key_list's elements as key, and data_list's element as data.
        @staticmethod
        def make_dictionnary(key_list, data_list):
                dic={}
                if len(key_list)!=len(data_list):
                        return dic
                for i in range(len(key_list)):
                        dic[ key_list[i] ] = data_list[i]
                return dic
        
        ##Creates a dictionnary from the pairs <key,data> in dic such that key is in allowed_keys.
        @staticmethod
        def filter_dictionnary_by_keyvalues(dic, allowed_keys):
                filtered_dic={}
                for akey in allowed_keys:
                        if akey in dic:
                                filtered_dic[akey] = dic[akey]
                return filtered_dic
        
        ##Creates a dictionnary from the pairs <key,data> in dic such that key satisfies the regular expression regexp_str.
        @staticmethod
        def filter_dictionnary_by_keyregexp(dic, regexp_str):
                filtered_dic={}
                regexp_filter = re.compile(regexp_str)
                for key,val in dic.iteritems():
                        if regexp_filter.match(key):
                                filtered_dic[key] = val
                return filtered_dic
        
        ##Creates a dictionnary from the pairs <key,data> in dic such that data is in allowed_data.
        @staticmethod
        def filter_dictionnary_by_datavalues(dic, allowed_data):
                filtered_dic={}
                for key,data in dic.iteritems():
                        if data in allowed_data:
                                filtered_dic[key] = data
                return filtered_dic
        
        ##Creates a dictionnary from the pairs <key,data> in dic such that data is less than UB.
        @staticmethod
        def filter_dictionnary_by_data_less(dic, UB):
                filtered_dic={}
                for key,data in dic.iteritems():
                        if data < UB:
                                filtered_dic[key] = data
                return filtered_dic
        
        ##Creates a dictionnary from the pairs <key,data> in dic such that data is greater or equal to LB.
        @staticmethod
        def filter_dictionnary_by_data_geq(dic, LB):
                filtered_dic={}
                for key,data in dic.iteritems():
                        if data >= LB:
                                filtered_dic[key] = data
                return filtered_dic
                
        ## @}
        ## \name CSV vs XML Manipulations
        ## @{

        ##Converts a .csv file into a .xml file.
        @staticmethod
        def convert_csvfile_to_xmlfile(csvfilename, xmlfilename):
                try:
                        incsv  = open(csvfilename, "r")
                except IOError:
                        print("Fatal error, as I Could not open ",csvfilename)
                try:
                        outxml = open(xmlfilename, "w")
                except IOError:
                        print("Fatal error, as I Could not open ",xmlfilename)
                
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
                
        ## @}
        

##\sbl_add_package_main_class{PALSE,  SBL::PALSE::PALSE_statistic_handle ,
##                     A class providing elementary statistics and plotting facilities.,
##                     All its functions are static members\, and resort to low level operations borrowed to R and scientific python.
##                       }                
class PALSE_statistic_handle:

        ## \name 2D Plots
        ## @{

        ## \brief Plots the data of list L1 against the ones of L2 using gnuplot.
        ## \details The arguments are in order: the list of x row
        ## data; the list of y row data (a list of list), the output
        ## file name, the main title of the graph, the x axis name,
        ## the y axis name, a title for each y row data, a drawing
        ## method for each y row data.
        @staticmethod
        def gnuplot2d(lx, ly, ofilename, _title = '', namex='x', namey='y', lytitles = [], lywith = []):                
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

        ## Plots the histogram of data in l using R.
        @staticmethod
        def Rhist2d(l, ofilename, name1='l', fontsize = 16, breaks = 0):
                #setting up R object
                rcommand1 = "postscript(\""+ofilename+"\")"
                robjects.r(rcommand1)
                robjects.r("par(ps=%d)" % fontsize)
                x_R = robjects.FloatVector(l)
                robjects.globalenv[name1] = x_R
                if breaks > 0:
                        string_plot = "hist(%s, ylab=\"Counts\", breaks=%s)" % (name1, breaks)
                else:
                        string_plot = "hist("+name1+", ylab=\"Counts\")"
                robjects.r(string_plot)
                robjects.r("dev.off()")

        ##Plots the data of list L1 against the ones of L2 using R.
        @staticmethod
        def Rplot2d(l1, l2, ofilename, name1='l1', name2='l2', fontsize = 16):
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
                
        ## @}
        ## \name Basic Statistics
        ## @{

        ##Computes the median using  SciPy. The second argument allows to compute the median of each list instead of the whole.
        @staticmethod
        def median(l, is_list_of_list = False):
                if is_list_of_list:
                        my_median = numpy.median(l, 1)
                else:
                        my_median = numpy.median(l)

                print("Median of input list: " + str(my_median))
                return(my_median)

                
        ## @}
        ## \name Advanced Statistics
        ## @{

        ##Computes Spearman's correlation between the data of list L1 and the ones of L2 using R.
        @staticmethod
        def Rspearman(l1, l2, name1='l1', name2='l2'):
                #setting up R object
                x_R = robjects.FloatVector(l1)
                y_R = robjects.FloatVector(l2)
                robjects.globalenv['x_R'] = x_R
                robjects.globalenv['y_R'] = y_R
                robjects.r("correl<-cor(x_R, y_R, method='spearman')")
                spearman_r = robjects.r.correl[0]
                print("Spearman correlation between "+name1+" and "+name2+" = ",spearman_r)
                return spearman_r

        ##Computes Spearman's correlation between the data of list L1 and the ones of L2 using Scipy.
        @staticmethod
        def spearman(l1, l2, name1='l1', name2='l2'):
                my_stats = stats.spearmanr(l1,l2)
                print("Spearman correlation between "+name1+" and "+name2+"; coef = ",my_stats[0],", p-value = ",my_stats[1])
                return(my_stats)
        
        ##Computes the Mann-Whitney's U-test between the data of list L1 and the ones of L2 using R.
        @staticmethod
        def Rmann_whitney(l1, l2, name1='l1', name2='l2'):
                #setting up R object
                x_R = robjects.FloatVector(l1)
                y_R = robjects.FloatVector(l2)
                robjects.globalenv['x_R'] = x_R
                robjects.globalenv['y_R'] = y_R
                robjects.r("pvalue<-wilcox.test(x_R, y_R)[[3]]")
                wilcoxon_r = robjects.r.pvalue[0]
                print("Mann-Whitney U-test between "+name1+" and "+name2+" = ",wilcoxon_r)
                return wilcoxon_r
        
        ##Computes the Mann-Whitney's U-test between the data of list L1 and the ones of L2 using Scipy.
        @staticmethod
        def mann_whitney(l1, l2, name1='l1', name2='l2'):
                mann_whitney_u = stats.mannwhitneyu(l1, l2)
                print("Mann-Whitney U-test between "+name1+" and "+name2+": ",mann_whitney_u)
                return mann_whitney_u

        ##Computes the Wilcoxon's Rank-Sum-test between the data of list L1 and the ones of L2 using R.
        @staticmethod        
        def Rwilcoxon(l1, l2, name1='l1', name2='l2'):
                wilcoxon_r = stats.wilcoxon(l1,l2)
                print("Wilcoxon rank-sum-test between "+name1+" and "+name2+": ",wilcoxon_r)
                return wilcoxon_r
        
        ##Computes Kendall's tau correlation between the data of list L1 and the ones of L2 using Scipy.
        @staticmethod
        def kendalltau(l1, l2, name1='l1', name2='l2'):
                mykendall = stats.kendalltau(l1,l2)
                print("Kenndall's tau rank test between "+name1+" and "+name2+": ",mykendall)
                return mykendall

        ##Computes Pearson's correlation between the data of list L1 and the ones of L2 using Scipy.
        @staticmethod
        def pearson(l1, l2, name1='l1', name2='l2'):
                mypearson = stats.pearsonr(l1,l2)
                print("Pearson test between "+name1+" and "+name2+": ",mypearson)
                return mypearson

        ## @}


