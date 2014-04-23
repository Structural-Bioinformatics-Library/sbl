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

#PALSE
from PALSE import PALSE_xml_DB
from PALSE import Python_dico_vs_XML_Etree

#PDB files
from Bio.PDB import PDBParser
from Bio.PDB import parse_pdb_header

#etree
from lxml import etree

#regular expressions
import re

#os depedent
import os

##\addPackageComponent{PALSE, BioPDB_vs_XML_Etree, BioPALSE.py, 
##                    A class performing manipulations between the PDB format from BioPython and XML Etrees.,
##
##                    A class performing manipulations between the PDB format from BioPython and XML Etrees. The class allows loading
## directly a text PDB file into an ETree, without using the PDBML format.
##                       }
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

        ##Function that load all PDB files in the input	directory matching the regexp.
	@staticmethod
	def load_PDB_files_from_directory(input_dir, regex = ""):
		database =  PALSE_xml_DB()
		re_filter = re.compile("")
		if regex != "":
			re_filter = re.compile(regex)

		list_of_files = os.listdir(input_dir)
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
					print "--> XML Error: Cannot load "+fname+"\n"

		print "XML: "+str(len(database))+" / "+str(pdb_counter)+" PDB files were loaded\n"
		return database
		
        ## @}
