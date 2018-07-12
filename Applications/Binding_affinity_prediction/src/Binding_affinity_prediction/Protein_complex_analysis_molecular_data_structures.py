## Contains the data structures for the analysis of molecules Tese
## classes were designed to collect and/or store data from the SBL
## output
from __future__ import division

import sys
import os
import math
import glob
from xml.etree.ElementTree import ParseError
from SBL import Binding_affinity_utils as ba_utils


## \sbl_add_package_internal_class{Binding_affinity_prediction, 
## \class SBL::Protein_complex_analysis_molecular_data_structures::Atom_data
## \brief The properties of an atom as given by vorshell + vorlume.
## } 
class Atom_data(object):

    FOUR_THIRD_PI = 4 * math.pi  / 3 
    def __init__(self, pid=None, res=None,
                 asn=None, so=None, vol=None, pack=None, rad=None,
                 solv=None, bfact=None, sasa=None, isb=None, iai=None,
                 ser=1.4):
        self._pdb_id = pid
        self._residue = res
        self._atom_serial_number = asn
        
        self._shelling_order = so
        self._volume = vol
        self._packing = pack
        self._radius = rad
        self._solvation = solv
        self._b_factor = bfact
        self._sasa = sasa
        self._is_buried = isb
        self._is_at_interface = iai
        self._sas_expansion_radius = ser
        
        # we compute the packing ourselves
        self._compute_packing()

    def _compute_packing(self):
        assert(self._volume is not None and self._radius is not None)
        self._packing = self._volume / (Atom_data.FOUR_THIRD_PI * 
                        (self._radius + self._sas_expansion_radius) ** 3)
    
    # Identification properties
    @property
    def pdb_id(self):
        return self._pdb_id

    @property
    def residue(self):
        return self._residue

    @property
    def atom_serial_number(self):
        return self._atom_serial_number

    # Geometric / physico-chemical properties
    @property
    def shelling_order(self):
        return self._shelling_order

    @shelling_order.setter
    def shelling_order(self, value):
        self._shelling_order = value

    @property
    def volume(self):
        return self._volume

    @volume.setter
    def volume(self, volume):
        self._residue._notify_atom_quantitative_change(self._residue.volume, self._volume, volume)
        self._volume = volume

    @property
    def packing(self):
        return self._packing

    @property
    def radius(self):
        return self._radius

    @property
    def solvation(self):
        return self._solvation

    @property
    def b_factor(self):
        return self._b_factor

    @property
    def sasa(self):
        return self._sasa

    @sasa.setter
    def sasa(self, sasa):
        self._residue._notify_atom_quantitative_change(self._residue.sasa, self._sasa, sasa)
        self._sasa = sasa

    @property
    def is_buried(self):
        return self._is_buried

    @is_buried.setter
    def is_buried(self, is_buried):
        self._residue._notify_atom_is_buried_change()
        self._is_buried = is_buried

    @property
    def is_at_interface(self):
        return self._is_at_interface

    @is_at_interface.setter
    def is_at_interface(self, is_at_interface):
        self._is_at_interface = is_at_interface 
        self._residue._notify_atom_is_at_interface_change()

    @property
    def sas_expansion_radius(self):
        return self._sas_expansion_radius


    def __str__(self):
        ret = ["Atom_data:"]
        ret.append("  pdb_id: %s" %                self._pdb_id)
        ret.append("  residue: %s %s " %           (self._residue.chain_id, self.residue.residue_sequence_number))
        ret.append("  atom_serial_number: %s" %    self._atom_serial_number)
        ret.append("  shelling_order: %s" %        self._shelling_order)
        ret.append("  volume: %s" %                self._volume)
        ret.append("  packing: %s" %               self._packing)
        ret.append("  radius: %s" %                self._radius)
        ret.append("  solvation: %s" %             self._solvation)
        ret.append("  b_factor: %s" %              self._b_factor)
        ret.append("  sasa: %s" %                  self._sasa)
        ret.append("  is_buried: %s" %             self._is_buried)
        ret.append("  is_at_interface: %s" %       self._is_at_interface)
        ret.append("  sas_expansion_radius: %s" %  self._sas_expansion_radius)
        ret.append("\n")
        return "\n" .join(ret)


## \sbl_add_package_internal_class{Binding_affinity_prediction, 
## \class SBL::Protein_complex_analysis_molecular_data_structures::Residue_contact_data
## \brief The properties of a residue as given by vorshell + vorlume.
## \details Updates are necessary every time an atom belonging to a residue is treated.
## } 
class Residue_contact_data(object):
    def __init__(self, pid=None, res1=None, res2=None, area=None,
                 ci=None):
        self._pdb_id = pid
        self._residue1 = res1
        self._residue2 = res2
        self._area = area
        self._contact_type = None
        self._crosses_interface = ci
        
        assert((self._residue1 is not None) and (self._residue2 is not None))
        self._contact_type = tuple(sorted([self._residue1.residue_type,
                                           self._residue2.residue_type]))

    def update_area(self, area):
        self._area += area

    def update_crosses_interface(self, ci):
        if self._crosses_interface is None:
            self._crosses_interface = ci
        else:
            self._crosses_interface = self._crosses_interface or ci
        
        # DEBUG
        # if ci:
            # if not (self._residue1.is_at_interface or self._residue2.is_at_interface):
            #     print(self._residue1)
            #     print(self._residue2)
            #     print("##############")
            #     for ak in self._residue1.atoms:
            #         print("%s: %s" % (self._residue1.atoms[ak].atom_serial_number, self._residue1.atoms[ak].is_at_interface))
            #     print("--------------")
            #     for ak in self._residue2.atoms:
            #         print("%s: %s" % (self._residue2.atoms[ak].atom_serial_number, self._residue2.atoms[ak].is_at_interface))
            #     print("##############")
            # assert(self._residue1.is_at_interface or self._residue2.is_at_interface)

    @property
    def pdb_id(self):
        return self._pdb_id

    @property
    def residue1(self):
        return self._residue1

    @property
    def residue2(self):
        return self._residue2

    @property
    def area(self):
        return self._area

    @property
    def contact_type(self):
        return self._contact_type

    @property
    def crosses_interface(self):
        return self._crosses_interface


    def __str__(self):
        ret = ["Interface_residue_contact_data"]
        ret.append("  pdb_id: %s" %                        self._pdb_id)
        ret.append("  residue1: %s" %                      self._residue1)
        ret.append("  residue2: %s" %                      self._residue2)
        ret.append("  area: %s" %                          self._area)
        ret.append("  contact_type: %s - %s" %             self._contact_type)
        ret.append("  crosses_interface: %s" %             self._crosses_interface)
        ret.append("\n")
        return "\n".join(ret)


## \sbl_add_package_internal_class{Binding_affinity_prediction, 
## \class SBL::Protein_complex_analysis_molecular_data_structures::Atomic_contact_data
## \brief Information about contacts between atoms.
## }
class Atomic_contact_data(object):
    def __init__(self, pid=None, atm1=None, atm2=None, area=None,
                 ci=None):
        self._pdb_id = pid
        self._atom1 = atm1
        self._atom2 = atm2
        self._area = area
        self._crosses_interface = ci

    @property
    def pdb_id(self):
        return self._pdb_id

    @property
    def atom1(self):
        return self._atom1

    @property
    def atom2(self):
        return self._atom2

    @property
    def area(self):
        return self._area

    @property
    def crosses_interface(self):
        return self._crosses_interface

    def __str__(self):
        ret = ["Interface_atomic_contact_data"]
        ret.append("  pdb_id: %s" %                        self._pdb_id)
        ret.append("  atom1: %s" %                         self._atom1)
        ret.append("  atom2: %s" %                         self._atom2)
        ret.append("  area: %s" %                          self._area)
        ret.append("  crosses_interface: %s" %             self._crosses_interface)
        ret.append("\n")
        return "\n".join(ret)


## \sbl_add_package_internal_class{Binding_affinity_prediction, 
## \class SBL::Protein_complex_analysis_molecular_data_structures::Residue_data
## \brief The properties of a residue as given by vorshell + vorlume.
## }
class Residue_data(object):

    polar_residue_names = set(["CYS", "HIS", "ASN", "GLN", "SER", "THR", "TYR", "TRP"])
    charged_residue_names = set(["ASP", "GLU", "LYS", "ARG"])
    all_residue_names = set(["CYS", "MET", "ASP", "GLN", "VAL", "LYS", "ASN", "PRO", 
                             "THR", "PHE", "ALA", "HIS", "GLY", "ILE", "LEU", "ARG", 
                             "TRP", "GLU", "TYR", "SER"])
    residue_types = set(["non-polar", "polar", "charged"])

    def __init__(self, pid=None, cid=None, rsn=None, ic=None, rn=None,
                 vol=None, sasa=None, isb=None, iai=None, at=None):
        self._pdb_id = pid
        self._chain_id = cid
        self._residue_sequence_number = rsn
        self._insertion_code = ic
        self._residue_name = rn
        
        self._volume = vol
        self._sasa = sasa
        self._is_buried = isb
        self._is_at_interface = iai
        if at is None:
            self._atoms = dict()
        else:
            self._atoms = at
        
        self._set_residue_type()

    def _set_residue_type(self):
        assert(self._residue_name in Residue_data.all_residue_names)
        if self._residue_name in Residue_data.polar_residue_names:
            self._residue_type = "polar"
        elif self._residue_name in Residue_data.charged_residue_names:
            self._residue_type = "charged"
        else:
            self._residue_type = "non-polar"

    # Identification properties
    @property
    def pdb_id(self):
        return self._pdb_id

    @property
    def chain_id(self):
        return self._chain_id

    @property
    def residue_sequence_number(self):
        return self._residue_sequence_number

    @property
    def insertion_code(self):
        return self._insertion_code

    @property
    def residue_name(self):
        return self._residue_name

    # Geometric / physico-chemical properties
    @property
    def volume(self):
        return self._volume

    @property
    def residue_type(self):
        return self._residue_type

    @property
    def sasa(self):
        return self._sasa

    @property
    def is_buried(self):
        return self._is_buried

    @property
    def is_at_interface(self):
        return self._is_at_interface

    @property
    def atoms(self):
        return self._atoms

    def add_atom(self, atom):
        assert(atom.pdb_id == self._pdb_id)
        assert(atom.residue == self)
        
        atom_key = (atom.pdb_id, atom.atom_serial_number)
        self._atoms[atom_key] = atom
        
        if atom.volume is not None:
            if self._volume is None:
                self._volume = 0
            self._volume += atom.volume
        
        if atom.sasa is not None:
            if self._sasa is None:
                self._sasa = 0
            self._sasa += atom.sasa
        
        if atom.is_buried is not None:
            if self._is_buried is None:
                self._is_buried = atom.is_buried
            else:
                self._is_buried = self._is_buried and atom.is_buried
        
        if atom.is_at_interface is not None:
            if self._is_at_interface is None:
                self._is_at_interface = atom.is_at_interface
            else:
                self._is_at_interface = self._is_at_interface or atom.is_at_interface

    # If the data of an atom changes, either we set the residue's
    # data, or we update it with the new value.
    # If the new value is None, the residue's data is also set to
    # None because None means unitialized, not 0
    def _notify_atom_quantitative_change(self, m_sum, old_value, new_value):
        if m_sum is None:
            m_sum = new_value
        else:
            if new_value is not None:
                m_sum += new_value
                if old_value is not None:
                    m_sum -= old_value
            else:
                m_sum = None

    # if an atom's buried status changed, we have to recompute the
    # residue's status from all its atoms
    def _notify_atom_is_buried_change(self):
        is_buried = True
        for atom_key in self._atoms:
            atom = self._atoms[atom_key]
            assert(atom.is_buried is not None)
            is_buried = is_buried and atom.is_buried
        self._is_buried = is_buried

    # if an atom's at_interface status changed, we have to recompute
    # the residue's status from all its atoms
    def _notify_atom_is_at_interface_change(self):
        is_at_interface = False
        for atom_key in self._atoms:
            atom = self._atoms[atom_key]
            assert(atom.is_at_interface is not None)
            # if atom.is_at_interface is None:
            #     self._is_at_interface = None
            #     return
            is_at_interface = is_at_interface or atom.is_at_interface
        self._is_at_interface = is_at_interface
        

    def __str__(self):
        ret = ["Residue_data:"]
        ret.append("  pdb_id: %s" %                  self._pdb_id)
        ret.append("  chain_id: %s" %                self._chain_id)
        ret.append("  residue_sequence_number: %s" % self._residue_sequence_number)
        ret.append("  residue_name: %s " %           self._residue_name)
        ret.append("  residue_type: %s " %           self._residue_type)
        ret.append("  volume: %s" %                  self._volume)
        ret.append("  sasa: %s" %                    self._sasa)
        ret.append("  is_buried: %s" %               self._is_buried)
        ret.append("  is_at_interface: %s" %         self._is_at_interface)
        atoms_str = ", ".join([str(x[1]) for x in self._atoms])
        ret.append("  atoms: %s" %                   atoms_str)
        ret.append("\n")
        return "\n" .join(ret)


## \sbl_add_package_internal_class{Binding_affinity_prediction, 
## \class SBL::Protein_complex_analysis_molecular_data_structures::Chain_data
## \brief Essentially a collection of Residue_data
## } 
class Chain_data(object):
    def __init__(self, pid=None, cid=None, res=None):
        self._pdb_id = pid
        self._chain_id = cid
        if res is None:
            self._residues = dict()
        else:
            self._residues = res

    @property
    def pdb_id(self):
        return self._pdb_id

    @property
    def chain_id(self):
        return self._chain_id

    @property
    def residues(self):
        return self._residues

    def add_residue(self, residue):
        assert(self._pdb_id == residue.pdb_id)
        assert(self._chain_id == residue.chain_id)
        residue_key = (residue.pdb_id, residue.chain_id, residue.residue_sequence_number, residue.insertion_code)
        self._residues[residue_key] = residue

    def __str__(self):
        ret = ["Chain_data:"]
        ret.append("  pdb_id: %s" %   self._pdb_id)
        ret.append("  chain_id: %s" % self._chain_id)
        residues_str = ", ".join([str(x[2]) for x in self._residues])
        ret.append("  residues: %s" % residues_str)
        ret.append("\n")
        return "\n" .join(ret)


## \sbl_add_package_internal_class{Binding_affinity_prediction, 
## \class SBL::Protein_complex_analysis_molecular_data_structures::File_data
## \brief Essentially a collection of Chain_data
## } 
class File_data(object):
    def __init__(self, pid=None, ch=None):
        self._pdb_id = pid
        self.atom_contacts = {}
        self.residue_contacts = {}
        if ch is None:            
            self._chains = dict()
        else:
            self._chains = ch

    @property
    def pdb_id(self):
        return self._pdb_id

    @property
    def chains(self):
        return self._chains

    def add_chain(self, chain):
        assert(chain.pdb_id == self._pdb_id)
        chain_key = (chain.pdb_id, chain.chain_id)
        self._chains[chain_key] = chain

    def __str__(self):
        ret = ["File_data:"]
        ret.append("  pdb_id: %s" % self._pdb_id)
        chains_str = ", ".join([str(x[1]) for x in self._chains])
        ret.append("  chains: %s" % chains_str)
        ret.append("  Number of atom_contacts: %s" % len(self.atom_contacts))
        ret.append("  Number of residue_contacts: %s" % len(self.residue_contacts))
        ret.append("\n")
        return "\n" .join(ret)


## \sbl_add_package_main_class{Binding_affinity_prediction, SBL::Protein_complex_analysis_molecular_data_structures::Complex_data_collector,
## Class responsible for parsing the directory structure output by
## sbl-binding-affinity-run-applications.py, and filling the data
## structures with the gathered information.
## }
class Complex_data_collector(object):
    def  __init__(self, rd, bdo = False,
                  # vlfn="sbl-vorlume_eisenberg_solvation_parameters__surface_volumes.xml",
                  vlfn="sbl-vorlume-pdb-whole-output__surface_volumes.xml",
                  vpfns=("sbl-vorshell-bp-ABW-atomic__AB_packing.xml", "sbl-vorshell-bp-ABW-atomic__BA_packing.xml"),
                  ifn = "sbl-intervor-ABW-atomic__AB__interfaces.xml",
                  ams = "_atom_matchings.txt",
                  rms = "residue_matchings.txt"):
        self._results_directory = os.path.abspath(rd)
        self._bound_data_only = bdo
        self._bound_pdb_id = os.path.basename(rd)[:4]
        self._unbound_pdb_ids = set()
        
        self._vorlume_file_name = vlfn
        self._vorshell_file_names = vpfns
        self._intervor_file_name = ifn
        
        self._atom_matchings_suffix = ams
        self._residue_matchings_suffix = rms
        
        self._atom_matchings = {}
        self._residue_matchings = {}
        self._chain_matchings = {}
        self._bound_file_data = File_data(self._bound_pdb_id)
        self._unbound_files_data = {}
        
        self._interface_atom_contacts = set()

    # Main method: calls all other fetch* methods 
    def fetch_data(self, use_contacts_area = False):
        if not self._bound_data_only:
            self._fill_atom_matchings()
            self._fill_residue_and_chain_matchings()
            self._fetch_unbound_file_data(use_contacts_area)
        self._fetch_bound_file_data(use_contacts_area)
    
    # Reads a file generated by match_PDB_residues_and_atoms.exe to
    # get the correspondence between atoms serial numbers in the bound
    # PDB file and those in the unbound PDB files.
    def _fill_atom_matchings(self):
        # FIXME: slash not cross-platform
        # for mfile in glob.glob("%s/*%s" % (self._results_directory, self._atom_matchings_suffix)):
        for mfile in glob.glob(os.path.join(self._results_directory, "*" + self._atom_matchings_suffix)):
            pdb_id_unbound = os.path.basename(mfile)[0:4]
            self._unbound_pdb_ids.add(pdb_id_unbound)
            with open(mfile) as fh:
                for line in fh:
                    if line[0] != "#" and line.strip() != "":
                        b_ser_num, u_ser_num = map(int, line.strip().split(" "))
                        self._atom_matchings[(self._bound_pdb_id, b_ser_num)] = (pdb_id_unbound, u_ser_num)

    # Same thing as fill_atoms_matchings() except that we need both a
    # chain ID and a residue sequence number to uniquely identify a
    # residue whthin a PDB file 
    def _fill_residue_and_chain_matchings(self):
        # FIXME: slash not cross platform
        # for mfile in glob.glob("%s/*%s" % (self._results_directory, self._residue_matchings_suffix)):
        for mfile in glob.glob(os.path.join(self._results_directory, "*" + self._residue_matchings_suffix)):
            pdb_id_unbound = os.path.basename(mfile)[0:4]
            with open(mfile) as fh:
                for line in fh:
                    if "# chains" in line:
                        b_chain, u_chain = line.strip().split(" ")[2:4]
                        self._chain_matchings[(self._bound_pdb_id, b_chain)] = (pdb_id_unbound, u_chain)
                    elif line[0] != "#" and line.strip() != "":
                        b_pos, u_pos = line.strip().split(" ")
                        b_seq_num, b_insert = b_pos.split(".")
                        u_seq_num, u_insert = u_pos.split(".")
                        if b_insert == "-": b_insert = " "
                        if u_insert == "-": u_insert = " "
                        self._residue_matchings[(self._bound_pdb_id, b_chain, int(b_seq_num), b_insert)] = \
                            (pdb_id_unbound, u_chain, int(u_seq_num), u_insert)

    # Important: First vorlume then vorshell for the update*() methods
    # of Residue_data to work as expected
        # Parse the results of vorshell and vorlume for the complex
    def _fetch_bound_file_data(self, use_contacts_area = False):
        ## restriction_data: area of the voronoi facets between atoms
        restrictions_data = self._fetch_vorlume_data(self._bound_pdb_id, self._bound_file_data, None, use_contacts_area)
        self._fetch_vorshell_data(self._bound_pdb_id, self._bound_file_data)
        self._fetch_atom_and_residue_contact_areas(self._bound_pdb_id, restrictions_data, self._bound_file_data)

    # Parse the results of vorshell and vorlume for the unbound partners
    def _fetch_unbound_file_data(self, use_contacts_area = False):
        # Strange way to get the relevant sub-directories. Maybe
        # there's another, cleaner, way.
        file_and_dir_names = os.listdir(self._results_directory)
        file_and_dir_paths = [os.path.join(self._results_directory, x) for x in file_and_dir_names]
        potential_dirs = filter(os.path.isdir, file_and_dir_paths)
        #
        for pdb_id in self._unbound_pdb_ids:
            results_directory = None
            for pdir in potential_dirs:
                if pdb_id in os.path.basename(pdir):
                    results_directory = pdir
                    break
            assert(results_directory is not None)
            #
            file_data = File_data(pdb_id)            
            self._fetch_vorlume_data(pdb_id, file_data, results_directory, use_contacts_area)
            self._unbound_files_data[pdb_id] = file_data

    # Fetch atom contacts and build the coresponding residue contacts
    def _fetch_atom_and_residue_contact_areas(self, pdb_id, areas, file_data):
        for item in areas:
            is_atom1 = bool(int(item.find("particle_1/is_atom").text))
            is_atom2 = bool(int(item.find("particle_2/is_atom").text))
            # Discard contacts between hetero atoms
            if not (is_atom1 and is_atom2):
                continue
            ser_num1 = int(item.find("particle_1/atom_serial_number").text)
            ser_num2 = int(item.find("particle_2/atom_serial_number").text)
            chain_id1 = item.find("particle_1/chain_identifier").text
            chain_id2 = item.find("particle_2/chain_identifier").text
            res_num1 = int(item.find("particle_1/residue_sequence_number").text)
            res_num2 = int(item.find("particle_2/residue_sequence_number").text)
            res_icode1 = chr(int(item.find("particle_1/insertion_code").text))
            res_icode2 = chr(int(item.find("particle_2/insertion_code").text))
            area = float(item.find("total_area").text)
            
            chain1_key = (pdb_id, chain_id1)
            chain2_key = (pdb_id, chain_id2)
            res1_key = (pdb_id, chain_id1, res_num1, res_icode1)
            res2_key = (pdb_id, chain_id2, res_num2, res_icode2)
            atom1_key = (pdb_id, ser_num1)
            atom2_key = (pdb_id, ser_num2)
            
            res1 = file_data.chains[chain1_key].residues[res1_key]
            res2 = file_data.chains[chain2_key].residues[res2_key]
            atom1 = res1.atoms[atom1_key]
            atom2 = res2.atoms[atom2_key]

            atom_contact_key = tuple(sorted([atom1_key, atom2_key]))
            is_at_interface = False
            if atom_contact_key in self._interface_atom_contacts:
                is_at_interface = True
            file_data.atom_contacts[atom_contact_key] = Atomic_contact_data(pdb_id, atom1, atom2, area, is_at_interface)
            
            res_contact_key = (res1_key, res2_key)
            if not res_contact_key in file_data.residue_contacts:
                file_data.residue_contacts[res_contact_key] = Residue_contact_data(pdb_id, res1, res2, 0, None)
            file_data.residue_contacts[res_contact_key].update_area(area)
            file_data.residue_contacts[res_contact_key].update_crosses_interface(is_at_interface)

    # Fetch the results from vorlume and fill the corresponding data structures
    def _fetch_vorlume_data(self, pdb_id, file_data, results_directory = None, use_contacts_area = False):
        if results_directory is None:
            results_directory = self._results_directory
        
        db = ba_utils.prepare_PALSE_database(results_directory, self._vorlume_file_name) 
        items = db.get_all_elements_from_database("restrictions/item")[0]
                
        for item in items:
            ser_num = int(item.find("particle/atom_serial_number").text)
            volume = float(item.find("total_volume").text)
            radius = float(item.find("particle/annotations/radius").text)
            bfactor = float(item.find("particle/temperature_factor").text)
            sasa = float(item.find("total_area").text)
            is_buried = bool(int(item.find("is_buried").text))
            res_num = int(item.find("particle/residue_sequence_number").text)
            res_name = item.find("particle/residue_name").text
            res_icode = chr(int(item.find("particle/insertion_code").text))
            chain_id = item.find("particle/chain_identifier").text
            solvation_elt = item.find("particle/annotations/dynamic_annotations/item")
            if solvation_elt is None:
                solvation = 0
            else:
                annotation_name = solvation_elt.find("name").text
                assert(annotation_name == "solvation_parameter")
                solvation = float(solvation_elt.find("value").text)
            
            # skip non-regular residues
            if res_name not in Residue_data.all_residue_names:
                continue

            # Update an existing Chain_data or create it
            chain_key = (pdb_id, chain_id)               
            if chain_key in file_data.chains:
                chain = file_data.chains[chain_key]
                # DEBUG
                assert(chain.pdb_id == pdb_id)
                assert(chain.chain_id == chain_id)
            else:
                chain = Chain_data(pid=pdb_id, cid=chain_id)
                file_data.add_chain(chain)

            # Update an existing Residue_data or create it
            res_key = (pdb_id, chain_id, res_num, res_icode)
            if res_key in file_data.chains[chain_key].residues:
                residue = file_data.chains[chain_key].residues[res_key]
                # DEBUG
                assert(residue.pdb_id == pdb_id)
                assert(residue.chain_id == chain_id)
                assert(residue.residue_sequence_number == res_num)
                assert(residue.insertion_code == res_icode)
            else:
                residue = Residue_data(pid=pdb_id, cid=chain_id,
                                           rsn=res_num, ic=res_icode,
                                           rn=res_name)
                chain.add_residue(residue)

            # Update an existing Atom_data or create it
            atom_key = (pdb_id, ser_num)
            if atom_key in file_data.chains[chain_key].residues[res_key].atoms:
                atom = file_data.chains[chain_key].residues[res_key].atoms[atom_key]
                # DEBUG
                assert(atom.pdb_id == pdb_id)
                assert(atom.residue.chain_id == chain_id)
                assert(atom.residue.residue_sequence_number == res_num)
                assert(atom.residue.insertion_code == res_icode)
                assert(atom.atom_serial_number == ser_num)
                atom.volume = volume
                atom.radius = radius
                atom.compute_packing()
                atom.solvation = solvation
                atom.b_factor = bfactor
                atom.sasa = sasa
                atom.is_buried = is_buried
            else:
                atom = Atom_data(pid=pdb_id, res=residue, asn=ser_num,
                                     vol=volume, rad=radius, solv=solvation,
                                     sasa=sasa, isb=is_buried, bfact=bfactor,
                                     iai=False)
                residue.add_atom(atom)

        # Voronoi facets between atoms
        if use_contacts_area:
            try :
                restrictions_area = db.get_all_elements_from_database("restriction_areas/item")[0]
                return restrictions_area
            except ParseError as e:
                sys.stderr.write("Complex_data_collector::fetch_vorlume_data(): exception raised when fetching contact area information\n")
                sys.stderr.write("This can be ignored if you do not need the contact area information.\n")
                sys.stderr.write("Otherwise, consider using the \"--restrictions-area option\" of vorlume\n")
                sys.stderr.write("Exeption value:\n")
                sys.stderr.write(str(e))
                sys.stderr.write("\n")
        return []
        

    # Fetch the results from vorshell and fill the corresponding data structures
    # NB: vorshell only outputs atoms at interface.
    def _fetch_vorshell_data(self, pdb_id, file_data, results_directory = None):
        if results_directory is None:
            results_directory = self._results_directory
        
        db = ba_utils.prepare_PALSE_database(results_directory, self._vorshell_file_names[0])
        particles_packing = db.get_all_elements_from_database("packing/particle_packing")[0]
        db = ba_utils.prepare_PALSE_database(results_directory, self._vorshell_file_names[1])
        particles_packing.extend(db.get_all_elements_from_database("packing/particle_packing")[0])
        
        for part in particles_packing:
            chain_id = part.find("particle/chain_identifier").text
            ser_num = int(part.find("particle/atom_serial_number").text)
            shelling_order = int(part.find("shelling_order").text)
            res_num = int(part.find("particle/residue_sequence_number").text)
            res_name = part.find("particle/residue_name").text
            res_icode = chr(int(part.find("particle/insertion_code").text))
            
            # skip non-regular residues
            if res_name not in Residue_data.all_residue_names:
                continue

            # update or create Chain_data
            chain_key = (pdb_id, chain_id)
            if chain_key in file_data.chains:
                chain = file_data.chains[chain_key]
                # DEBUG
                assert(chain.pdb_id == pdb_id)
                assert(chain.chain_id == chain_id)
            else:
                chain = Chain_data(pid=pdb_id, cid=chain_id)
                file_data.add_chain(chain)

            # update or create Residue_data
            res_key = (pdb_id, chain_id, res_num, res_icode)
            if res_key in file_data.chains[chain_key].residues:
                residue = file_data.chains[chain_key].residues[res_key]
                # DEBUG
                assert(residue.pdb_id == pdb_id)
                assert(residue.chain_id == chain_id)
                assert(residue.residue_sequence_number == res_num)
                assert(residue.insertion_code == res_icode)
            else:
                residue = Residue_data(pid=pdb_id, cid=chain_id,
                                           rsn=res_num, ic=res_icode,
                                           rn=res_name)

                chain.add_residue(residue)

            # update or create Atom_data
            atom_key = (pdb_id, ser_num)
            if atom_key in file_data.chains[chain_key].residues[res_key].atoms:
                atom = file_data.chains[chain_key].residues[res_key].atoms[atom_key]
                # DEBUG
                assert(atom.pdb_id == pdb_id)
                assert(atom.residue.chain_id == chain_id)
                assert(atom.residue.residue_sequence_number == res_num)
                assert(atom.residue.insertion_code == res_icode)
                assert(atom.atom_serial_number == ser_num)
                atom.shelling_order = shelling_order
                atom.is_at_interface = True
            else:
                atom = Atom_data(pid=pdb_id, res=residue, asn=ser_num,
                                     so=shelling_order, iai=True,
                                     isb=True)
                residue.add_atom(atom)     

    @property
    def results_directory(self):
        return self._results_directory

    @property
    def bound_pdb_id(self):
        return self._bound_pdb_id

    @property
    def unbound_pdb_ids(self):
        return self._unbound_pdb_ids    

    @property
    def vorlume_file_name(self):
        return self._vorlume_file_name

    @property
    def vorshell_file_names(self):
        return self._vorshell_file_names

    @property
    def atom_matchings_suffix(self):
        return self._atom_matchings_suffix

    @property
    def residue_matchings_suffix(self):
        return self._residue_matchings_suffix

    @property
    def atom_matchings(self):
        return self._atom_matchings

    @property
    def residue_matchings(self):
        return self._residue_matchings

    @property
    def chain_matchings(self):
        return self._chain_matchings
    
    @property
    def bound_file_data(self):
        return self._bound_file_data

    @property
    def unbound_files_data(self):
        return self._unbound_files_data

    def __str__(self):
        ret = ["Complex_data_collector:\n"]
        ret.append("  results_directory: %s\n" %               self._results_directory)
        ret.append("  bound_pdb_id: %s\n" %                    self._bound_pdb_id)
        ret.append("  unbound_pdb_ids: %s\n" %                 ", ".join(self._unbound_pdb_ids))
        ret.append("  vorlume_file_name: %s\n" %               self._vorlume_file_name)
        ret.append("  vorshell_file_names (len): %s\n" %        len(self._vorshell_file_names))
        ret.append("  atom_matchings_suffix: %s\n" %           self._atom_matchings_suffix)
        ret.append("  residue_matchings_suffix: %s\n" %        self._residue_matchings_suffix)
        ret.append("  atom_matchings (len): %s\n" %            len(self._atom_matchings))
        ret.append("  residue_matchings (len): %s\n" %         len(self._residue_matchings))
        ret.append("  chain_matchings (len): %s\n" %           len(self._chain_matchings))
        ret.append("  bound_file_data: %s\n" %                 repr(self._bound_file_data))
        ret.append("  self._unbound_files_data (len): %s\n" %  len(self._unbound_files_data))
        return "".join(ret)
