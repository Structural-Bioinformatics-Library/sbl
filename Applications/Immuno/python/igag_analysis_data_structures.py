#! /usr/bin/python

from __future__ import division
import sys
import os
# from PALSE import *
from PALSE import PALSE_xml_DB
import re
import glob
import ntpath
import itertools
import math
from xml.etree.ElementTree import ParseError
import analysis_utils as utils

from memory_profiler import profile
# from processify import processify
# from multiprocessing import Process


# constants
FOUR_THIRD = 4/3
SAS_RADIUS_EXT = 1.4

class Entry:
    """
    Contains the information for one complex from the output of 
    IGAg_data_manager + sbl-intervor-IGAgW-fine-grained-atomic.
    ATT: assumes only one ligand type per entry. If not an error will occur.
    """
    def __init__(self):
        self.pdb_id = ""

        # can be used for filtering / marginalising
        self.categories = {
            "species": "",
            "ag_type": "",
            "vh_gene": "",
            "vl_gene": "",
            "jh_gene": "",
            "jl_gene": "",
            # contains the isotype + more info
            "class": ""
        }

        self.global_data = {
            "mediator_mol_nb": 0,
            "sidechain_proportion": 0,
            "ag_size": 0,
            "ag_names": "",
            "unsigned_curvature_Ag_binding_patch": 0,
            "unsigned_curvature_IG_binding_patch": 0,
            "signed_curvature_Ag_binding_patch": 0,
            "signed_curvature_IG_binding_patch": 0,
            "number_of_connected_components": 0,
            "resolution": 0
        }

        self.hierarchical_labels = (
            "Ag", "IG", "H", "H_CDR", "H_CDR1", "H_CDR2", "H_CDR3",
            "H_FR", "H_FR1", "H_FR2", "H_FR3", "H_FR4", "H_OTHER",
            "L", "L_CDR", "L_CDR1", "L_CDR2", "L_CDR3", "L_FR",
            "L_FR1", "L_FR2", "L_FR3", "L_FR4", "L_OTHER"
        )
        
        self.cdr_labels = (
            "H_CDR1", "H_CDR2", "H_CDR3", "L_CDR1",
            "L_CDR2", "L_CDR3" 
        )

        self.hierarchical_data_bsa = {}
        for label in self.hierarchical_labels:
            self.hierarchical_data_bsa[label] = 0

        self.hierarchical_data_nb_atoms_at_interface = {}
        for label in self.hierarchical_labels:
            self.hierarchical_data_nb_atoms_at_interface[label] = 0
                       
        self.hierarchical_data_nb_atoms_by_cdr = {}
        for label in self.cdr_labels:
            self.hierarchical_data_nb_atoms_by_cdr[label] = 0

        self.hierarchical_data_nb_residues_at_interface_by_cdr = {}
        for label in self.cdr_labels:
            self.hierarchical_data_nb_residues_at_interface_by_cdr[label] = 0

        self.hierarchical_data_nb_residues_by_cdr = {}
        for label in self.cdr_labels:
            self.hierarchical_data_nb_residues_by_cdr[label] = 0

        # each entry contains a list of the number of atoms
        # with shelling order equal to their index in the list
        self.cdr_shelling_order_at_interface = {}
        for label in self.cdr_labels:
            self.cdr_shelling_order_at_interface[label] = []

        # set for the atoms at interface at Ig side
        self.interface_atoms_serial_number_ig_side = set()
            
        # Packing properties for each interface atom + shelling order
        # type of elements: tuple (shelling order, volume_ratio)
        self.packing_shelling_volume_by_atom_ig_side = []
        # self.packing_shelling_volume_by_atom_ag_side = []

        # volume for interface atoms of the Ig when removing the ligand
        self.volume_by_atom_ig_side_no_ag = []

        # Frontiers between the CDR indexed by CDR label pair.
        self.frontiers_between_cdr_lengths_at_interface = {}
        self.frontiers_between_cdr_lengths = {}
        for label_pair in itertools.combinations(self.cdr_labels, 2):
            self.frontiers_between_cdr_lengths_at_interface[label_pair] = 0
            self.frontiers_between_cdr_lengths[label_pair] = 0

    # Return a list with a meaningfull ordering from the 
    # internal dictionary representation
    def hierarchical_data_ordered_list(self, data):
        res = []
        for lab in self.hierarchical_labels:
            res.append(data[lab])
        return res

    def __str__(self):
        res = ["## Entry Object\nID: %s\n\n# Categories" % self.pdb_id]
        for cat in self.categories:
            res.append(cat + ": " + self.categories[cat])
        res.append("\n")
        res.append("# Global_data")
        for gd in self.global_data:
            res.append(gd + ": " + str(self.global_data[gd]))
        res.append("\n")
        res.append("# hierachical_data_bsa")
        for hl in self.hierarchical_labels:
            res.append(hl + ": " + str(self.hierarchical_data_bsa[hl]))
        res.append("\n")
        res.append("# hierarchical_data_nb_atoms_at_interface")
        for hl in self.hierarchical_labels:
            res.append(hl + ": " + str(self.hierarchical_data_nb_atoms_at_interface[hl]))
        res.append("\n")
        res.append("# hierarchical_data_nb_atoms_by_cdr")
        for hl in self.cdr_labels:
            res.append(hl + ": " + str(self.hierarchical_data_nb_atoms_by_cdr[hl]))
        res.append("\n")
        res.append("# hierachical_data_nb_residues_at_interface_by_cdr")
        for hl in self.cdr_labels:
            res.append(hl + ": " + str(self.hierarchical_data_nb_residues_at_interface_by_cdr[hl]))
        res.append("\n")
        res.append("# hierachical_data_nb_residues_by_cdr")
        for hl in self.cdr_labels:
            res.append(hl + ": " + str(self.hierarchical_data_nb_residues_by_cdr[hl]))
        res.append("\n")
        res.append("# Shelling order of CDRs (atoms at interface)")
        for val in self.cdr_shelling_order_at_interface:
            res.append(val + ": " + str(self.cdr_shelling_order_at_interface[val]))
        res.append("\n")
        res.append("# Serial numbers of atoms at interface (ig side)")
        for val in self.interface_atoms_serial_number_ig_side:
            res.append(str(val))
        res.append("\n")
        res.append("# Packing and shelling by atom, IG side")
        for val in self.packing_shelling_volume_by_atom_ig_side:
            res.append(str(val))
        # res.append("# Packing and shelling by atom, Ag side")
        # for val in self.packing_shelling_volume_by_atom_ag_side:
        #     res.append(str(val))
        res.append("\n")
        res.append("# Volume of atoms at interface of the Ig after removal of the Ag")
        for val in self.volume_by_atom_ig_side_no_ag:
            res.append(str(val))
        res.append("\n")
        res.append("# Cumulative length of edges at frontiers between CDR (atoms at interface)")
        for val in self.frontiers_between_cdr_lengths_at_interface:
            res.append("%s - %s: %s" % (val[0], val[1], self.frontiers_between_cdr_lengths_at_interface[val]))
        res.append("\n")
        res.append("# Cumulative length of edges at frontiers between CDR (all atoms)")
        for val in self.frontiers_between_cdr_lengths:
            res.append("%s - %s: %s" % (val[0], val[1], self.frontiers_between_cdr_lengths[val]))
        res.append("\n")
        return "\n".join(res)


class Dataset:
    """
    Contains the entries and the possible categories into which they
    fall.
    """
    def __init__(self):
        self.categories = {
            "species": set(),
            "ag_type": set(),
            "vh_gene": set(),
            "vl_gene": set(),
            "jh_gene": set(),
            "jl_gene": set()
        }
        self.entries = []
        
    def update_from_entry(self, entry):
        for cat in self.categories:
            self.categories[cat].add(entry.categories[cat])
        self.entries.append(entry)

    def __str__(self):
        res = ["## Dataset object\n  # Categories:"]
        for cat in self.categories:
            res.append("    " + cat + ": " + str(list(self.categories[cat])))
        res.append("  # Entries")
        for e in self.entries:
            res.append("    " + str(e))
        res.append("\n")
        return "\n".join(res)


class Igag_data_collector:
    """
    Parameters documentation:

    -- First the following directory tree is assumed which explain several parameters:
       . (current directory)
         |-res_dir_name
           |- res_subdir_prefix_ID1
             |- complex_info.txt
             |- intervor_base_file_name_LABEL1_interfaces.xml
             |- intervor_base_file_name_LABEL2_interfaces.xml
             ...
             |- intervor_base_file_name_LABELk_interfaces.xml
             |- intervor_bsa_file_name
             |- vorshell_file_name
             |- vorshell_packing_file_name_ig
             |- vorshell_packing_file_name_ag
             |- vorlume_file_name
             |- frontiers_length_at_interface_file_name
             |- frontiers_lengths_file_name
             |- label_stats_file_name
          |- res_subdir_prefix_ID2
          ...
          |- res_subdir_prefix_IDn

    -- dir_paths contains all the paths to reach the individual results directories
       (prefixed by res_subdir_prefix). It is filled using the "*" glob operator
    
    -- xml_file_glob is used to retrieve a subset of xmlfiles in a result
       subdirectory. By default, it is used in conjunction with 
       intervor_base_file_name to retrieve all xml output files from intervor 
       which imply the ligand

    -- When false, allow_incomplete_data will skip the current results subdirectory if:
       -- intervor_bsa_file_name is missing or contains no data
       -- One or more intervor results files are empty
       -- vorshell_file_name is missing or contains no data
       -- vorshell_packing_file_name is missing or contains no data
       -- frontiers_lengths_at_interface_file_name is missing or contains no data
       -- frontiers_lengths_file_name is missing or contains no data
      Note that this is independent from the is_valid_entry check
    """
    def __init__(self, 
                 rdn =    "IGAg_data_manager_results", 
                 rsp =    "IMGT-",
                 ibfn =   "sbl-intervor-IGAgW-fine-grained-atomic__",
                 ibsafn = "sbl-intervor-IGAgW-fine-grained-atomic__buried_surface_area.xml",
                 vpfnig = "sbl-vorshell-bp-IGAgW-fine-grained-atomic__IGAg_packing.xml",
                 vpfnag = "sbl-vorshell-bp-IGAgW-fine-grained-atomic__AgIG_packing.xml",
                 vlfn =   "sbl-vorlume-pdb-whole-output__surface_volumes.xml",
                 vsfn =   "sbl-vorshell-bp-IGAgW-fine-grained-atomic__IGAg_shelling_order_by_label.xml",
                 flaifn = "sbl-vorshell-bp-IGAgW-fine-grained-atomic__IGAg_frontiers_between_labels_lengths.xml",
                 flfn =   "sbl-vorshell-bp-IGAgW-fine-grained-atomic-outside-interface__IGAg_frontiers_between_labels_lengths.xml",
                 lsfn =   "sbl-intervor-IGAgW-fine-grained-atomic__structure_classifier.xml",
                 xfg =    "Ag*__interfaces.xml",
                 aid = False,
                 res_cut = sys.maxint,
                 alvs = False):
        self.res_dir_name = rdn
        self.res_subdir_prefix = rsp
        self.intervor_base_file_name = ibfn
        self.intervor_bsa_file_name = ibsafn
        self.vorshell_file_name = vsfn
        self.vorshell_packing_file_name_ig = vpfnig
        self.vorshell_packing_file_name_ag = vpfnag
        self.vorlume_file_name = vlfn
        self.frontiers_lengths_at_interface_file_name = flaifn
        self.frontiers_lengths_file_name = flfn
        self.label_stats_file_name = lsfn
        self.dir_paths = sorted(glob.glob(self.res_dir_name + "/" + \
                                   self.res_subdir_prefix + "*"))
        self.xml_files_glob = xfg
        self.allow_incomplete_data = aid
        self.label_re = re.compile(self.intervor_base_file_name + "(.*)__")
        self.dataset = Dataset()
        self.current_result_dir = ""
        self.resolution_cutoff = res_cut # NB: inclusive
        self.atomic_level_volume_stats = alvs
        # print(self.__str__(True))

    @profile
    def fill_dataset(self):
        for result_dir in self.dir_paths:
            # DEBUG
            print(result_dir)
            self.current_result_dir = result_dir
            try:
                entry = self.fetch_entry()
            # exception from self.fetch_global_info()
            except IndexError as e:
                print("    %s: missing data (%s)" % (os.path.basename(result_dir), e))
                continue
            # exception from Palse (called by fetch entry)
            except ParseError as e:
                print("    Error in directory %s: %s" % (os.path.basename(result_dir), e))
                continue
            if entry:
                if self.resolution_cutoff and entry.global_data["resolution"] <= self.resolution_cutoff:
                    self.dataset.update_from_entry(entry)

    # Check that at least one CDR or FR is in contact with the
    # antigen.  If not, the complex is probably not specific
    # (e.g. results from crystal contacts)
    def is_valid_entry(self, filepaths):
        if len(filepaths) == 0:
            print("    %s: Empty interface" % self.current_result_dir)
            return False
        # no contact with the Fab? Discard, probably non-specific contact
        if not (("%s/%sAgH_CDR__interfaces.xml" % (self.current_result_dir, self.intervor_base_file_name)) in filepaths or \
                ("%s/%sAgL_CDR__interfaces.xml" % (self.current_result_dir, self.intervor_base_file_name)) in filepaths or \
                ("%s/%sAgH_FR__interfaces.xml" % (self.current_result_dir, self.intervor_base_file_name)) in filepaths or \
                ("%s/%sAgL_FR__interfaces.xml" % (self.current_result_dir, self.intervor_base_file_name)) in filepaths):
            print("    %s: No Fab" % self.current_result_dir)
            return False
        return True

    # only get mouse and human data. Aggregate the rest
    def _clean_species(self, name):
        ln = name.lower()
        if re.match(r"\s*mus\s+musculus", ln):
            return "Mouse"
        if re.match(r"\s*homo\s+sapiens", ln):
            return "Human"
        return "Other"

    # Only one ligand type is allowed. Check that there 
    # is only one and return it.
    def _get_ligand_types(self, line):
        tmp = line.split(" ")
        if tmp > 1:
            for i in range(len(tmp) - 1):
                if tmp[i] != tmp[i+1]:
                    sys.exit("Error: multiple ag types found")
            return tmp[0].strip()
        return line

    def fetch_global_info(self, entry):
        with open(self.current_result_dir + "/complex_info.txt", "r") as fh:
            entry.categories["ag_type"] = self._get_ligand_types(fh.readline().strip())
            entry.categories["species"] = self._clean_species(fh.readline().strip())
            HVJ_allele = fh.readline().strip().split(" ")
            entry.categories["vh_gene"] = HVJ_allele[0]
            entry.categories["jh_gene"] = HVJ_allele[1]
            LVJ_allele = fh.readline().strip().split(" ")
            entry.categories["vl_gene"] = LVJ_allele[0]
            entry.categories["jl_gene"] = LVJ_allele[1]
            hcdr_lengths = map(int, fh.readline().strip().split())
            entry.hierarchical_data_nb_residues_by_cdr["H_CDR1"] = hcdr_lengths[0]
            entry.hierarchical_data_nb_residues_by_cdr["H_CDR2"] = hcdr_lengths[1]
            entry.hierarchical_data_nb_residues_by_cdr["H_CDR3"] = hcdr_lengths[2]
            lcdr_lengths = map(int, fh.readline().strip().split())
            entry.hierarchical_data_nb_residues_by_cdr["L_CDR1"] = lcdr_lengths[0]
            entry.hierarchical_data_nb_residues_by_cdr["L_CDR2"] = lcdr_lengths[1]
            entry.hierarchical_data_nb_residues_by_cdr["L_CDR3"] = lcdr_lengths[2]
            entry.global_data["ag_size"] = int(fh.readline().strip())
            entry.global_data["ag_names"] = fh.readline().strip()
            entry.categories["class"] = fh.readline().strip()
            try:
                entry.global_data["resolution"] = float(fh.readline().strip())
            except ValueError:
                print("Error in PDB %s: unknown resolution (%s)" % (entry.pdb_id, fh.readline().strip()))

    # Check that the values between hierarchical labels are consistent
    def check_hierarchical_data_consistency(self, check_values):
        # needed to avoid false positives in case of rounding error
        prec = 0.00001
        sum_cdrh = 0
        sum_cdrl = 0
        sum_frh = 0
        sum_frl = 0
        sumh = 0
        suml = 0
        sumig = 0
        
        # consistency for the sum of CDRs and FRs by chain
        for elt in check_values:
            if elt == "H_CDR1" or elt == "H_CDR2" or elt == "H_CDR3":
                sum_cdrh += check_values[elt]
            elif elt == "L_CDR1" or elt == "L_CDR2" or elt == "L_CDR3":
                sum_cdrl += check_values[elt]
            if elt == "H_FR1" or elt == "H_FR2" or elt == "H_FR3" or elt == "H_FR4":
                sum_frh += check_values[elt]
            elif elt == "L_FR1" or elt == "L_FR2" or elt == "L_FR3" or elt == "L_FR4":
                sum_frl += check_values[elt]

        # consistency for the sum of CDR + FR by chain
        if "H_OTHER" in check_values:
            sumh = sum_cdrh + sum_frh + check_values["H_OTHER"]
        else:
            sumh = sum_cdrh + sum_frh
        if "L_OTHER" in check_values:
            suml = sum_cdrl + sum_frl + check_values["L_OTHER"]
        else:
            suml = sum_cdrl + sum_frl

        # consistency for the sum of H and L
        sumig = sumh + suml
    
        if "H_CDR" in check_values:
            if(abs(sum_cdrh - check_values["H_CDR"]) > prec):
                print("@H_CDR")
                print(sum_cdrh, check_values["H_CDR"])
        if "L_CDR" in check_values:
            if(abs(sum_cdrl - check_values["L_CDR"]) > prec):
                print("@L_CDR")
                print(sum_cdrl, check_values["L_CDR"])
        if "H_FR" in check_values:
            if(abs(sum_frh - check_values["H_FR"]) > prec):
                print("@H_FR")
                print(sum_frh, check_values["H_FR"])
        if "L_FR" in check_values:
            if(abs(sum_frl - check_values["L_FR"]) > prec):
                print("@L_FR")
                print(sum_frl, check_values["L_FR"])
        if "H" in check_values:
            if(abs(sumh - check_values["H"]) > prec):
                print("@H")
                print(sumh, check_values["H"])
        if "L" in check_values:
            if(abs(suml - check_values["L"]) > prec):
                print("@L")
                print(suml, check_values["L"])
        if "IG" in check_values:
            if(abs(sumig - check_values["IG"]) > prec):
                print("@IG")
                print(sumig, check_values["IG"])

    def prepare_PALSE_database(self, fname):
        palse_db = PALSE_xml_DB()
        # temporary disabling of PALSE output on stdout
        tmp = sys.stdout
        sys.stdout = open("/dev/null", "w")
        palse_db.load_from_directory(self.current_result_dir, fname)
        sys.stdout.close()
        sys.stdout = tmp
        if len(palse_db.database) == 0: # empty file
            print("    File %s/%s was empty" % (self.current_result_dir, fname))
            return None
        return palse_db
        
    def _compute_nb_residues_at_interface_by_cdr(self, particles, container):
        residues_set = set()
        for part in particles:
            label = part.find("label_str").text
            # this is not a cdr
            if label == "Ag":
                continue
            if not label in container:
                return
            m_label = label
            chain_id = part.find("chain_identifier").text
            seq_num = int(part.find("residue_sequence_number").text)
            insert_code = chr(int(part.find("insertion_code").text))
            # uniquely identifies a residue
            residues_set.add((chain_id, seq_num, insert_code))
        container.update({m_label: len(residues_set)})

    # @profile
    # @processify
    def fetch_XML_interface_info(self, fpath, entry, check_nb_part_values):
        fname = ntpath.basename(fpath)
        cplx_name = self.label_re.match(fname).group(1) # e.g. AgH_CDR1 
        ig_side_name = cplx_name[2:] # e.g H_CDR1 
        
        intervor_interf_DB = self.prepare_PALSE_database(fname)
        if not intervor_interf_DB:
            return False
        
        intervor_interf_DB.duplicate_boost_archive_references()
        # prepare the tag names to be searched
        # if there is only a mediated interface
        name_med = "AgW-" + ig_side_name + "W"
        # if there is a bicolor or a (bicolor + mediated interface = tricolor) interface
        name_bi_or_tri = cplx_name + "W"
        # used to retrieve info from the XML files
        name = name_bi_or_tri
        # Used to group the values found into groups (HCDR, FR, ...)
        disp_name = name.replace("W-", "").replace("W", "").replace("Ag", "")

        # Try to find a tricolor interface, if not search for a 
        # mediated interface if still not, exit (comimg from PALSE)
        # temporarily disable PALSE output on stdout
        tmp = sys.stdout
        sys.stdout = open("/dev/null", "w")
        try:
            dummy = intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output" % name)
        except ParseError:
            name = name_med
            disp_name = name.replace("W-", "").replace("W", "")
            # DEBUG
            # print("Searching for %s instead" % name)
            # NB: this will exit if this second try did not work. This is the expected 
            # behaviour because every file should have either a tricolor (possibly only 
            # bicolor) or a mediated interface.
            dummy = intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output" % name)
        sys.stdout.close()
        sys.stdout = tmp

        first_partner = intervor_interf_DB.get_leftmost_data_values_from_database(
            "%s_interface_output/%s_interface_statistics/first_partner" % (name, name))[0]
        
        # number of particles on IG side
        if (first_partner == "Ag"):
            nb_particles = int(intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_second_partner" % (name, name))[0])
        else:
            nb_particles = int(intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_first_partner" % (name, name))[0])
       
        # used later to check for consistency
        check_nb_part_values[disp_name] = nb_particles
        # store values
        # entry.hierarchical_data_nb_atoms_at_interface[disp_name] = nb_particles
        entry.hierarchical_data_nb_atoms_at_interface.update({disp_name: nb_particles})
        current_particles = intervor_interf_DB.get_all_elements_from_database(
            "%s_interface_output//%s_interface_details/connected_component/particles/particle" % (name, name))[0]
        self._compute_nb_residues_at_interface_by_cdr(current_particles,
                                                      entry.hierarchical_data_nb_residues_at_interface_by_cdr)       

        ### only for the whole complex
        if (cplx_name == "AgIG"):
            
            # number of atoms at interface
            if first_partner == "Ag":
                nb_atoms_at_interface_ag = int(intervor_interf_DB.get_leftmost_data_values_from_database(
                    "%s_interface_output/%s_interface_statistics/number_of_particles_of_first_partner" % (name, name))[0])
            else:
                nb_atoms_at_interface_ag = int(intervor_interf_DB.get_leftmost_data_values_from_database(
                    "%s_interface_output/%s_interface_statistics/number_of_particles_of_second_partner" % (name, name))[0])
                # entry.hierarchical_data_nb_atoms_at_interface["Ag"] = nb_atoms_interface_ag
                entry.hierarchical_data_nb_atoms_at_interface.update({"Ag": nb_atoms_interface_ag})

            # number of atoms of mediator
            nb_med_part = int(intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_mediator" % (name, name))[0])
            # entry.global_data["mediator_mol_nb"] = nb_med_part
            entry.global_data.update({"mediator_mol_nb": nb_med_part})

            # number of connected components:
            nb_cc = int(intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/%s_interface_details/number_of_connected_components" % (name, name))[0])
            # entry.global_data["number_of_connected_components"] = nb_cc
            entry.global_data.update({"number_of_connected_components": nb_cc})
            
            # curvature values
            ucag = float(intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/mean_unsigned_curvature_of_Agtotal" % name)[0])
            ucig = float(intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/mean_unsigned_curvature_of_IGtotal" % name)[0])
            scag = float(intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/mean_signed_curvature_of_Agtotal" % name)[0])
            scig = float(intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/mean_signed_curvature_of_IGtotal" % name)[0])
            entry.global_data.update({"unsigned_curvature_Ag_binding_patch": ucag})
            entry.global_data.update({"unsigned_curvature_IG_binding_patch": ucig})
            entry.global_data.update({"signed_curvature_Ag_binding_patch": scag})
            entry.global_data.update({"signed_curvature_IG_binding_patch": scig})
            
   
        ### backbone vs sidechain statistics:
        if (cplx_name == "AgIG"): # only for the whole complex
            particles = intervor_interf_DB.get_all_elements_from_database(
                "%s_interface_output/%s_interface_details/connected_component/particles/particle" % (name, name))
            backbone_atom_count = 0
            sidechain_atom_count = 0
            for part in particles[0]:
                if part.find("label_str").text != "Ag":
                    if part.find("atom_name").text in ("CA", "N", "C", "O"):
                        backbone_atom_count += 1
                    else:
                        sidechain_atom_count += 1
            total_atom_count = backbone_atom_count + sidechain_atom_count
            sidechain_prop =  utils.safediv(sidechain_atom_count, total_atom_count)
            entry.global_data["sidechain_proportion"] = sidechain_prop
        return True

    def fetch_XML_interface_BSA(self, fpath, entry, check_area_values):
        fname = ntpath.basename(fpath)
        intervor_bsa_DB = self.prepare_PALSE_database(fname)
        if not intervor_bsa_DB:
            return False    
        for label in entry.hierarchical_data_bsa:
            area = float(intervor_bsa_DB.get_leftmost_data_values_from_database(label)[0])
            entry.hierarchical_data_bsa[label] = area
            # used later to check that area values are consistent
            check_area_values[label] = area
        return True
    
    def fetch_XML_shelling_info(self, fpath, entry, entry_container):
        fname = ntpath.basename(fpath)
        vorshell_DB = self.prepare_PALSE_database(fname)
        if not vorshell_DB:
            return False    
        items = vorshell_DB.get_all_elements_from_database("shelling_order_by_label/item")[0]
        for item in items:
            label = item.find("first").text
            # discard unwanted labels
            if not label in entry.cdr_shelling_order_at_interface:
                continue
            values = [int(x.text) for x in item.findall("second/item")]
            entry_container[label] = values
        return True
        
    def fetch_XML_packing_info(self, fpath_ig, fpath_ag, entry):
        fname_ig = ntpath.basename(fpath_ig)
        # fname_ag = ntpath.basename(fpath_ag)
        vorshell_packing_DB_ig = self.prepare_PALSE_database(fname_ig)
        # vorshell_packing_DB_ag = self.prepare_PALSE_database(fname_ag)
        # if not (vorshell_packing_DB_ig and vorshell_packing_DB_ag):
        #     return False
        if not (vorshell_packing_DB_ig):
            return False
        data_by_sernum_ig = []
        particles_packing_ig = vorshell_packing_DB_ig.get_all_elements_from_database("packing/particle_packing")[0]
        # particles_packing_ag = vorshell_packing_DB_ag.get_all_elements_from_database("packing/particle_packing")[0]
        # DEBUG
        # print("################################\nshelling_packing")
        for part in particles_packing_ig:
            shelling_order = int(part.find("shelling_order").text)
            volume_ratio = float(part.find("volume_ratio").text)
            volume = float(part.find("volume").text)
            # entry.packing_shelling_volume_by_atom_ig_side.append((shelling_order, volume_ratio, volume))
            serial_number = int(part.find("particle/atom_serial_number").text)
            data_by_sernum_ig.append((serial_number, shelling_order, volume_ratio, volume))
            entry.interface_atoms_serial_number_ig_side.add(serial_number)
            # DEBUG
            # print(serial_number)
            
        data_by_sernum_ig.sort(key=lambda x: x[0])
        entry.packing_shelling_volume_by_atom_ig_side.extend([x[1:4] for x in data_by_sernum_ig])
        # DEBUG
        # entry.packing_shelling_volume_by_atom_ig_side.extend([x for x in data_by_sernum_ig])
        
        # for part in particles_packing_ag:
        #     shelling_order = int(part.find("shelling_order").text)
        #     volume_ratio = float(part.find("volume_ratio").text)
        #     volume = float(part.find("volume").text)
        #     entry.packing_shelling_volume_by_atom_ag_side.append((shelling_order, volume_ratio, volume))
        return True

    def fetch_XML_volume_info(self, fpath, entry):
        fname = ntpath.basename(fpath)
        vorlume_DB = self.prepare_PALSE_database(fname)
        if not vorlume_DB:
            return False
        items = vorlume_DB.get_all_elements_from_database("restrictions/item")[0]
        data_by_sernum = []
        # DEBUG
        # print("################################\nvolume")
        for item in items:
            serial_number = int(item.find("particle/atom_serial_number").text)
            if serial_number in entry.interface_atoms_serial_number_ig_side:
                # DEBUG
                # print(serial_number)
                volume = float(item.find("total_volume").text)
                radius = float(item.find("particle/annotations/radius").text)
                # Volume of the restriction divided by the volume of the SAS of atom
                volume_ratio = volume / (FOUR_THIRD * math.pi * (radius + SAS_RADIUS_EXT) ** 3)
                # entry.volume_by_atom_ig_side_no_ag.append(volume_ratio)
                data_by_sernum.append((serial_number, volume_ratio))

        data_by_sernum.sort(key=lambda x: x[0])
        entry.volume_by_atom_ig_side_no_ag.extend([x[1] for x in data_by_sernum])
        # DEBUG
        # entry.volume_by_atom_ig_side_no_ag.extend([x for x in data_by_sernum])
        return True

    # @profile
    def fetch_XML_frontiers_lengths_info(self, fpath, entry_container):
        fname = ntpath.basename(fpath)
        frontiers_DB = self.prepare_PALSE_database(fname)
        if not frontiers_DB:
            return False
        frontiers = frontiers_DB.get_all_elements_from_database("frontiers_between_labels_lengths/item")[0]
        for frontier in frontiers:
            partner_labels  = (frontier.find("first/first").text, 
                               frontier.find("first/second").text)
            # discard unwanted pairs
            if partner_labels not in entry_container:
                continue
            frontier_size = float(frontier.find("second").text)
            entry_container[partner_labels] = frontier_size
        return True

    # def fetch_XML_nb_cdr_atoms_info(self, fpath, entry_container):
    #     fname = ntpath.basename(fpath)
    #     nb_cdr_atoms_frontiers_DB = self.prepare_PALSE_database(fname)
    #     if not nb_cdr_atoms_frontiers_DB:
    #         return False
    #     atom_counts = nb_cdr_atoms_frontiers_DB.get_all_elements_from_database("particles_by_label/item")[0]
    #     for atom_count in atom_counts:
    #         label = atom_count.find("first").text
    #         if label not in entry_container:
    #             continue
    #         count = atom_count.find("second/count").text
    #         entry_container[label] = int(count)
    #     return True

    def fetch_XML_label_stats_info(self, fpath, entry):
        fname = ntpath.basename(fpath)
        classifier_DB = self.prepare_PALSE_database(fname)
        if not classifier_DB:
            return False
        labels = classifier_DB.get_all_elements_from_database("particles_by_label/item")[0]
        for label in labels:
            label_str = label.find("first").text
            if  label_str in entry.cdr_labels:
                entry.hierarchical_data_nb_atoms_by_cdr[label_str] = int(label.find("second/count").text)
        return True

    # @profile
    def fetch_entry(self):
        entry = Entry()
        filepaths = glob.glob("%s/%s%s" % (self.current_result_dir, 
                                          self.intervor_base_file_name, self.xml_files_glob))
        if not self.is_valid_entry(filepaths):
            return None
        entry.pdb_id = self.current_result_dir[-6:]
        ##       
        check_area_values = {}
        check_nb_part_values = {}

        self.fetch_global_info(entry)

        if (self.atomic_level_volume_stats):
            ret = self.fetch_XML_packing_info(self.vorshell_packing_file_name_ig, self.vorshell_packing_file_name_ag, entry)
            if not ret and not self.allow_incomplete_data:
                return None

            # ATT: MUST be run after fetch_XML_packing info
            ret = self.fetch_XML_volume_info(self.vorlume_file_name, entry)
            if not ret and not self.allow_incomplete_data:
                return None

        else:
            # One file per interface independently from each other (AgIG, AgH_CDR, AgL_CDR, ...)
            for fpath in filepaths:
                #p = Process(target=self.fetch_XML_interface_info, args=(fpath, entry, check_nb_part_values))
                #p.start()
                #p.join()
                 ret = self.fetch_XML_interface_info(fpath, entry, check_nb_part_values)
                 if not ret and not self.allow_incomplete_data:
                    return None

            ret = self.fetch_XML_interface_BSA(self.intervor_bsa_file_name, entry, check_area_values)
            if not ret and not self.allow_incomplete_data:
                return None

            ret = self.fetch_XML_shelling_info(self.vorshell_file_name, entry, entry.cdr_shelling_order_at_interface)
            if not ret and not self.allow_incomplete_data:
                return None

            # ret = self.fetch_XML_nb_cdr_atoms_info(self.label_stats_file_name, entry.hierarchical_data_nb_atoms_by_cdr)
            # if not ret and not self.allow_incomplete_data:
            #     return None

            ret = self.fetch_XML_frontiers_lengths_info(self.frontiers_lengths_at_interface_file_name, 
                                                        entry.frontiers_between_cdr_lengths_at_interface)
            if not ret and not self.allow_incomplete_data:
                return None

            ret = self.fetch_XML_frontiers_lengths_info(self.frontiers_lengths_file_name, 
                                                        entry.frontiers_between_cdr_lengths)
            if not ret and not self.allow_incomplete_data:
                return None

            #p = Process(target=self.fetch_XML_label_stats_info, args=(self.label_stats_file_name, entry))
            #p.start()
            #p.join()
            ret = self.fetch_XML_label_stats_info(self.label_stats_file_name, 
                                                 entry)
            if not ret and not self.allow_incomplete_data:
                return None

            # Check that the number of particles and the BSA add well between 
            # hierarchical labels 
            self.check_hierarchical_data_consistency(check_area_values)
            self.check_hierarchical_data_consistency(check_nb_part_values)
        
        return entry
        
    def __str__(self, params_only = False):
        ret = "## IGAg_data_collector object:\n" + \
              "  # Parameters:" + \
              "    Results directory: %s\n"                             % self.res_dir_name + \
              "    Results sub-directories prefix: %s\n"                % self.res_subdir_prefix + \
              "    Current directory: %s\n"                             % self.current_result_dir + \
              "    Intervor base file name: %s\n"                       % self.intervor_base_file_name + \
              "    Intervor BSA file name: %s\n"                        % self.intervor_bsa_file_name + \
              "    Vorshell at interface file name: %s\n"               % self.vorshell_file_name + \
              "    Vorshell_Packing file name IG side: %s\n"                     % self.vorshell_packing_file_name_ig + \
              "    Vorshell_Packing file name Ag side: %s\n"                     % self.vorshell_packing_file_name_ag + \
              "    Vorlume file name: %s\n"                             % self.vorlume_file_name + \
              "    Frontiers lengths at interface file name: %s\n"      % self.frontiers_lengths_at_interface_file_name + \
              "    Frontiers lengths file name: %s\n"                   % self.frontiers_lengths_file_name + \
              "    All paths: %s\n"                                     % self.dir_paths + \
              "    XML file glob regexp: %s\n"                          % self.xml_files_glob + \
              "    Allow incomplete data: %s\n"                         % self.allow_incomplete_data + \
              "    Label regexp: %s\n"                                  % self.label_re.pattern + \
              "  # End parameters\n"
        if not params_only:
            ret += "# Dataset: \n%s"                                    % self.dataset + \
                   "# End dataset\n"
        return ret
