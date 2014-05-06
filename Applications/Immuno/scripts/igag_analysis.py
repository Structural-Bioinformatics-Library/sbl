#! /usr/bin/python

from __future__ import division
import sys
from PALSE import *
import re
import glob
import numpy as np
import matplotlib.pyplot as plt
import ntpath
import math
import colorsys


class Entry:
    """
    Contains the information for one complex from the output of 
    STRIM + intervor-IGAgW-fine-grained-atomic.
    """
    def __init__(self):
        self.pdb_id = ""
        self.categories = {
            "species": "",
            "ag_types": [],
            "vh_family": "",
            "vl_family": "",
            "jh_gene": "",
            "jl_gene": ""
        }
        self.hierarchical_data = {
            "AgIG": 0, 
            "AgH": 0,
            "AgH_CDR": 0,
            "AgH_CDR1": 0,
            "AgH_CDR2": 0,
            "AgH_CDR3": 0,
            "AgH_FR": 0,
            "AgH_FR1": 0,
            "AgH_FR2": 0,
            "AgH_FR3": 0,
            "AgH_FR4": 0,
            "AgH_OTHER": 0,
            "AgL": 0,
            "AgL_CDR": 0,
            "AgL_CDR1": 0,
            "AgL_CDR2": 0,
            "AgL_CDR3": 0,
            "AgL_FR": 0,
            "AgL_FR1": 0,
            "AgL_FR2": 0,
            "AgL_FR3": 0,
            "AgL_FR4": 0,
            "AgL_OTHER": 0
        }
        self.hierarchical_labels = [
            "AgIG", "AgH", "AgH_CDR", "AgH_CDR1", 
            "AgH_CDR2", "AgH_CDR3", "AgH_FR", "AgH_FR1", 
            "AgH_FR2", "AgH_FR3", "AgH_FR4", "AgH_OTHER", 
            "AgL", "AgL_CDR", "AgL_CDR1", "AgL_CDR2", 
            "AgL_CDR3", "AgL_FR", "AgL_FR1", "AgL_FR2", 
            "AgL_FR3", "AgL_FR4", "AgL_OTHER"
        ]
        self.global_data = {
            "mediator_mol_nb": 0,
            "sidechain_proportion": 0,
            "ag_size": 0,
            "hcdr1_length": 0,
            "hcdr2_length": 0,
            "hcdr3_length": 0,
            "lcdr1_length": 0,
            "lcdr2_length": 0,
            "lcdr3_length": 0            
        }
        
    # Return a list with a meaningfull ordering from the 
    # internal dictionary representation
    def hierachical_data_ordered(self):
        res = []
        for lab in self.hierarchical_labels:
            res.append(self.hierachical_data[lab])
        return res


class Dataset:
    """
    Contains the entries and the possible categories they 
    fall into which they fall.
    """
    def __init__(self):
        self.species = set()
        self.ag_types = set()
        self.vh_family = set()
        self.vl_family = set()
        self.jh_gene = set()
        self.jl_gene = set()
        self.entries = []


class igag_analyser:
    def __init__(self):
        self.round_precision = 3
        self.round_precision_percent = 1
        self.base_file_name = "intervor-IGAgW-fine-grained-atomic__"
        self.dir_paths = glob.glob("STRIM_results/results_IMGT-*")
        self.label_re = re.compile(self.base_file_name + "([^-]+)")
        self.dataset = Dataset()
        self.current_result_dir = ""

    def fill_dataset(self):
        for result_dir in self.dir_paths:
            self.current_result_dir = result_dir
            self.fetch_entry()

    def is_entry_valid(self, filepaths):
        if len(filepaths) == 0:
            print("%s: Empty interface" % self.current_result_dir)
            return False
        # no contact with the Fab? Discard, probably non-specific contact
        if not (("%s/%sAgH_CDR-interfaces.xml" % (self.current_result_dir, base_file_name)) in filepaths or \
                ("%s/%sAgL_CDR-interfaces.xml" % (self.current_result_dir, base_file_name)) in filepaths or \
                ("%s/%sAgH_FR-interfaces.xml" % (self.current_result_dir, base_file_name)) in filepaths or \
                ("%s/%sAgL_FR-interfaces.xml" % (self.current_result_dir, base_file_name)) in filepaths):
            print("%s: No Fab" % self.current_result_dir)
            return False
        return True

    # messy data strikes again
    def clean_species(self, name):
        if "humanized" in name.lower():
            return "Humanized"
        if "chimeric" in name.lower():
            return "Chimeric"
        return name

    def fetch_global_info(self, entry):
        with open(self.current_result_dir + "/complex_info.txt", "r") as fh:
            entry.categories["ag_types"] = fh.readline().strip().split()
            entry.categories["species"] = self.clean_species(fh.readline().strip())
            HVJ_allele = fh.readline().strip().split(" ")
            entry.categories["hv_family"] = HVJ_allele[0]
            entry.categories["hj_gene"] = HVJ_allele[1]
            LVJ_allele = fh.readline().strip().split(" ")
            entry.categories["lv_family"] = LVJ_allele[0]
            entry.categories["lj_gene"] = LVJ_allele[1]
            hcdr_lengths = map(int, fh.readline().strip().split())
            entry.global_data["hcdr1_length"] = hcdr_length[0]
            entry.global_data["hcdr2_length"] = hcdr_length[1]
            entry.global_data["hcdr3_length"] = hcdr_length[2]
            lcdr_lengths = map(int, fh.readline().strip().split())
            entry.global_data["lcdr1_length"] = lcdr_length[0]
            entry.global_data["lcdr2_length"] = lcdr_length[1]
            entry.global_data["lcdr3_length"] = lcdr_length[2]
            entry.global_data["ag_size"] = int(fh.readline().strip())
        
    # TODO: implement this
    def fetch_hierarchical_info(self, fpath, entry):
        fname = ntpath.basename(fpath) 
        cplx_name = self.name_re.match(fname).group(1) # e.g. AgH_CDR1 
        ig_side_name = cplx_name[2:] # e.g H_CDR1 

        # if there is only a mediated interface
        name_med = "AgW-" + ig_side_name + "W"
        # if there is a bicolor or a (bicolor + mediated interface = tricolor) interface
        name_bi_or_tri = cplx_name + "W"
        name = name_bi_or_tri # used to retrieve info from the XML files
        # Used to group the values found into groups (HCDR, FR, ...)
        disp_name = name.replace("W-", "").replace("W", "") 

        # prepare the database
        intervor_interf_DB = PALSE_xml_DB()
        # temporary disabing of  PALSE output on stdout
        tmp = sys.stdout
        sys.stdout = open("/dev/null", "w")
        intervor_interf_DB.load_from_directory(self.result_dir, fname)
        sys.stdout.close()
        sys.stdout = tmp

        if len(intervor_interf_DB.database) == 0: # empty file
            print("File %s was empty" % fname)
            return

        # Hack to avoid an error when the tag does not have the expect name. 
        # This should be handled with exceptions in PALSE
        # temporarily disable PALSE output on stdout
        tmp = sys.stdout
        sys.stdout = open("/dev/null", "w")
        try:
            first_partner = intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/%s_interface_statistics/first_partner" % (name, name))[0]
        except SystemExit:
            name = name_med
            # DEBUG
            # print("Searching for %s instead" % name)
            disp_name = name.replace("W-", "").replace("W", "")
            # NB: this will exit if this second try did not work. This is the expected 
            # behaviour because every file should have either a tricolor (possibly only 
            # bicolor) or a mediated interface.
            first_partner = intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output/%s_interface_statistics/first_partner" % (name, name))[0]
        sys.stdout.close()
        sys.stdout = tmp
            
        if first_partner == "Ag":
            total_area_w = intervor_interf_DB.get_leftmost_data_values_from_database_as_float(
                "buried_surface_area_second_partner")
            nb_particles_w = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_second_partner" % (name, name))
        else:
            total_area_w = intervor_interf_DB.get_leftmost_data_values_from_database_as_float(
                "buried_surface_area_first_partner")
            nb_particles_w = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_first_partner" % (name, name))
            
        # used to check that values are consistent
        check_values[disp_name] = total_area_w[0]

        # record data
        fill_with_values(data, total_area_w[0], disp_name)

        ### mediator statistics
        if (cplx_name == "AgIG"): # only for the whole complex
            nb_med_part = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_mediator" % (name, name))
            fill_with_values(data, nb_med_part[0], "mediator_mol_nb")
   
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
            sidechain_prop =  sidechain_atom_count/total_atom_count
            fill_with_values(data, sidechain_prop, "sidechain_proportion")
        
    def fetch_entry(self):
        entry = Entry()
        filepaths = glob.glob("%s/%sAg*-interfaces.xml" % (result_dir, self.base_file_name))
        if not self.is_valid_entry(result_dir, filepaths):
            return
        entry.pdb_id = result_dir[-6:]
        self.fetch_global_info(entry)
        for fpath in filepaths:
            self.fetch_hierarchical_info(fpath, entry)
            

        return entry
        
 
        



