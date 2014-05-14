#! /usr/bin/python

from __future__ import division
import sys
from PALSE import *
import re
import glob
#import numpy as np
#import matplotlib.pyplot as plt
import ntpath
#import math
#import colorsys


class Entry:
    """
    Contains the information for one complex from the output of 
    STRIM + intervor-IGAgW-fine-grained-atomic.
    """
    def __init__(self):
        self.pdb_id = ""
        # can be used for filtering / marginalising
        self.categories = {
            "species": "",
            "ag_type": "",
            "vh_family": "",
            "vl_family": "",
            "jh_gene": "",
            "jl_gene": ""
        }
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
        self.hierarchical_data_area = {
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
        self.hierarchical_data_atom_nb = {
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
       
        
    # Return a list with a meaningfull ordering from the 
    # internal dictionary representation
    def hierachical_data_ordered_list(self, data):
        res = []
        for lab in self.hierarchical_labels:
            res.append(data[lab])
        return res

    def __str__(self):
        res = ["## Entry Object\nID: %s\n# Categories" % self.pdb_id]
        for cat in self.categories:
            res.append(cat + ": " + self.categories[cat])
        res.append("# Global_data")
        for gd in self.global_data:
            res.append(gd + ": " + str(self.global_data[gd]))
        res.append("# hierachical_data_area")
        for hl in self.hierarchical_labels:
            res.append(hl + ": " + str(self.hierarchical_data_area[hl]))
        res.append("\n")
        res.append("# hierachical_data_atom_nb")
        for hl in self.hierarchical_labels:
            res.append(hl + ": " + str(self.hierarchical_data_atom_nb[hl]))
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
            "vh_family": set(),
            "vl_family": set(),
            "jh_gene": set(),
            "jl_gene": set()
        }
        self.entries = []
        
    def update_from_entry(self, entry):
        for cat in self.categories:
            self.categories[cat].add(entry.categories[cat])
        self.entries.append(entry)

    def __str__(self):
        res = ["## Dataset Object\n# Categories:"]
        for cat in self.categories:
            res.append(cat + ": " + str(list(self.categories[cat])))
        res.append("# Entries")
        for e in self.entries:
            res.append(str(e))
        res.append("\n")
        return "\n".join(res)


class Igag_data_collector:
    def __init__(self, side = "IG", rdn = "STRIM_results", 
                 rsp = "results_IMGT-",
                 bfn = "intervor-IGAgW-fine-grained-atomic__",
                 xfg = "Ag*-interfaces.xml"):
        accepted_sides = ("IG", "Ag", "both")
        if side not in accepted_sides:
            sys.exit("Error: side parameter only accepts values %s" % accepted_sides)
        self.interface_side = side
        self.res_dir_name = rdn
        self.res_subdir_prefix = rsp
        self.base_file_name = bfn
        self.dir_paths = glob.glob(self.res_dir_name + "/" + \
                                   self.res_subdir_prefix + "*")
        self.xml_files_glob = xfg
        self.label_re = re.compile(self.base_file_name + "([^-]+)")
        self.dataset = Dataset()
        self.current_result_dir = ""

    def fill_dataset(self):
        for result_dir in self.dir_paths:
            # DEBUG
            # print(result_dir)
            self.current_result_dir = result_dir
            try:
                entry = self.fetch_entry()
            # exception from self.fetch_global_info()
            except IndexError as e:
                print("    %s: missing data (%s)" % (result_dir, e))
                continue
            if entry:
                self.dataset.update_from_entry(entry)

    def is_valid_entry(self, filepaths):
        if len(filepaths) == 0:
            print("    %s: Empty interface" % self.current_result_dir)
            return False
        # no contact with the Fab? Discard, probably non-specific contact
        if not (("%s/%sAgH_CDR-interfaces.xml" % (self.current_result_dir, self.base_file_name)) in filepaths or \
                ("%s/%sAgL_CDR-interfaces.xml" % (self.current_result_dir, self.base_file_name)) in filepaths or \
                ("%s/%sAgH_FR-interfaces.xml" % (self.current_result_dir, self.base_file_name)) in filepaths or \
                ("%s/%sAgL_FR-interfaces.xml" % (self.current_result_dir, self.base_file_name)) in filepaths):
            print("    %s: No Fab" % self.current_result_dir)
            return False
        return True

    # only get mouse and human data. Aggregate the rest
    def _clean_species(self, name):
        ln = name.lower()
        if re.match("\s*mus\s+musculus", ln):
            return "Mouse"
        if re.match("\s*homo\s+sapiens", ln):
            return "Human"
        return "Other"

    # transforms a V-gene name and allele into its family
    # IGKV12-44*01 -> IGKV12
    def _get_family_from_gene_name(self, name):
        return re.match("^([A-Z0-9]+)", name).group(1)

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
            entry.categories["vh_family"] = self._get_family_from_gene_name(HVJ_allele[0])
            entry.categories["jh_gene"] = HVJ_allele[1]
            LVJ_allele = fh.readline().strip().split(" ")
            entry.categories["vl_family"] = self._get_family_from_gene_name(LVJ_allele[0])
            entry.categories["jl_gene"] = LVJ_allele[1]
            hcdr_lengths = map(int, fh.readline().strip().split())
            entry.global_data["hcdr1_length"] = hcdr_lengths[0]
            entry.global_data["hcdr2_length"] = hcdr_lengths[1]
            entry.global_data["hcdr3_length"] = hcdr_lengths[2]
            lcdr_lengths = map(int, fh.readline().strip().split())
            entry.global_data["lcdr1_length"] = lcdr_lengths[0]
            entry.global_data["lcdr2_length"] = lcdr_lengths[1]
            entry.global_data["lcdr3_length"] = lcdr_lengths[2]
            entry.global_data["ag_size"] = int(fh.readline().strip())

    # Check that the values between labels are consistent
    def check_hierarchical_data_consistency(self, check_values):
        # DEBUG
        # print("Checking sums...")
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
            if elt == "AgH_CDR1" or elt == "AgH_CDR2" or elt == "AgH_CDR3":
                sum_cdrh += check_values[elt]
            elif elt == "AgL_CDR1" or elt == "AgL_CDR2" or elt == "AgL_CDR3":
                sum_cdrl += check_values[elt]
            if elt == "AgH_FR1" or elt == "AgH_FR2" or elt == "AgH_FR3" or elt == "AgH_FR4":
                sum_frh += check_values[elt]
            elif elt == "AgL_FR1" or elt == "AgL_FR2" or elt == "AgL_FR3" or elt == "AgL_FR4":
                sum_frl += check_values[elt]

        # consistency for the sum of CDR + FR by chain
        if "AgH_OTHER" in check_values:
            sumh = sum_cdrh + sum_frh + check_values["AgH_OTHER"]
        else:
            sumh = sum_cdrh + sum_frh
        if "AgL_OTHER" in check_values:
            suml = sum_cdrl + sum_frl + check_values["AgL_OTHER"]
        else:
            suml = sum_cdrl + sum_frl

        # consistency for the sum of H and L
        sumig = sumh + suml
    
        if "AgH_CDR" in check_values:
            if(abs(sum_cdrh - check_values["AgH_CDR"]) > prec):
                print("@AgH_CDR")
                print(sum_cdrh, check_values["AgH_CDR"])
        if "AgL_CDR" in check_values:
            if(abs(sum_cdrl - check_values["AgL_CDR"]) > prec):
                print("@AgL_CDR")
                print(sum_cdrl, check_values["AgL_CDR"])
        if "AgH_FR" in check_values:
            if(abs(sum_frh - check_values["AgH_FR"]) > prec):
                print("@AgH_FR")
                print(sum_frh, check_values["AgH_FR"])
        if "AgL_FR" in check_values:
            if(abs(sum_frl - check_values["AgL_FR"]) > prec):
                print("@AgL_FR")
                print(sum_frl, check_values["AgL_FR"])
        if "AgH" in check_values:
            if(abs(sumh - check_values["AgH"]) > prec):
                print("@AgH")
                print(sumh, check_values["AgH"])
        if "AgL" in check_values:
            if(abs(suml - check_values["AgL"]) > prec):
                print("@AgL")
                print(suml, check_values["AgL"])
        if "AgIG" in check_values:
            if(abs(sumig - check_values["AgIG"]) > prec):
                print("@AgIG")
                print(sumig, check_values["AgIG"])
        # DEBUG
        # print("Done")
        
    def fetch_XML_info(self, fpath, entry, check_area_values, check_nb_part_values):
        fname = ntpath.basename(fpath) 
        cplx_name = self.label_re.match(fname).group(1) # e.g. AgH_CDR1 
        ig_side_name = cplx_name[2:] # e.g H_CDR1 

        # prepare the database
        intervor_interf_DB = PALSE_xml_DB()
        # temporary disabing of PALSE output on stdout
        tmp = sys.stdout
        sys.stdout = open("/dev/null", "w")
        intervor_interf_DB.load_from_directory(self.current_result_dir, fname)
        sys.stdout.close()
        sys.stdout = tmp
        if len(intervor_interf_DB.database) == 0: # empty file
            print("    File %s was empty" % fname)
            return

        # prepare the tag names to be searched
        # if there is only a mediated interface
        name_med = "AgW-" + ig_side_name + "W"
        # if there is a bicolor or a (bicolor + mediated interface = tricolor) interface
        name_bi_or_tri = cplx_name + "W"
        # used to retrieve info from the XML files
        name = name_bi_or_tri
        # Used to group the values found into groups (HCDR, FR, ...)
        disp_name = name.replace("W-", "").replace("W", "") 

        # Try to find a tricolor interface, if not search for a 
        # mediated interface if still not, exit (comimg from PALSE)
        # temporarily disable PALSE output on stdout
        tmp = sys.stdout
        sys.stdout = open("/dev/null", "w")
        try:
            dummy = intervor_interf_DB.get_leftmost_data_values_from_database(
                "%s_interface_output" % name)
        except SystemExit:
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
        
        # if self.interface_side = IG, the first partner can be {H,L}CDR{1,2,3}
        if (self.interface_side == "IG" and first_partner != "Ag") or \
           (self.interface_side == "Ag" and first_partner == "Ag"):
            total_area = intervor_interf_DB.get_leftmost_data_values_from_database_as_float(
                "buried_surface_area_first_partner")[0]
            nb_particles = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_first_partner" % (name, name))[0]
        elif (self.interface_side == "IG" and first_partner == "Ag") or \
             (self.interface_side == "Ag" and first_partner != "Ag"):
            total_area = intervor_interf_DB.get_leftmost_data_values_from_database_as_float(
                "buried_surface_area_second_partner")[0]
            nb_particles = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_second_partner" % (name, name))[0]
        elif self.interface_side_side == "both":
            total_area = intervor_interf_DB.get_leftmost_data_values_from_database_as_float(
                "buried_surface_area_second_partner")[0] + \
                intervor_interf_DB.get_leftmost_data_values_from_database_as_float(
                    "buried_surface_area_first_partner")[0]
            nb_particles = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_second_partner" % (name, name))[0] + \
                intervor_interf_DB.get_leftmost_data_values_from_database_as_integer(
                    "%s_interface_output/%s_interface_statistics/number_of_particles_of_first_partner" % (name, name))[0]
        else: 
            sys.exit("WHAT?!?!?!")
        

        # used later to check that area values are consistent
        check_area_values[disp_name] = total_area
        check_nb_part_values[disp_name] = nb_particles

        # record data
        entry.hierarchical_data_area[disp_name] = total_area
        entry.hierarchical_data_atom_nb[disp_name] = nb_particles

        ### mediator statistics
        if (cplx_name == "AgIG"): # only for the whole complex
            nb_med_part = intervor_interf_DB.get_leftmost_data_values_from_database_as_integer(
                "%s_interface_output/%s_interface_statistics/number_of_particles_of_mediator" % (name, name))
            entry.global_data["mediator_mol_nb"] = nb_med_part[0]
   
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
            entry.global_data["sidechain_proportion"] = sidechain_prop
        
    def fetch_entry(self):
        entry = Entry()
        filepaths = glob.glob("%s/%s%s" % (self.current_result_dir, 
                                          self.base_file_name, self.xml_files_glob))
        if not self.is_valid_entry(filepaths):
            return
        entry.pdb_id = self.current_result_dir[-6:]
        check_area_values = {}
        check_nb_part_values = {}

        self.fetch_global_info(entry)
        for fpath in filepaths:
            self.fetch_XML_info(fpath, entry, check_area_values, check_nb_part_values)
            
        if self.interface_side == "IG":
            self.check_hierarchical_data_consistency(check_area_values)
            self.check_hierarchical_data_consistency(check_nb_part_values)
        return entry
        
 
        



