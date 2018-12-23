# -*- coding: utf-8 -*-
"""
Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
All rights reserved.

This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
to use this file for non-commercial research purposes only.
This file remains at your institution and is not published, distributed, 
or otherwise transferred or made available to other than institution employees
and students involved in research under your supervision.

NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).

This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
and fitness for a particular purpose are disclaimed.

You should have received a copy of the license along with SBL (see LICENSE.txt). 
If not, see <http://sbl.inria.fr/license>

Author(s)     : Romain Tetley <romaintetley@gmail.com> 
                Frederic Cazals <Frederic.Cazals@inria.fr>
"""

import re  #regular expressions
import string 
import sys #misc system
import os
import numpy
import itertools
from SBL import PALSE
from PALSE import *
from SBL import DB_hit_manager
from DB_hit_manager import *
from SBL import HMMER_Wrapper
import SBL
from HMMER_Wrapper import *
from hit_filters import *
#from progressbar import ProgressBar

#map taken from the internet
to_one_letter_code= {
     'ALA':'A', 'VAL':'V', 'PHE':'F', 'PRO':'P', 'MET':'M',
     'ILE':'I', 'LEU':'L', 'ASP':'D', 'GLU':'E', 'LYS':'K',
     'ARG':'R', 'SER':'S', 'THR':'T', 'TYR':'Y', 'HIS':'H',
     'CYS':'C', 'ASN':'N', 'GLN':'Q', 'TRP':'W', 'GLY':'G',
     '2AS':'D', '3AH':'H', '5HP':'E', 'ACL':'R', 'AIB':'A',
     'ALM':'A', 'ALO':'T', 'ALY':'K', 'ARM':'R', 'ASA':'D',
     'ASB':'D', 'ASK':'D', 'ASL':'D', 'ASQ':'D', 'AYA':'A',
     'BCS':'C', 'BHD':'D', 'BMT':'T', 'BNN':'A', 'BUC':'C',
     'BUG':'L', 'C5C':'C', 'C6C':'C', 'CCS':'C', 'CEA':'C',
     'CHG':'A', 'CLE':'L', 'CME':'C', 'CSD':'A', 'CSO':'C',
     'CSP':'C', 'CSS':'C', 'CSW':'C', 'CXM':'M', 'CY1':'C',
     'CY3':'C', 'CYG':'C', 'CYM':'C', 'CYQ':'C', 'DAH':'F',
     'DAL':'A', 'DAR':'R', 'DAS':'D', 'DCY':'C', 'DGL':'E',
     'DGN':'Q', 'DHA':'A', 'DHI':'H', 'DIL':'I', 'DIV':'V',
     'DLE':'L', 'DLY':'K', 'DNP':'A', 'DPN':'F', 'DPR':'P',
     'DSN':'S', 'DSP':'D', 'DTH':'T', 'DTR':'W', 'DTY':'Y',
     'DVA':'V', 'EFC':'C', 'FLA':'A', 'FME':'M', 'GGL':'E',
     'GLZ':'G', 'GMA':'E', 'GSC':'G', 'HAC':'A', 'HAR':'R',
     'HIC':'H', 'HIP':'H', 'HMR':'R', 'HPQ':'F', 'HTR':'W',
     'HYP':'P', 'IIL':'I', 'IYR':'Y', 'KCX':'K', 'LLP':'K',
     'LLY':'K', 'LTR':'W', 'LYM':'K', 'LYZ':'K', 'MAA':'A',
     'MEN':'N', 'MHS':'H', 'MIS':'S', 'MLE':'L', 'MPQ':'G',
     'MSA':'G', 'MSE':'M', 'MVA':'V', 'NEM':'H', 'NEP':'H',
     'NLE':'L', 'NLN':'L', 'NLP':'L', 'NMC':'G', 'OAS':'S',
     'OCS':'C', 'OMT':'M', 'PAQ':'Y', 'PCA':'E', 'PEC':'C',
     'PHI':'F', 'PHL':'F', 'PR3':'C', 'PRR':'A', 'PTR':'Y',
     'SAC':'S', 'SAR':'G', 'SCH':'C', 'SCS':'C', 'SCY':'C',
     'SEL':'S', 'SEP':'S', 'SET':'S', 'SHC':'C', 'SHR':'K',
     'SOC':'C', 'STY':'Y', 'SVA':'S', 'TIH':'A', 'TPL':'W',
     'TPO':'T', 'TPQ':'A', 'TRG':'K', 'TRO':'W', 'TYB':'Y',
     'TYQ':'Y', 'TYS':'Y', 'TYY':'Y', 'AGM':'R', 'GL3':'G',
     'SMC':'C', 'ASX':'B', 'CGU':'E', 'CSX':'C', 'GLX':'Z',
     'UNK':'X', 'NAG' : 'X', 'FUC':'X', 'FUL':'X', 'BMA':'X'
}



#A class to record the structural information computed by the Rigid blocks package
#Each residue is assigned a domain and a lrmsd threshold
class Structure_map:

    def __init__(self, name, fasta_range, fasta=""):
        self.structure_name = name
        self.__fasta__ = fasta
        self.__motif_residues__ = dict()
        self.__range__ = fasta_range
        
    def add_residue(self, resid, resname, domain, r_threshold):

        #The residue has already been added
        if resid in self.__motif_residues__:
            name, domain, threshold = self.__motif_residues__[resid]

            #Check if the new threshold is better, and update 
            if r_threshold < threshold:
                self.__motif_residues__[resid] = (name, domain, r_threshold)

        #The residue has not yet been added
        else:
            self.__motif_residues__[resid] = (to_one_letter_code[resname], domain, r_threshold)

    def __get_resids_below_threshold__(self, threshold, domain):

        recorded_resids = []

        for resid in self.__motif_residues__:
            r_name, r_domain, r_threshold = self.__motif_residues__[resid]
            #if the residue is below the given treshold and in the given domain, recover it
            if (r_threshold <= threshold and (r_domain == domain or domain == "ALL")):
                recorded_resids.append(resid)
        return sorted(recorded_resids)

    #Build the string for the alignments
    def create_formatted_string(self, threshold, domains):        

        partner_string = ""
        resids = []
        #First get all the resids below the given threshold and in the given domains
        for domain in domains:
            resids += self.__get_resids_below_threshold__(threshold, domain)

        #If there aren't any, return the empty string
        if not resids:
            return ""
        
        #The full chain represented as resids
        full_chain = range(self.__range__[0], self.__range__[1]) 

        for resid in full_chain:
            #if the resid is in the recovered set, add it to the string 
            if resid in resids:
                name, domain, threshold = self.__motif_residues__[resid]
                partner_string += name
            #otherwise add a gap
            else:
                partner_string += "-"

        return partner_string

class Sequence_analyzer:

    # Some of these dir names are kept for backward compatibility, will remove them later
    __dir_line_re__ = re.compile(".*(sbl-rigid-blocks|sbl-structural-motifs-rigid|sbl-structural-motifs-rigid-kpax|sbl-structural-motifs-chains-kpax|sbl-structural-motifs-chains-apurva)(.*)-(pdb-file)(\w+(-\w+)?)-(pdb-file)(\w+(-\w+)?)$")
    __hmm_re__ = re.compile("([A-Z0-9]+)_([A-Z0-9]+)\.res")
    __name_line_re__ = re.compile(">([\w\.-]+)\s+(-?\d+)\s+(\d+)")
    __fasta_line_re__ = re.compile("^[A-Za-z]+")

    def __init__(self, uniprot_fasta_dir, uniprot_dir, ncbi_dir, muscle, num_cores = 4, res_directory = "", fasta_file_path = "", output_directory = ""):

        #The directory in which the fasta Uniprot DB is stored
        self.__uniprot_fasta_dir__ = uniprot_fasta_dir

        #The directory in which the sqlite uniprot DB is stored
        self.__uniprot_dir__ = uniprot_dir

        #The directory in which the NCBI taxonomy DB is stored
        self.__ncbi_dir__ = ncbi_dir

        #The aligner algorithm to use
        self.__aligner__ = "clustal"
        if muscle:
            self.__aligner__ = "muscle"

        #The number of cores on which parallel computation will take place
        self.__num_cores__ = num_cores

        # the structures (indexed by their names)
        self.__structures__ = dict()

        # the fasta sequences (indexed by their names)
        self.__fasta__ = dict()

        # the resid ranges (not all start from 1)
        self.__ranges__ = dict()

        #output directory
        self.__output_directory__ = output_directory

        #directory containing rigid blocks resutls
        self.__res_directory__ = res_directory

        #the names of the structures
        self.__partner_names__ = set()

        #parse the fasta file
        if fasta_file_path:
            self.__parse_fasta_file__(fasta_file_path)
        
        #get the rigid blocks data
        self.__get_data__()

        #initialize hits
        self.__all_hits__ = set()
        self.__ccII_hits__ = set()
        self.__cII_hits__ = set()

        #instance variable to keep track of processed hits (to optimize computation times)
        self.__processed_hits__ = dict()

    def __parse_fasta_file__(self, fasta_file_path):
        fasta_file = open(fasta_file_path)
        name = ""
        for line in fasta_file:
            name_line = self.__name_line_re__.search(line)
            fasta_line = self.__fasta_line_re__.search(line)

            #read the current name with a range
            if name_line:
                name = name_line.group(1)
                self.__ranges__[name] = [int(name_line.group(2)), int(name_line.group(3))]

            elif fasta_line:

                #The current sequence doesn't have a name!
                if not name:
                    print "Fasta formatting error: please provide a name and a resid range for each sequence..."
                    exit(0)

                #Duplicate name!
                if name in self.__partner_names__:
                    print "Fasta formatting error: multiple occurences for %s..." % name
                    exit(0)

                #add the fasta sequence (with the corresponding name as index)
                self.__partner_names__.add(name)
                self.__structures__[name] = Structure_map(name, self.__ranges__[name], line)
                self.__fasta__[name] = line
                    
                name = ""

        fasta_file.close()

    def __get_data__(self):

        for dir in os.walk(self.__res_directory__):
            d = self.__dir_line_re__.search(dir[0])
            if(d):
                partner_one = d.group(4)
                partner_two = d.group(7)
                #For each comparison, update the structures (with the residue thresholds, etc...)
                if partner_one in self.__partner_names__ and partner_two in self.__partner_names__:
                    self.__update_structures__(d.group(4), d.group(7), dir[0])

    def __add_residues_to_structure__(self, data_base, residues, structure, threshold):
        for residue in residues:
            resname = data_base.get_all_data_values_from_root("residue_name", residue)
            resid = data_base.get_all_data_values_from_root("residue_sequence_number", residue, int)
            domain = data_base.get_all_data_values_from_root("annotations/Domain", residue)
            self.__structures__[structure].add_residue(resid[0], resname[0], domain[0], threshold)

    def __update_structures__(self, struct_one, struct_two, res_dir):

        #Check that the partners have an associated structure, if not, create one
        if struct_one not in self.__structures__:
            self.__structures__[struct_one] = Structure_map(struct_one)
        if struct_two not in self.__structures__:
            self.__structures__[struct_two] = Structure_map(struct_two)

        #The directory to parse the results
        data_base = PALSE_xml_DB()
        data_base.load_from_directory(res_dir, ".*__persistent_motifs.xml")

        #XRT: TEMPORARY WORKAROUND TO THE CASE WHEN THERE ARE NO MOTIFS
        elements = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_elements_from_database("*"))
        if len(elements) == 3:
            return
        
        # Get the full alignment lRMSD
        reference_lrmsd = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_data_values_from_database("reference_lrmsd", float))
        # Load the motifs 
        persistent_motifs = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_elements_from_database("persistent_motif"))

        for pm in persistent_motifs:
            lrmsd = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_data_values_from_elements([pm], "lrmsd", float))
            ratio = lrmsd[0] / reference_lrmsd[0]
            residues_one = data_base.get_all_elements_from_root("first_motif_atoms/coordinates/item/atom[atom_name='CA']", pm) #("first_motif_atoms/item", pm)
            residues_two = data_base.get_all_elements_from_root("second_motif_atoms/coordinates/item/atom[atom_name='CA']", pm) #("second_motif_atoms/item", pm)
            self.__add_residues_to_structure__(data_base, residues_one, struct_one, ratio)
            self.__add_residues_to_structure__(data_base, residues_two, struct_two, ratio)
            
    def __dump_results__(self, results, dump_filename):

        dump_file = open(dump_filename, "w")
        for hit in results:
            dump_file.write("%s\n" % hit.accession)
            
    def __parse_pre_processed_hmms__(self, hmm_filename):
        hmm = HMM()
        hmm.parse(hmm_filename)
        return hmm

    def run_plain_HMM(self, bootstrap_iterations=0): 

        #first get the involved partners
        involved_partners = []
        sequences = dict()
        for partner in self.__fasta__:
            sequences[partner] = self.__fasta__[partner]
            involved_partners.append(partner)

        #Create a signature
        signature = "_".join(involved_partners)

        #Run the HMM
        hmm = HMM("%s_plain_HMM" % (signature), sequences, self.__uniprot_fasta_dir__, self.__output_directory__, self.__aligner__, self.__num_cores__)
        hmm.run()

        self.__post_processing__(hmm, sequences, bootstrap_iterations, "_plain_HMM")

    def run_step_two(self, threshold, post_processing=True, domains=["ALL"], bootstrap_iterations=0): 

        #first get the involved partners
        sequences = dict()
        involved_partners = []
        for partner in self.__structures__:
            partner_string =  self.__structures__[partner].create_formatted_string(threshold, domains)
            if not partner_string: continue
            sequences[partner] = self.__fasta__[partner]
            sequences["%s_motifs" % partner] = partner_string
            involved_partners.append(partner)

        #if there aren't any exit
        if not involved_partners:
            print "Couldn't find a set of motifs with the corresponding criterion (%s, %s)" % (threshold, ",".join(domains))
            sys.exit(0)

        #otherwise create a signature for the HMM and run it 
        signature = "_".join(involved_partners)
        hmm = HMM("%s" % (signature), sequences, self.__uniprot_fasta_dir__, self.__output_directory__, self.__aligner__, self.__num_cores__)
        hmm.run()

        if post_processing:
            self.__post_processing__(hmm, sequences, bootstrap_iterations)

    def run_step_three(self, hmm_filename):
        hmm = self.__parse_pre_processed_hmms__(hmm_filename)
        self.__post_processing__(hmm, [], 0)

    def __bootstrap__(self, signature, hits_manager, sequences, bootstrap_iterations, added_suffix=""):

        #Get class II candidates which have an e value below 0.01
        cIIf = Class_II_E_value_filter(0.01)
        class_II_hits = hits_manager.get_filtered_hits(cIIf)
            
        #we need a dictionary of e_values
        e_values_dict = dict()
        
        #Do the specified amount of iterations
        for i in range(0, bootstrap_iterations):

            for hit in class_II_hits:

                #hit information
                name = hit.taxonomy["species"]
                accession = hit.accession
                e_value = hit.e_value
                seq = hit.annotated_sequence

                #if this is a new accession code:
                if accession not in self.__processed_hits__:
                    #store the current hit
                    self.__processed_hits__[accession] = hit
                    
                #if the current species is unrepresented, add its sequence for the bootstrap procedure    
                if name not in sequences:
                    sequences[name] = seq.fasta_seq
                    e_values_dict[name] = e_value
                        
                #if we have a better candidate for the current species (better e-value)
                #change its current sequence
                elif e_value < e_values_dict[name]:
                    sequences[name] = seq.fasta_seq
                    e_values_dict[name] = e_value


            #create and a new HMM
            bootstrap_hmm = HMM("%s_bootstrap_%s" % (signature, i+1), sequences, self.__uniprot_fasta_dir__, self.__output_directory__, self.__aligner__, self.__num_cores__)
            bootstrap_hmm.run()
            accession_codes = bootstrap_hmm.get_results_with_e_value(10)

            #some hits have already been annotated, no need to re-compute
            unprocessed = dict()
            processed = []
            for accession in accession_codes:
                #if the accession code is new, add it to the list for which we need to compute annotations
                if accession not in self.__processed_hits__:
                    # we want to save the e value (accesion codes is a dict)
                    unprocessed[accession] = accession_codes[accession]
                #otherwise recover the already annotated hit in a different list
                else:
                    processed.append(self.__processed_hits__[accession])

            #initializing the hits manager annotates the hits
            hits_manager = Hits_manager(unprocessed, self.__uniprot_dir__, self.__ncbi_dir__, self.__num_cores__)

            #recover new class II hits which have e-value < 0.01 (see filters)
            class_II_hits = hits_manager.get_filtered_hits(cIIf)

            #add the already processed hits
            for hit in processed:
                hits_manager.add_hit(hit)

            #save all the found hits for this HMM
            self.__save_hits__(hits_manager, "%s_bootstrap_%s" % (added_suffix, i+1))

    def __save_hits__(self, hits_manager, suffix = ""):

        self.__all_hits__ = set()
        self.__ccII_hits__ = set()
        self.__cII_hits__ = set()

        chordata_cIIf = Chordata_Class_II_hit_filter()
        cIIf = Class_II_hit_filter()
        
        all_hits = hits_manager.get_hits()
        chordata_class_II_hits = hits_manager.get_filtered_hits(chordata_cIIf)
        class_II_hits = hits_manager.get_filtered_hits(cIIf) 

        for hit in all_hits:
            if hit.accession not in self.__processed_hits__: 
                self.__processed_hits__[hit.accession] = hit
            self.__all_hits__.add(hit)
            
        for hit in chordata_class_II_hits:
            self.__ccII_hits__.add(hit)

        for hit in class_II_hits:
            self.__cII_hits__.add(hit)

        
        if self.__output_directory__:
            self.__dump_results__(self.__all_hits__, "%s/sbl-FunChaT-all_hits%s.txt" % (self.__output_directory__, suffix))
            self.__dump_results__(self.__ccII_hits__, "%s/sbl-FunChaT-filtered_hits_chordata_cII%s.txt" % (self.__output_directory__, suffix))
            self.__dump_results__(self.__cII_hits__, "%s/sbl-FunChaT-filtered_hits_cII%s.txt" % (self.__output_directory__, suffix))
        else:
            self.__dump_results__(self.__all_hits__, "sbl-FunChaT-all_hits.txt%s" % suffix)
            self.__dump_results__(self.__ccII_hits__, "sbl-FunChaT-filtered_hits_chordata_cII%s.txt" % suffix)
            self.__dump_results__(self.__cII_hits__, "sbl-FunChaT-filtered_hits_cII.txt%s" % suffix)


    def __post_processing__(self, hmm, sequences, bootstrap_iterations, added_suffix=""):

        
        hits_manager = Hits_manager(hmm.get_results_with_e_value(10), self.__uniprot_dir__, self.__ncbi_dir__, self.__num_cores__)
        self.__save_hits__(hits_manager, added_suffix)
        
        if bootstrap_iterations:
            self.__bootstrap__(hmm.signature, hits_manager, sequences, bootstrap_iterations, added_suffix)
        
