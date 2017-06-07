
#! /usr/bin/python

# Aligning interesting blocks found by the RigidBlocks algo
# align_blocks.py -r results_dir -i block_index -d .

import re  #regular expressions
import string 
import sys #misc system
import os
from optparse import OptionParser
from SBL import PALSE
from PALSE import *
import numpy
import itertools
from hmmer import *
from db_statistics import *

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


## Accessing environment variable
##--------------------------------------------------------------------------------
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    


#A class to record the structural information computed by the Rigid blocks package
#Each residue is assigned a domain and a lrmsd threshold
class Structure_map:

    def __init__(self, name):
        self.structure_name = name
        self.__motif_residues__ = dict()

    def add_residue(self, resid, resname, domain, r_threshold):

        if resid in self.__motif_residues__:
            name, domain, threshold = self.__motif_residues__[resid]
            if r_threshold < threshold:
                self.__motif_residues__[resid] = (name, domain, r_threshold)
        else:
            self.__motif_residues__[resid] = (to_one_letter_code[resname], domain, r_threshold)

    def __get_resids_below_threshold__(self, threshold, domain):
        recorded_resids = []
        for resid in self.__motif_residues__:
            r_name, r_domain, r_threshold = self.__motif_residues__[resid]
            if (r_threshold <= threshold and (r_domain == domain or domain == "ALL")):
                recorded_resids.append(resid)
        return sorted(recorded_resids)

    def __create_formatted_string__(self, threshold, domain):        

        partner_string = ""
        resids = self.__get_resids_below_threshold__(threshold, domain)

        if not resids:
            return ""

        full_chain = range(1, len(fasta)) #(min(resids), max(resids) + 1)

        for resid in full_chain:
            if resid in resids:
                name, domain, threshold = self.__motif_residues__[resid]
                partner_string += name
            else:
                partner_string += "-"
        return partner_string

    def create_hmm_alignment_string(self, threshold, domain):
        return self.__create_formatted_string__(threshold, domain)


class Sequence_analyzer:

    __dir_line_re__ = re.compile(".*sbl-rigid-blocks-pdb-f(\w+(-\w+)?)-f(\w+(-\w+)?)$")
    __hmm_re__ = re.compile("([A-Z0-9]+)_([A-Z0-9]+)\.res")
    __name_line_re__ = re.compile(">([\w\.]+)")
    __fasta_line_re__ = re.compile("^[A-Za-z]+")

    def __init__(self, res_directory, fasta_file_path, output_directory = ""):
        self.__structures__ = dict()
        self.__fasta__ = dict()
        self.__hmms__ = dict()
        self.__output_directory__ = output_directory
        self.__res_directory__ = res_directory
        self.__partner_names__ = set()
        self.__parse_fasta_file__(fasta_file_path)
        self.__get_data__()
        self.__uniprot_fasta_dir__ = getenv_or_die("UNIPROT_FASTA_DIR")

    def __parse_fasta_file__(fasta_file_path):
        fasta_file = open(fasta_file_path)
        name = ""
        for line in fasta_file:
            name_line = self.__name_line_re__.search(line)
            fasta_line = self.__fasta_line_re__.search(line)
            
            if name_line:
                name = name_line.group(1)
                
            if fasta_line:

                if not name:
                    print "Fasta formatting error: please provide a name for each sequence..."
                    exit(0)

                if name in self.__partner_names__:
                    print "Fasta formatting error: multiple occurences for %s..." % name
                    exit(0)

                self.__partner_names__.add(name)
                self.__fasta__[name] = line
                name = ""

        fasta_file.close()

    def __get_data__(self):

        for dir in os.walk(self.__res_directory__):
            d = self.__dir_line_re__.search(dir[0])
            if(d):
                partner_one = d.group(1)
                partner_two = d.group(3)
                if partner_one in self.__partner_names__ and partner_two in self.__partner_names__: 
                    self.__update_structures__(d.group(1), d.group(3))

    def __add_residues_to_structure__(self, data_base, residues, structure, threshold):
        for residue in residues:
            resname = data_base.get_all_data_values_from_root("residue_name", residue)
            resid = data_base.get_all_data_values_from_root("residue_sequence_number", residue, int)
            domain = data_base.get_all_data_values_from_root("annotations/Domain", residue)
            self.__structures__[structure].add_residue(resid[0], resname[0], domain[0], threshold)

    def __update_structures__(self, struct_one, struct_two):

        if struct_one not in self.__structures__:
            self.__structures__[struct_one] = Structure_map(struct_one)
        if struct_two not in self.__structures__:
            self.__structures__[struct_two] = Structure_map(struct_two)

        res_dir =  "%s/sbl-rigid-blocks-pdb-f%s-f%s" % (self.__res_directory__, struct_one, struct_two)
        data_base = PALSE_xml_DB()
        data_base.load_from_directory(res_dir, "sbl-rigid-blocks__persistent_motifs.xml")

        # Get the full alignment lRMSD
        reference_lrmsd = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_data_values_from_database("reference_lrmsd", float))
        # Load the motifs 
        persistent_motifs = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_elements_from_database("persistent_motif"))

        for pm in persistent_motifs:
            lrmsd = PALSE_DS_manipulator.convert_listoflists_to_list(data_base.get_all_data_values_from_elements([pm], "lrmsd", float))
            ratio = lrmsd[0] / reference_lrmsd[0]
            residues_one = data_base.get_all_elements_from_root("first_motif_atoms/item/atom[atom_name='CA']", pm) #("first_motif_atoms/item", pm)
            residues_two = data_base.get_all_elements_from_root("second_motif_atoms/item/atom[atom_name='CA']", pm) #("second_motif_atoms/item", pm)
            self.__add_residues_to_structure__(data_base, residues_one, struct_one, ratio)
            self.__add_residues_to_structure__(data_base, residues_two, struct_two, ratio)
            self.__lrmsd_thresholds__.append(ratio)

    def __dump_results__(self, results, dump_filename):

        dump_file = open(dump_filename, "w")
        for hit in results:
            dump_file.write("%s\n" % hit.accession)

    def run(self, threshold, domain="ALL"): 

        #first get the involved partners
        sequences = dict()
        involved_partners = []
        for partner in self.__structures__:
            partner_string =  self.__structures__[partner].create_formatted_string(residues)
            if not partner_string: continue
            sequences[partner] = self.__fasta__[partner]
            sequences["%s_motifs"] = partner_string
            involved_partners.append(partner)

        signature = "_".join(involved_partners)
        hmm = HMM("%s" % (signature), sequences, self.__uniprot_fasta_dir__, self.__output_directory__)
        hmm.run()

        accession_codes = hmm.get_results()
        hits_manager = DB_statistics(accesion_codes)
        chordata_cIIf = hf.Chordata_Class_II_hit_filter()

        all_hits = hits_manager.get_hits()
        chordata_class_II_hits = hits_manager.get_filtered_hits(chordata_cIIf)

        self.__dump_results__(all_hits, "%s/all_hits.txt" % self.__output_directory__)
        self.__dump_results__(chordata_class_II_hits, "%s/filtered_hits.txt" % self.__output_directory__)

parser = OptionParser()

# fetch the results in the given directory
parser.add_option("-r", "--results", dest="res_directory", type="string", help="Input the directory containing the rigid blocks results, must also contain a spec_file directory")
parser.add_option("-f", "--fasta", dest="fasta_file", type="string", help="Input a file containing the fasta sequences of all the structures which will be analyzed")
parser.add_option("-d", "--domain", dest="domain", type="string", help="Input the domain you which to scan (D1, D2, D3, ALL)")
parser.add_option("-t", "--threshold", dest="threshold", type="float", help="Input the threshold to start the analysis from.")
parser.add_option("-o", "--output", dest="output_directory", type="string", help="Input the directory to output the HMM files. (Optional)")

(options, args) = parser.parse_args()

if (not options.res_directory):
    sys.exit("You must provide a valid results directory.")
elif (not options.threshold):
    sys.exit("You must provide a valid threshold.")
elif(not options.fasta_file):
    sys.exit("You must provide a fasta file.")
elif(not options.output_directory):
    seq_ana = Sequence_analyzer(options.res_directory, options.fasta_file)
    if(options.domain):
        seq_ana.run(options.threshold, options.domain)
    else:
        seq_ana.run(options.threshold)
else:
    seq_ana = Sequence_analyzer(options.res_directory, options.fasta_file, options.output_directory)
    if(options.domain):
        seq_ana.run(options.threshold, options.domain)
    else:
        seq_ana.run(options.threshold)
    

