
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
import hmmer as hmm
import db_statistics as dbs
import hit_filters as hf
import hmm_parser 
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

    def __init__(self, name, fasta):
        self.structure_name = name
        self.__block_residues__ = dict()
        self.__fasta__ = fasta

    def add_residue(self, resid, resname, domain, r_threshold):

        if resid in self.__block_residues__:
            name, domain, threshold = self.__block_residues__[resid]
            if r_threshold < threshold:
                self.__block_residues__[resid] = (name, domain, r_threshold)
        else:
            self.__block_residues__[resid] = (to_one_letter_code[resname], domain, r_threshold)

    def get_resids_below_threshold(self, threshold, domain):
        recorded_resids = []
        for resid in self.__block_residues__:
            r_name, r_domain, r_threshold = self.__block_residues__[resid]
            if (r_threshold <= threshold and (r_domain == domain or domain == "ALL")):
                recorded_resids.append(resid)
        return sorted(recorded_resids)

    def get_resname(self, resid):
        r_name, r_domain, r_threshold = self.__block_residues__[resid]
        return r_name

    
    def __create_formatted_string__(self, threshold, domain):        

        partner_string = ""
        resids = self.get_resids_below_threshold(threshold, domain)

        full_chain = range(1, len(fasta)) #(min(resids), max(resids) + 1)

        for resid in full_chain:
            if resid in resids:
                name, domain, threshold = self.__block_residues__[resid]
                partner_string += name
            else:
                partner_string += "-"
        return partner_string

    def create_hmm_alignment_string(self, threshold, domain):
        blocks_string = self.__create_formatted_string__(threshold, domain)
        full_string = self.__fasta__
        return ">%s\n%s\n>%s_blocks\n%s\n" % (self.name, full_string, self.name, blocks_string)


class Sequence_analyzer:

    __dir_line_re__ = re.compile(".*sbl-rigid-blocks-pdb-f(\w+(-\w+)?)-f(\w+(-\w+)?)$")
    __hmm_re__ = re.compile("([A-Z0-9]+)_([A-Z0-9]+)\.res")
    __name_line_re__ = re.compile(">([\w\.]+)")
    __fasta_line_re__ = re.compile("^[A-Za-z]+")

    def __init__(self, res_directory, fasta_file_path, output_directory = ""):
        self.__structures__ = dict()
        self.__fasta__ = dict()
        self.__hmms__ = dict()
        self.__lrmsd_thresholds__ = []
        self.__output_directory__ = output_directory
        self.__res_directory__ = directory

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
                self.__fasta__[name] = line
                name = ""
        fasta_file.close()

    def __get_data__(self):

        for dir in os.walk(self.res_directory):
            d = self.__dir_line_re__.search(dir[0])
            if(d):
                self.update_structures(d.group(1), d.group(3))

    def __add_residues_to_structure__(self, data_base, residues, structure, threshold):
        for residue in residues:
            resname = data_base.get_all_data_values_from_root("residue_name", residue)
            resid = data_base.get_all_data_values_from_root("residue_sequence_number", residue, int)
            domain = data_base.get_all_data_values_from_root("annotations/Domain", residue)
            self.structures[structure].add_residue(resid[0], resname[0], domain[0], threshold)

    def __update_structures__(self, struct_one, struct_two):

        if struct_one not in self.structures:
            self.structures[struct_one] = Structure_map(struct_one)
        if struct_two not in self.structures:
            self.structures[struct_two] = Structure_map(struct_two)

        res_dir =  "%s/sbl-rigid-blocks-pdb-f%s-f%s" % (self.res_directory, struct_one, struct_two)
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

    def run_HMMs(self, domain, min_combo, min_threshold): 

        print "Building HMMs..."
        threshold_list = []
        if min_threshold > max(self.lrmsd_thresholds):
            threshold_list.append(min_threshold)
        else:
            for threshold in sorted(set(self.lrmsd_thresholds)):
                if threshold > min_threshold:
                    threshold_list.append(threshold)

        for threshold in sorted(set(threshold_list)):
            
            #first get the involved partners
            involved_partners = dict()
            for partner in self.structures:
                residues = self.structures[partner].get_resids_below_threshold(threshold, domain)
                if not residues: continue
                involved_partners[partner] = self.structures[partner].create_formatted_string(residues)

            if len(involved_partners) < min_combo: continue

            #do all the possible combinations
            k = min_combo
            while(k <= len(involved_partners)):
                combination_list = list(itertools.combinations(involved_partners, k))
            
                for combination in combination_list:

                    block_seqs = dict()
                    full_seqs = dict()
                    hybrid_seqs = dict()
                    signature = ""
                    for partner in combination:
                        hybrid_partner = "%s_full_seq" % partner
                        block_seqs[partner] = involved_partners[partner]
                        full_seqs[partner] = partner_fasta_sequences[partner]
                        hybrid_seqs[partner] = involved_partners[partner]
                        hybrid_seqs[hybrid_partner] = partner_fasta_sequences[partner]
                        signature += partner_one_letter[partner]

                    hmm_full = hmm.HMM("%s_full" % (signature), full_seqs, self.fasta_db_path, self.output_directory)
                    hmm_blocks = hmm.HMM("%s_%s" % (signature, domain), block_seqs, self.fasta_db_path, self.output_directory)
                    hmm_hybrid = hmm.HMM("%s_%s_hybrid" % (signature, domain), hybrid_seqs, self.fasta_db_path, self.output_directory)

                    hmm_full.build_hmm()
                    hmm_full.query_db()

                    hmm_blocks.build_hmm()
                    hmm_blocks.query_db()
 
                    hmm_hybrid.build_hmm()
                    hmm_hybrid.query_db()

                k += 1  

    def parse_hmms(self):
        
        dir = os.listdir(self.output_directory)
        signatures = set()
        domains = set()

        for file in dir:
            blocks_hmm = self.__hmm_re__.search(file)
            if blocks_hmm:
                full_name = "%s_full.res" % blocks_hmm.group(1)
                hybrid_name = "%s_%s_hybrid.res" % (blocks_hmm.group(1), blocks_hmm.group(2))
                parser = hmm_parser.HMM_parser("%s/%s" % (self.output_directory, file))
                parser_full = hmm_parser.HMM_parser("%s/%s" % (self.output_directory, full_name))
                parser_hybrid = hmm_parser.HMM_parser("%s/%s" % (self.output_directory, hybrid_name))
                if parser_full.signature not in self.hmms:
                    self.hmms[parser_full.signature] = parser_full
                self.hmms[parser.signature] = parser
                self.hmms[parser_hybrid.signature] = parser_hybrid
                signatures.add(blocks_hmm.group(1))
                domains.add(blocks_hmm.group(2))

        for signature in signatures:
            self.hmms["%s_full" % signature].parse_hmm_results()
            for domain in domains:
                self.hmms["%s_%s" % (signature, domain)].parse_hmm_results()
                self.hmms["%s_%s_hybrid" % (signature, domain)].parse_hmm_results()

        tex_file = open("results.tex", "w")
        chordate_dump = open("chordates.dmp", "w")
        tex_file.write("\\begin{tabular}{lrrrrrrrr}\n")
        tex_file.write("\\hline\n")
        tex_file.write("HMM & TM & E TM & NS & E NS & CII & E CII & CIIS & E CIIS\\\\\n")
        tex_file.write("\\hline\n")
        for signature in signatures:
            for domain in domains:
                blocks = self.hmms["%s_%s" % (signature, domain)]
                hybrid = self.hmms["%s_%s_hybrid" % (signature, domain)]
                full = self.hmms["%s_full" % signature]
                self.process_results(blocks, full, hybrid, tex_file, chordate_dump)

        tex_file.write("\\end{tabular}\n")
        tex_file.close()
        chordate_dump.close()

    def process_results(self, hmm_blocks, hmm_full, hmm_hybrid, tex_file, chordate_dump):

        results_blocks_0_1 = hmm_blocks.get_results(0.1)
        results_blocks_5 = hmm_blocks.get_results(5)
        results_blocks_10 = hmm_blocks.get_results(10)
        blocks_sig = hmm_blocks.signature


        results_full_0_1 = hmm_full.get_results(0.1)
        results_full_5 = hmm_full.get_results(5)
        results_full_10 = hmm_full.get_results(10)
        full_sig = hmm_full.signature


        results_hybrid_0_1 = hmm_hybrid.get_results(0.1)
        results_hybrid_5 = hmm_hybrid.get_results(5)
        results_hybrid_10 = hmm_hybrid.get_results(10)
        hybrid_sig = hmm_hybrid.signature

        blocks_0_1, full_0_1, hybrid_0_1 = self.get_statistics(results_blocks_0_1, results_full_0_1, results_hybrid_0_1)
        tex_file.write("\\multicolumn{9}{c}{E-Value $ \leq 0.1$}")
        tex_file.write("%s & %s & %s & %s & %s & %s & %s & %s & %s\\\\\n" % (re.sub(' ', '_', blocks_sig), blocks_0_1[0], blocks_0_1[1], blocks_0_1[2], blocks_0_1[3], blocks_0_1[4], blocks_0_1[5], blocks_0_1[6], blocks_0_1[7]))
        tex_file.write("%s & %s & %s & %s & %s & %s & %s & %s & %s\\\\\n" % (re.sub(' ', '_', full_sig), full_0_1[0], full_0_1[1], full_0_1[2], full_0_1[3], full_0_1[4], full_0_1[5], full_0_1[6], full_0_1[7]))
        tex_file.write("%s & %s & %s & %s & %s & %s & %s & %s & %s\\\\\n" % (re.sub(' ', '_', hybrid_sig), hybrid_0_1[0], hybrid_0_1[1], hybrid_0_1[2], hybrid_0_1[3], hybrid_0_1[4], hybrid_0_1[5], hybrid_0_1[6], hybrid_0_1[7]))
        tex_file.write("\\hline\n")

        blocks_5, full_5, hybrid_5 = self.get_statistics(results_blocks_5, results_full_5, results_hybrid_5)
        tex_file.write("\\multicolumn{9}{c}{E-Value $ \leq 5$}")
        tex_file.write("%s & %s & %s & %s & %s & %s & %s & %s & %s\\\\\n" % (re.sub(' ', '_', blocks_sig), blocks_5[0], blocks_5[1], blocks_5[2], blocks_5[3], blocks_5[4], blocks_5[5], blocks_5[6], blocks_5[7]))
        tex_file.write("%s & %s & %s & %s & %s & %s & %s & %s & %s\\\\\n" % (re.sub(' ', '_', full_sig), full_5[0], full_5[1], full_5[2], full_5[3], full_5[4], full_5[5], full_5[6], full_5[7]))
        tex_file.write("%s & %s & %s & %s & %s & %s & %s & %s & %s\\\\\n" % (re.sub(' ', '_', hybrid_sig), hybrid_5[0], hybrid_5[1], hybrid_5[2], hybrid_5[3], hybrid_5[4], hybrid_5[5], hybrid_5[6], hybrid_5[7]))
        tex_file.write("\\hline\n")
        

        blocks_10, full_10, hybrid_10 = self.get_statistics(results_blocks_10, results_full_10, results_hybrid_10)
        tex_file.write("\\multicolumn{9}{c}{E-Value $\leq 10$}")        
        tex_file.write("%s & %s & %s & %s & %s & %s & %s & %s & %s\\\\\n" % (re.sub(' ', '_', blocks_sig), blocks_10[0], blocks_10[1], blocks_10[2], blocks_10[3], blocks_10[4], blocks_10[5], blocks_10[6], blocks_10[7]))
        tex_file.write("%s & %s & %s & %s & %s & %s & %s & %s & %s\\\\\n" % (re.sub(' ', '_', full_sig), full_10[0], full_10[1], full_10[2], full_10[3], full_10[4], full_10[5], full_10[6], full_10[7]))
        tex_file.write("%s & %s & %s & %s & %s & %s & %s & %s & %s\\\\\n" % (re.sub(' ', '_', hybrid_sig), hybrid_10[0], hybrid_10[1], hybrid_10[2], hybrid_10[3], hybrid_10[4], hybrid_10[5], hybrid_10[6], hybrid_10[7]))
        tex_file.write("\\hline\n")
        
        self.dump_chordates(results_blocks_10, chordate_dump)
        self.dump_chordates(results_full_10, chordate_dump)
        self.dump_chordates(results_hybrid_10, chordate_dump)

    def dump_chordates(self, results, chordate_dump):

        chordata_cIIf = hf.Chordata_Class_II_hit_filter()

        res = dbs.DB_statistics("%s/uniprot2ncbi.db" % self.db_path)
        res.initialize_hits(results)
        chordata_class_II = res.get_filtered_hits(chordata_cIIf)

        for hit in chordata_class_II:
            chordate_dump.write("%s, %s, %s, %s, %s, %s, %s, %s: %s\n" % (hit.taxonomy["superkingdom"], hit.taxonomy["kingdom"], hit.taxonomy["phylum"], hit.taxonomy["class"], hit.taxonomy["order"], hit.taxonomy["family"], hit.taxonomy["genus"], hit.taxonomy["species"], hit.accession))
                

    def get_statistics(self, blocks, full, hybrid):

        tm = hf.Transmembrane_hit_filter()
        cIIf = hf.Class_II_hit_filter()

        dbs_blocks = dbs.DB_statistics("%s/uniprot2ncbi.db" % self.db_path)
        dbs_blocks.initialize_hits(blocks)
        blocks_species = dbs_blocks.get_rank_representatives("species")

        blocks_class_II = dbs_blocks.get_filtered_hits(cIIf)
        blocks_class_II_codes = set([hit.accession for hit in blocks_class_II])
        blocks_class_II_species = set([hit.taxonomy["species"] for hit in blocks_class_II])

        blocks_TM = dbs_blocks.get_filtered_hits(tm)
        blocks_TM_codes = set([hit.accession for hit in blocks_TM])

        dbs_full = dbs.DB_statistics("%s/uniprot2ncbi.db" % self.db_path)
        dbs_full.initialize_hits(full)
        full_species = dbs_full.get_rank_representatives("species")

        full_class_II = dbs_full.get_filtered_hits(cIIf)
        full_class_II_codes = set([hit.accession for hit in full_class_II])
        full_class_II_species = set([hit.taxonomy["species"] for hit in full_class_II])

        full_TM = dbs_full.get_filtered_hits(tm)
        full_TM_codes = set([hit.accession for hit in full_TM])

        dbs_hybrid = dbs.DB_statistics("%s/uniprot2ncbi.db" % self.db_path)
        dbs_hybrid.initialize_hits(hybrid)
        hybrid_species = dbs_hybrid.get_rank_representatives("species")

        hybrid_class_II = dbs_hybrid.get_filtered_hits(cIIf)
        hybrid_class_II_codes = set([hit.accession for hit in hybrid_class_II])
        hybrid_class_II_species = set([hit.taxonomy["species"] for hit in hybrid_class_II])

        hybrid_TM = dbs_hybrid.get_filtered_hits(tm)
        hybrid_TM_codes = set([hit.accession for hit in hybrid_TM])

        blocks_exclusive_species = blocks_species.difference(full_species.union(hybrid_species))
        blocks_exclusive_class_II = blocks_class_II_codes.difference(full_class_II_codes.union(hybrid_class_II_codes))
        blocks_exclusive_class_II_species = blocks_class_II_species.difference(full_class_II_species.union(hybrid_class_II_species))
        blocks_exclusive_TM = blocks_TM_codes.difference(full_TM_codes.union(hybrid_TM_codes))

        full_exclusive_species = full_species.difference(blocks_species.union(hybrid_species))
        full_exclusive_class_II = full_class_II_codes.difference(blocks_class_II_codes.union(hybrid_class_II_codes))
        full_exclusive_class_II_species = full_class_II_species.difference(blocks_class_II_species.union(hybrid_class_II_species))
        full_exclusive_TM = full_TM_codes.difference(blocks_TM_codes.union(hybrid_TM_codes))

        hybrid_exclusive_species = hybrid_species.difference(full_species.union(blocks_species))
        hybrid_exclusive_class_II = hybrid_class_II_codes.difference(full_class_II_codes.union(blocks_class_II_codes))
        hybrid_exclusive_class_II_species = hybrid_class_II_species.difference(full_class_II_species.union(blocks_class_II_species))
        hybrid_exclusive_TM = hybrid_TM_codes.difference(full_TM_codes.union(blocks_TM_codes))

        return [len(blocks_TM), len(blocks_exclusive_TM), len(blocks_species), len(blocks_exclusive_species), len(blocks_class_II), len(blocks_exclusive_class_II), len(blocks_class_II_species), len(blocks_exclusive_class_II_species)], [len(full_TM), len(full_exclusive_TM), len(full_species), len(full_exclusive_species), len(full_class_II), len(full_exclusive_class_II), len(full_class_II_species), len(full_exclusive_class_II_species)], [len(hybrid_TM), len(hybrid_exclusive_TM), len(hybrid_species), len(hybrid_exclusive_species), len(hybrid_class_II), len(hybrid_exclusive_class_II), len(hybrid_class_II_species), len(hybrid_exclusive_class_II_species)] 



## Accessing environment variable
##--------------------------------------------------------------------------------
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

parser = OptionParser()

# fetch the results in the given directory
parser.add_option("-r", "--results", dest="res_directory", type="string", help="Input the directory containing the rigid blocks results, must also contain a spec_file directory")
parser.add_option("-d", "--domain", dest="domain", type="string", help="Input the domain you which to scan (D1, D2, D3, ALL)")
parser.add_option("-t", "--threshold", dest="threshold", type="float", help="Input the threshold to start the analysis from.")
parser.add_option("-o", "--output", dest="output_directory", type="string", help="Input the directory to output the HMM files. (Optional)")
parser.add_option("-m", "--hmm_dir", dest="hmm_res_dir", type = "string", help="A directory with the HMM result files")
db_dir = getenv_or_die("UNIPROT2NCBI_DIR")
fasta_db_dir = getenv_or_die("UNIPROT_DIR")

(options, args) = parser.parse_args()

if (options.hmm_res_dir):
    seq_ana = Sequence_analyzer(options.res_directory, db_dir, fasta_db_dir, options.hmm_res_dir)
    seq_ana.parse_hmms()
elif (not options.res_directory):
    sys.exit("You must provide a valid results directory")
elif (not options.domain):
    sys.exit("You must provide a valid domain string")
elif (not options.threshold):
    sys.exit("You must provide a valid threshold")
elif(not options.output_directory):
    seq_ana = Sequence_analyzer(options.res_directory, db_dir, fasta_db_dir)
    seq_ana.get_data()
    seq_ana.run_and_compare_hmms(options.domain, 2, options.threshold)
else:
    seq_ana = Sequence_analyzer(options.res_directory, db_dir, fasta_db_dir, options.output_directory)
    seq_ana.get_data()
    seq_ana.run_and_compare_hmms(options.domain, 2, options.threshold)

