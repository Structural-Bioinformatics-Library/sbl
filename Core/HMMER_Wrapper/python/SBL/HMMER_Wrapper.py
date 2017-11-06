import re  #regular expressions
import string 
import sys #misc system
import os
import SBL

class HMM:

    __result_line_re__ = re.compile("(\d+(\.\d+)?(e(-|\+)\d+)?)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+(\.\d+)?(e(-|\+)\d+)?)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d)\s+tr\|(\w+)\|\w+")

    def __init__(self, signature = "", sequences = dict(), db_path = "", output_path = ""):

        self.signature = signature
        self.__sequences__ = sequences
        self.__db_path__ = db_path
        self.__output_path__ = output_path
        self.__results__ = dict()
        SBL.get_env_or_die("CLUSTAL_PATH")

    def run(self):
        self.__build_hmm__()
        self.__query_db__()
        res_file = open("tmp_%s.res" % self.signature)
        self.__parse_hmm_results__(res_file)
        res_file.close()
        self.__clean_up__()

    def parse(self, hmm_results_file_name):
        res_file = open(hmm_results_file_name)
        self.__parse_hmm_results__(res_file)
        res_file.close()

    def __build_hmm__(self):

        # WE NOW USE CLUSTAL OMEGA
        # clustal_command = "clustalw2 tmp_%s.fasta  &> /dev/null" % (self.signature)

        #XRT: ADD OPTION FOR NUM CORES (AND REVERT)
        clustal_command = "clustalo -i tmp_%s.fasta -o tmp_%s.aln &> /dev/null" % (self.signature, self.signature)
        #RESTRICT TO 4 CORES
        # clustal_command = "clustalo --threads 4 -i tmp_%s.fasta -o tmp_%s.aln &> /dev/null" % (self.signature, self.signature)
        hmm_command = "hmmbuild tmp_%s.hmm tmp_%s.aln &> /dev/null"  % (self.signature, self.signature)

        #STORAGE COMMANDS
        aln_cp_command = "cp tmp_%s.aln %s/%s.aln" % (self.signature, self.__output_path__, self.signature)
        hmm_cp_command = "cp tmp_%s.hmm %s/%s.hmm" % (self.signature, self.__output_path__, self.signature)
        fasta_cp_command = "cp tmp_%s.fasta %s/%s.fasta" % (self.signature, self.__output_path__, self.signature)

        #write the fasta file
        align_file = open("tmp_%s.fasta" % (self.signature), "w")
        for partner in self.__sequences__:
            align_file.write(">%s\n%s\n" % (partner, self.__sequences__[partner]))
        align_file.close()

        #build the alignment and the HMM
        os.popen(clustal_command).read()
        os.popen(hmm_command).read()

        #if specified record the created files
        if(self.__output_path__): 
            os.popen(aln_cp_command).read()
            os.popen(hmm_cp_command).read()
            os.popen(fasta_cp_command).read()


    def __query_db__(self):

        #XRT: REVERT BACK TO 4 CORES AFTERWARDS.
        hmmsearch_cmd = "hmmsearch -E 10 --domE 10 --incE 10 --incdomE 10 -o tmp_%s.res tmp_%s.hmm %s/uniprot_trembl.fasta" % (self.signature, self.signature, self.__db_path__)
        # RESTRICTING TO 4 CORES. NEEDS AN OPTION TO DECODE HOW MANY CORES!!!
        # hmmsearch_cmd = "hmmsearch -E 10 --domE 10 --incE 10 --incdomE 10 -o tmp_%s.res --cpu 4 tmp_%s.hmm %s/uniprot_trembl.fasta" % (self.signature, self.signature, self.__db_path__)
        res_cp_cmd = "cp tmp_%s.res %s/%s.res" % (self.signature, self.__output_path__, self.signature)

        #query the data base
        print "Launching HMMSEARCH"
        print hmmsearch_cmd
        os.popen(hmmsearch_cmd).read()

        #if specified record the file
        if self.__output_path__:
            os.popen(res_cp_cmd).read()
            
    def __parse_hmm_results__(self, res_file):
        
        for line in res_file:
            
            result_line = self.__result_line_re__.search(line)
            if(result_line):
                full_seq_e = float(result_line.group(1))
                best_1_domain_e = float(result_line.group(7))
                accession = result_line.group(15)
                if accession not in self.__results__:
                    self.__results__[accession] = (full_seq_e, best_1_domain_e)

    def __clean_up__(self):

        rm_cmd = "rm tmp_%s.*" % self.signature
        os.popen(rm_cmd).read()

    def get_results(self, threshold):

        accession_codes = []
        for accession in self.__results__:
            full_seq, best_domain = self.__results__[accession]
            if full_seq <= threshold:
                accession_codes.append(accession)

        return accession_codes

    def get_results_with_e_value(self, threshold): 

        accession_codes = dict()
        for accession in self.__results__:
            full_seq, best_domain = self.__results__[accession]
            if full_seq <= threshold:
                accession_codes[accession] = full_seq

        return accession_codes
