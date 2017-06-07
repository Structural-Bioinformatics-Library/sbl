import re  #regular expressions
import string 
import sys #misc system
import os

class HMM:

    result_line_re = re.compile("(\d+(\.\d+)?(e(-|\+)\d+)?)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+(\.\d+)?(e(-|\+)\d+)?)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d)\s+tr\|(\w+)\|\w+")

    def __init__(self, signature, sequences, db_path, output_path = ""):

        self.signature = signature
        self.sequences = sequences
        self.db_path = db_path
        self.output_path = output_path
        self.results = dict()

    def run(self):
        self.build_hmm()
        self.query_db()
        self.parse_hmm_results()
        self.clean_up()

    def build_hmm(self):

        clustal_command = "clustalw2 tmp_%s.fasta  &> /dev/null" % (self.signature)
        hmm_command = "hmmbuild tmp_%s.hmm tmp_%s.aln &> /dev/null"  % (self.signature, self.signature)

        aln_cp_command = "cp tmp_%s.aln %s/%s.aln" % (self.signature, self.output_path, self.signature)
        hmm_cp_command = "cp tmp_%s.hmm %s/%s.hmm" % (self.signature, self.output_path, self.signature)
        fasta_cp_command = "cp tmp_%s.fasta %s/%s.fasta" % (self.signature, self.output_path, self.signature)

        #write the fasta file
        align_file = open("tmp_%s.fasta" % (self.signature), "w")
        for partner in self.sequences:
            align_file.write(">%s\n%s\n" % (partner, self.sequences[partner]))
        align_file.close()

        #build the alignment and the HMM
        os.popen(clustal_command).read()
        os.popen(hmm_command).read()

        #if specified record the created files
        if(self.output_path): 
            os.popen(aln_cp_command).read()
            os.popen(hmm_cp_command).read()
            os.popen(fasta_cp_command).read()


    def query_db(self):

        hmmsearch_cmd = "hmmsearch -E 10 --domE 10 --incE 10 --incdomE 10 -o tmp_%s.res --cpu 4 tmp_%s.hmm %s/uniprot_trembl.fasta" % (self.signature, self.signature, self.db_path)
        res_cp_cmd = "cp tmp_%s.res %s/%s.res" % (self.signature, self.output_path, self.signature)

        #query the data base
        print "Launching HMMSEARCH"
        print hmmsearch_cmd
        os.popen(hmmsearch_cmd).read()

        #if specified record the file
        if self.output_path:
            os.popen(res_cp_cmd).read()
            
    def parse_hmm_results(self):
        
        res_file = open("tmp_%s.res" % self.signature)
        
        for line in res_file:
            
            result_line = self.result_line_re.search(line)
            if(result_line):
                full_seq_e = float(result_line.group(1))
                best_1_domain_e = float(result_line.group(7))
                accession = result_line.group(15)
                if accession not in self.results:
                    self.results[accession] = (full_seq_e, best_1_domain_e)

        res_file.close()

    def clean_up(self):

        rm_cmd = "rm tmp_%s.*" % self.signature
        os.popen(rm_cmd).popen()

    def get_results(self, threshold):

        accession_codes = []
        for accession in self.results:
            full_seq, best_domain = self.results[accession]
            if full_seq <= threshold:
                accession_codes.append(accession)

        return accession_codes
