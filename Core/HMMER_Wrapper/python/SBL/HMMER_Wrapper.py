# -*- coding: utf-8 -*-

import re  #regular expressions
import string 
import sys #misc system
import os
import shutil
from tempfile import NamedTemporaryFile
import SBL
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
              
##\sbl_add_package_main_class{HMMER_Wrapper, SBL::HMMER_Wrapper::HMM,
##  HMM wrapper class.,
##  \details HMM wrapper class.
##}
class HMM:

    __result_line_re__ = re.compile("(\d+(\.\d+)?(e(-|\+)\d+)?)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+(\.\d+)?(e(-|\+)\d+)?)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d)\s+tr\|(\w+)\|\w+")

    def __init__(self, signature = "", sequences = dict(), db_path = "", output_path = "", aligner="clustal", num_cores=4):

        #initializations
        self.signature = signature
        self.__sequences__ = sequences
        self.__db_path__ = db_path
        self.__output_path__ = output_path
        self.__results__ = dict()
        self.__num_cores__ = num_cores
        self.__tmp_file_names__ = dict()
        self.__init_tmp_files__()
        self.__aligner__ = aligner

        #install checks
        SBL.get_env_or_die("HMMER_PATH")
        if aligner == "clustal":
            SBL.get_env_or_die("CLUSTAL_PATH")
        elif aligner == "muscle":
            SBL.get_env_or_die("MUSCLE_PATH")
        else:
            sys.exit("Unrecognized aligner: %s" % aligner)

    def __init_tmp_files__(self):

        #create the files for later use
        fasta_file = NamedTemporaryFile(suffix='.fasta', delete=False)
        fasta_file.close()
        aln_file = NamedTemporaryFile(suffix='.aln', delete=False)
        aln_file.close()
        hmm_file = NamedTemporaryFile(suffix='.hmm', delete=False)
        hmm_file.close()
        res_file = NamedTemporaryFile(suffix='.res', delete=False)
        res_file.close()

        #record the names
        self.__tmp_file_names__["fasta"] = fasta_file.name
        self.__tmp_file_names__["aln"] = aln_file.name
        self.__tmp_file_names__["hmm"] = hmm_file.name
        self.__tmp_file_names__["res"] = res_file.name

    def run(self):

        self.__build_hmm__()
        self.__query_db__()
        #old version
        #res_file = open("tmp_%s.res" % self.signature)
        self.__parse_hmm_results__()
        #res_file.close()
        self.__clean_up__()

    def parse(self, hmm_results_file_name):
        res_file = open(hmm_results_file_name)
        self.__parse_hmm_results__(res_file)
        res_file.close()

    def __build_hmm__(self):

        #Prepare the temp files
        fasta_file_name = self.__tmp_file_names__["fasta"]
        hmm_file_name = self.__tmp_file_names__["hmm"]
        aln_file_name = self.__tmp_file_names__["aln"]

        #launch clustal omega with on the specified amount of threads
        clustal_command = "$CLUSTAL_PATH/clustalo --force --threads %s -i %s -o %s &> /dev/null" % (self.__num_cores__, fasta_file_name, aln_file_name)
        muscle_command = "$MUSCLE_PATH/muscle -in %s -out %s &> /dev/null" % (fasta_file_name, aln_file_name)
        hmm_command = "$HMMER_PATH/hmmbuild %s %s &> /dev/null"  % (hmm_file_name, aln_file_name)

        #OLD VERSION
        # clustal_command = "$CLUSTAL_PATH/clustalo --threads %s -i tmp_%s.fasta -o tmp_%s.aln &> /dev/null" % (self.__num_cores__, self.signature, self.signature)
        # hmm_command = "$HMMER_PATH/hmmbuild tmp_%s.hmm tmp_%s.aln &> /dev/null"  % (self.signature, self.signature)

        # #STORAGE COMMANDS
        # aln_cp_command = "cp tmp_%s.aln %s/%s.aln" % (self.signature, self.__output_path__, self.signature)
        # hmm_cp_command = "cp tmp_%s.hmm %s/%s.hmm" % (self.signature, self.__output_path__, self.signature)
        # fasta_cp_command = "cp tmp_%s.fasta %s/%s.fasta" % (self.signature, self.__output_path__, self.signature)

        # #write the fasta file
        # align_file = open("tmp_%s.fasta" % (self.signature), "w")
        # for partner in self.__sequences__:
        #     align_file.write(">%s\n%s\n" % (partner, self.__sequences__[partner]))
        # align_file.close()

        #write the fasta file
        fasta_file = open(fasta_file_name, "w")

        for partner in self.__sequences__:
            fasta_file.write(">%s\n%s\n" % (partner, self.__sequences__[partner]))

        fasta_file.close()

        #build the alignment and the HMM
        print "Building alignment..."
        if self.__aligner__ == "clustal":
            os.popen(clustal_command).read()
        if self.__aligner__ == "muscle":
            os.popen(muscle_command).read()
        print "Building hmm..."
        os.popen(hmm_command).read()

        #OLD VERSION
        # #if specified record the created files
        # if(self.__output_path__): 
        #     os.popen(aln_cp_command).read()
        #     os.popen(hmm_cp_command).read()
        #     os.popen(fasta_cp_command).read()


    def __query_db__(self):

        #Get temp files
        hmm_file_name = self.__tmp_file_names__["hmm"]
        res_file_name = self.__tmp_file_names__["res"]

        # Launching the search using the specified amount of cores
        hmmsearch_cmd = "$HMMER_PATH/hmmsearch -E 10 --domE 10 --incE 10 --incdomE 10 --cpu %s -o %s %s %s/uniprot_trembl.fasta" % (self.__num_cores__, res_file_name, hmm_file_name, self.__db_path__)
        #OLD VERSION
        #res_cp_cmd = "cp tmp_%s.res %s/%s.res" % (self.signature, self.__output_path__, self.signature)

        #query the data base
        print "Querying database..."
        #print hmmsearch_cmd
        os.popen(hmmsearch_cmd).read()

        # #if specified record the file
        # if self.__output_path__:
        #     os.popen(res_cp_cmd).read()

    def __parse_hmm_results__(self):

        res_file = open(self.__tmp_file_names__["res"])

        for line in res_file:

            result_line = self.__result_line_re__.search(line)
            if(result_line):
                full_seq_e = float(result_line.group(1))
                best_1_domain_e = float(result_line.group(7))
                accession = result_line.group(15)
                if accession not in self.__results__:
                    self.__results__[accession] = (full_seq_e, best_1_domain_e)

        res_file.close()

    def __clean_up__(self):

        #if specified record the created files
        if(self.__output_path__):
            destination_prefix = "%s/%s" % (self.__output_path__, self.signature)
            for suffix in self.__tmp_file_names__:
                shutil.copyfile(self.__tmp_file_names__[suffix], "%s.%s" % (destination_prefix, suffix))

        #on close, the temp files delete themselves
        # for suffix in self.__tmp_file_names__:
        #     os.remove(self.__tmp_file_names__[suffix])

        #OLD VERSION
        # rm_cmd = "rm tmp_%s.*" % self.signature
        # os.popen(rm_cmd).read()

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
