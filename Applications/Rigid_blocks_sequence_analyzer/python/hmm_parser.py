#! /usr/bin/python

import re  #regular expressions
import string 
import sys #misc system
import os
from optparse import OptionParser
from SBL import PALSE
from PALSE import *
import numpy
import itertools
#from progressbar import ProgressBar
from bs4 import BeautifulSoup
import urllib2
import uniprot2ncbi as un
import taxonomy as tax
import membrane_topology as mt

class HMM_parser:

    result_line_re = re.compile("(\d+(\.\d+)?(e(-|\+)\d+)?)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+(\.\d+)?(e(-|\+)\d+)?)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d)\s+tr\|(\w+)\|\w+")

    def __init__(self, hmm_path):

        basename = os.path.basename(hmm_path)
        self.signature = os.path.splitext(basename)[0]
        self.hmm_path = hmm_path
        self.results = dict()

    def parse_hmm_results(self):

        res_file = open(self.hmm_path)
        
        for line in res_file:
            
            result_line = self.result_line_re.search(line)
            if(result_line):
                full_seq_e = float(result_line.group(1))
                best_1_domain_e = float(result_line.group(7))
                accession = result_line.group(15)
                if accession not in self.results:
                    self.results[accession] = (full_seq_e, best_1_domain_e)

        res_file.close()

    def get_results(self, threshold):

        accession_codes = []
        for accession in self.results:
            full_seq, best_domain = self.results[accession]
            if full_seq <= threshold:
                accession_codes.append(accession)

        return accession_codes
