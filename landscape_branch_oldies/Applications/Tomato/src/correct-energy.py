#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb

from batch_specifier import Batch_specifier

#import rpy2.robjects as robjects
## Accessing environment variable
#i################################################################################

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

#i################################################################################
class Engine:

    def __init__(self, options):
        self.prog_options = options
        
        self.specifier = Batch_specifier(options.spec_file)

        
        #ii################################################################################

    def get_energies_from_sample_files(self, i, num_job): 
        energies = []
        if(self.specifier.has_option(i, num_job, "-s")):
            sample_file = open(self.specifier.get_arguments(i, num_job, "-s")[0], 'r')
            for line in  sample_file:
                rem_energy = re.search(r'\](.*)', line)
                if rem_energy:
                    energies.append(rem_energy.group(1))
            sample_file.close()
        if(self.specifier.has_option(i, num_job, "-m")):
            sample_file = open(self.specifier.get_arguments(i, num_job, "-m")[0], 'r')
            for line in  sample_file:
                rem_energy = re.search(r'\](.*)', line)
                if rem_energy:
                    energies.append(rem_energy.group(1))
            sample_file.close()
        if(self.specifier.has_option(i, num_job, "-t")):
            sample_file = open(self.specifier.get_arguments(i, num_job, "-t")[0], 'r')
            for line in  sample_file:
                rem_energy = re.search(r'\](.*)', line)
                if rem_energy:
                    energies.append(rem_energy.group(1))
            sample_file.close()
        
        return energies

#ii################################################################################

   # process a list of input files
    def run(self):

        output_dir = ""
        if(self.specifier.has_option(i, num_job, "-d")):
            output_dir = self.specifier.get_arguments(0, 0, "-d")[0]

        for i in range(self.specifier.get_number_of_batches()):
            for num_job in range(self.specifier.get_number_of_jobs(i)):   
                energies = self.get_energies_from_sample_files(i, num_job)

                #get the nng file name
                rem_nng_file_prefix = re.match(r'.*/?(.+)', self.specifier.get_output_prefix(i, num_job))
                nng_file_name = ""
                nng_new_file_name = ""
                if rem_nng_file_prefix:
                    nng_file_name = output_dir + "/tomato" + rem_nng_file_prefix.group(1) + ".nng"
                    nng_new_file_name = output_dir + "/new_tomato" + rem_nng_file_prefix.group(1) + ".nng"
                    print nng_file_name
                nng_file = open(nng_file_name, 'r')
                nng_new_file = open(nng_new_file_name, 'w')

                #replace energies
                i = 0
                for nng_line in nng_file:
                    rem_energy = re.search(r'\<energy\>(.*)\</energy\>', line)
                    if not rem_energy:
                        nng_new_file.write(nng_line)
                    else:
                        nng_new_file.write("<energy>%s</energy>\n" % energies[i])
                        i = i + 1

                nng_file.close()
                nng_new_file.close()
  

## parsing the command line
#i################################################################################
parser = OptionParser()
parser.add_option("-f", "--spec-file", dest="spec_file", help="Specification file of the batch", metavar="FILE")

## Main
#i################################################################################
(options, args) = parser.parse_args()
if not options.spec_file:
    print "Error: you have to provide a specification file with -f"
    exit()
eng = Engine(options)
eng.run()
