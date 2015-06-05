#!/usr/bin/python

#example: ./build_and_run.py -d <path/to/target/dir>


from optparse import OptionParser
import glob
import os
import os.path
import pdb
import sys
import re

## parsing the command line
 #i################################################################################

parser = OptionParser()

parser.add_option("-d", "--directory", dest="target_directory", type=str, help="Target directory containing the files to rename")
parser.add_option("-D", "--directories", dest="target_directories", type=str, help="Path (bash regex) for target directories containing the files to rename")
parser.add_option("-o", "--output-dir", dest="output_directory", type=str, help="Output directory where to put the output files")


## Main
#i################################################################################
(options, args) = parser.parse_args()

target_directories = []
if not options.target_directories and options.target_directory:
    target_directories = [options.target_directory]
elif options.target_directories:
    target_directories = glob.glob(options.target_directories)

for target_directory in target_directories:

    if not options.output_directory:
        options.output_directory = target_directory

    if not os.path.isdir(options.output_directory):
        os.system("mkdir -p %s" % options.output_directory)
    
    print target_directory
    
    for filename in os.listdir(target_directory):
        print filename
        if os.path.isfile(os.path.join(target_directory, filename)):
            rem_target_minima  = re.search(r'BLN__minima.txt', filename)            
            rem_target_samples = re.search(r'BLN__samples.txt', filename)

            if rem_target_minima or rem_target_samples:
                
                rem_prefix = re.search(r'([^/]+)-config_file_builder', target_directory)
                rem_delta = re.findall(r'delta_(\d_\d+)_', target_directory)
                rem_lambda = re.findall(r'lambda_(\d_\d+)_', target_directory)
                rem_start = re.findall(r'start_(\d+)_', target_directory)
                rem_nb_samples = re.findall(r'_(\d+)samples_', target_directory)
                rem_instance = re.findall(r'_instance_(\d+)', target_directory)

                new_name = rem_prefix.group(1) + "-bln69"
                new_name += "_" + rem_nb_samples[0] + "samples"
                new_name += "_delta_" + rem_delta[0]
                new_name += "_lambda_" + rem_lambda[0]
                new_name += "_start_" + rem_start[0]

                if len(rem_nb_samples) > 1:
                    new_name += "_"+ rem_nb_samples[1] + "samples"
                    new_name += "_delta_" +rem_delta[1]
                    new_name += "_lambda_" + rem_lambda[1]
                    new_name += "_start_" + rem_start[1]

                new_name += "_instance_" +rem_instance[0]

                print new_name
                if rem_target_minima:
                    new_name += "__minima.txt"
                else:
                    new_name += "__samples.txt"

                cmd = "cp %s %s" % (os.path.join(target_directory, filename), os.path.join(options.\
output_directory, new_name))
                print cmd
                
                os.system(cmd)

