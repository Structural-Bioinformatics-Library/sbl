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

parser.add_option("-d", "--directory", dest="target_directory", type=str, help="Target directory containing the samples to quench")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.target_directory:

    for filename in os.listdir(options.target_directory):
        if os.path.isfile(os.path.join(options.target_directory, filename)):

            rem_prefix = re.search(r'(.*)_samples.txt', filename)

            if rem_prefix:
                
                cmd = "~/sbl-bln-quencher.exe -c %s -o %s;\n" % (os.path.join(options.target_directory, filename), os.path.join(options.target_directory, rem_prefix.group(1)))
                cmd += "mv %s_conformations.txt %s_minima.txt" % (os.path.join(options.target_directory, rem_prefix.group(1)), os.path.join(options.target_directory, rem_prefix.group(1)))
                print cmd
                os.system(cmd)
                
