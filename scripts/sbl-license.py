#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb
import fnmatch

class License_header_maker:

    def make_license_header_for_file(self, license_header, source_file, is_hpp):

        lines = []
        in_file = open(license_header, "r")
        for line in in_file:
            if not is_hpp:
                line = re.sub(r'^//', "#", line)
            lines.append(line)
        in_file.close()

        out_file = open(source_file, "r")
        for line in out_file:
            if re.search(r'//\ This\ file\ is\ part\ of\ the\ STRUCTURAL\ BIOINFORMATICS\ LIBRARY\ \(SBL,\ see\ http://sbl\.inria\.fr\)', line):
                return False
            else:            
                lines.append(line)
        out_file.close()

        out_file = open(source_file, "w")
        for line in lines:
            out_file.write(line)
        out_file.close()

        print "-- %s" % source_file

        return True

    def make_license_header_for_folder(self, license_header, folder):

        matches = []
        i = 0
        for root, dirnames, filenames in os.walk(folder):
          for filename in fnmatch.filter(filenames, '*.hpp'):
              if self.make_license_header_for_file(license_header, os.path.join(root, filename), True):
                  i += 1
          for filename in fnmatch.filter(filenames, '*.py'):
              if self.make_license_header_for_file(license_header, os.path.join(root, filename), False):
                  i += 1
        
        print "Adding headers on %d files" % i

# main
#i################################################################################

parser = OptionParser()
parser.add_option("-l", dest="license_header", type="string", help="Path to the license header")
parser.add_option("-d", dest="directory", type="string", default="", help="Directory to visit recursevely for adding the headers")

(options, args) = parser.parse_args()

if options.license_header and options.directory:
    License_header_maker().make_license_header_for_folder(options.license_header, options.directory)



