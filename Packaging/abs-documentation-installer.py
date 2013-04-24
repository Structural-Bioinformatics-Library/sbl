#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


class ABS_documentation_installer:

    def __init__(self, options):

        self.main_directory = options.main_directory

        self.output_directory = options.output_directory

        self.include_directory = options.include_directory

        self.examples_directory = options.examples_directory
        
#i################################################################################

    def install_main_doc(self, input_dir, output_dir):

        os.system("cp -r %s/* %s" % (input_dir, output_dir))

#i################################################################################

    def install_package_doc(self, input_dir, output_dir):

        directories = os.listdir(input_dir)
        for directory in directories:
            os.system("cp -r %s/%s/doc/* %s" % (input_dir, directory, output_dir))
            fp = open("%s/doc/Doxyfile" % self.output_directory, "a")
            fp.write("IMAGE_PATH += \"%s/%s/fig\"\n" % (output_dir, directory))
            fp.close()

#i################################################################################

    def add_paths_to_doxyfile(self):

        fp = open("%s/doc/Doxyfile" % self.output_directory, "a")

        fp.write("INPUT += \"%s\"\n" % self.include_directory)
        fp.write("EXAMPLE_PATH += \"%s\"\n" % self.examples_directory)

        fp.close()
        
#i################################################################################

    def install_doc(self):

        os.system("mkdir %s/doc" % self.output_directory)
        self.install_main_doc("%s/Documentation" % self.main_directory, "%s/doc" % self.output_directory)
        self.install_package_doc("%s/ABS-core" % self.main_directory, "%s/doc" % self.output_directory)
        self.install_package_doc("%s/ABS-models" % self.main_directory, "%s/doc" % self.output_directory)
        self.install_package_doc("%s/ABS-applications" % self.main_directory, "%s/doc" % self.output_directory)

        self.add_paths_to_doxyfile()
        
#i################################################################################

    def run(self):

        self.install_doc()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-d", dest="main_directory", type="string", default="..", help="Main directory (default is the parent one)")
parser.add_option("-o", dest="output_directory", type="string", default=".", help="Output directory for the documentation")
parser.add_option("-i", dest="include_directory", type="string", default="../..", help="Include directory")
parser.add_option("-e", dest="examples_directory", type="string", default="../..", help="Examples directory")

(options, args) = parser.parse_args()

manager = ABS_documentation_installer(options)
manager.run()
