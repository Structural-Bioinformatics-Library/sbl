#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


class ABS_documentation_installer:

    def __init__(self, options):

        self.main_directory = os.path.abspath(options.main_directory)

        self.output_directory = os.path.abspath(options.output_directory)
        
#i################################################################################

    def install_main_doc(self, input_dir, output_dir):

        os.system("cp -r %s/* %s" % (input_dir, output_dir))

#i################################################################################

    def install_package_doc(self, input_dir, output_dir):

        directories = os.listdir(input_dir)
        for directory in directories:
            os.system("cp -r %s/%s/doc/* %s" % (input_dir, directory, output_dir))
            fp = open("%s/doc/Doxyfile" % self.output_directory, "a")
            if os.path.isdir("%s/%s/include" % (input_dir, directory)):
                print "%s/%s/include" % (input_dir, directory)
                fp.write("INPUT += \"%s/%s/include\"\n" % (input_dir, directory))
            if os.path.isdir("%s/%s/examples" % (input_dir, directory)):
                fp.write("EXAMPLE_PATH += \"%s/%s/examples\"\n" % (input_dir, directory))
            if os.path.isdir("%s/fig" % directory):
                fp.write("IMAGE_PATH += \"%s/fig\"\n" % directory)
            fp.close()
        
#i################################################################################

    def install_doc(self):

        os.system("mkdir %s/doc" % self.output_directory)
        self.install_main_doc("%s/Documentation" % self.main_directory, "%s/doc" % self.output_directory)
        self.install_package_doc("%s/ABS-core" % self.main_directory, "%s/doc" % self.output_directory)
        self.install_package_doc("%s/ABS-models" % self.main_directory, "%s/doc" % self.output_directory)
        self.install_package_doc("%s/ABS-applications" % self.main_directory, "%s/doc" % self.output_directory)
        
#i################################################################################

    def run(self):

        self.install_doc()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-d", dest="main_directory", type="string", default="..", help="Main directory (default is the parent one)")
parser.add_option("-o", dest="output_directory", type="string", default=".", help="Output directory for the documentation")

(options, args) = parser.parse_args()

manager = ABS_documentation_installer(options)
manager.run()
