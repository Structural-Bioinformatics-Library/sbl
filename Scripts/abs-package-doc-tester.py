#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


class ABS_package_doc_tester:

    def __init__(self, options):

        self.main_directory = options.main_directory

        self.package_name = options.package_name

        self.package_type = options.package_type

#i################################################################################
#i################################################################################

    def get_package_directory(self, package_name, package_type):

        if "core" in package_type:
            type_dir = "ABS-core"
        elif "models" in package_type:
            type_dir = "ABS-models"
        elif "applications" in package_type:
            type_dir = "ABS-applications"
        else:
            sys.exit("Error: %s is not a package type !" % package_type)

        return "%s/%s/%s" % (self.main_directory, type_dir, package_name)

#i################################################################################

    def make_package_dox_files(self):

        main_doc_dir = "%s/Documentation/package" % self.main_directory
        package_doc_dir  =  "%s/doc" % (self.get_package_directory(self.package_name, self.package_type))
        os.system("mkdir %s/%s_test" % (package_doc_dir, self.package_name))
        os.system("cp -r %s/%s/* %s/%s_test" % (package_doc_dir, self.package_name, package_doc_dir, self.package_name))
        os.system("cp -r %s/* %s/%s_test" % (main_doc_dir, package_doc_dir, self.package_name))
        
#i################################################################################

    def run(self):

        self.make_package_dox_files()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-d", dest="main_directory", type="string", default="..", help="Main directory (default is the parent one)")
parser.add_option("-P", dest="package_name", type="string", help="Name of the package (default are all)")
parser.add_option("-t", dest="package_type", type="string",  help="Type of the package (core-cads, core-gt, core-csb, core-stats, models, applications)")

(options, args) = parser.parse_args()

if options.package_type and options.package_name:
    manager = ABS_package_doc_tester(options)
    manager.run()
else:
    sys.exit("You should provide a type and a name of package !")
