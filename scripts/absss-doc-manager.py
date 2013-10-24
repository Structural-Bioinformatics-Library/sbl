#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb

class ABS_package_doc_manager:

    def __init__(self, options):
        self.m_options = options

        if options.browser == "f" or options.browser == "":
            self.browser = "firefox"
        elif options.browser == "g" or options.browser == "c":
            self.browser = "google-chrome"
        else:
            self.browser = "NULL"

        self.output_directory = options.directory_output
                   
        self.internal_docs = options.internal_docs

        self.abs_software_suite = options.abs_software_suite

        if self.abs_software_suite in "NULL":
            self.abs_software_suite = self.getenv("ABSSS_DIR")
        elif self.abs_software_suite in "andrea":
            self.abs_software_suite = "%s/projects/proj-research/andrea-thesis/trunk/abs-soft-suite" % self.getenv("HOME")

        if self.abs_software_suite in "NULL":
            sys.exit("environment variable ABSSS_DIR is not defined !")

#i################################################################################
    def getenv(self, name):
        if not(name in os.environ.keys()):
            return "NULL"
        else:
            return os.environ.get(name)

#i################################################################################
    def overall_doc(self):

        if not os.path.isdir(self.output_directory):
            print "Creating directory %s ..." % self.output_directory
            os.system("mkdir %s" % self.output_directory)
            
        os.chdir("%s" % self.output_directory)

        if self.internal_docs:
            os.system("cmake -DINTERNAL_DOCS=true %s" % self.abs_software_suite)
        else:
            os.system("cmake -DINTERNAL_DOCS=false %s" % self.abs_software_suite)
        os.system("make; make install;")
        os.chdir("doc")

        os.system("doxygen Doxyfile > doxy.log")
        if not (self.browser in "NULL"):
            os.system("%s html/index.html" % self.browser)

#i################################################################################
                
    def run(self):

        self.overall_doc()



# main
#i################################################################################

parser = OptionParser()

parser.add_option("-w", dest="abs_software_suite", default="NULL", help="Working directory pointing to the root of the project (type andrea for andrea's project)")
parser.add_option("-d", dest="directory_output", default=".", help="Output directory containing the built documentation")
parser.add_option("-i", action="store_true", dest="internal_docs", default=False, help="Make the internal version of the documentation")
parser.add_option("-b", dest="browser", choices=["NULL", "f","g","c"], default="NULL", help="Browser used: f:firefox  g:google c:chrome")


(options, args) = parser.parse_args()

manager = ABS_package_doc_manager(options)
manager.run()
