#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb

class ABS_package_doc_tester:

    def __init__(self, options):
        self.m_options = options
        
        self.main_directory = options.main_directory
        self.package_name = options.package_name

        if options.browser == "f":
            self.browser = "firefox"
        elif options.browser == "g":
            self.browser = "google-chrome"
            

        self.abs_software_suite = self.getenv("ABS_SOFT_SUITE")
        if self.abs_software_suite in "NULL":
            self.abs_software_suite = self.main_directory

#i################################################################################
    def getenv(self, name):
        if not(name in os.environ.keys()):
            return "NULL"
        else:
            return os.environ.get(name)

#i################################################################################
    def overall_doc(self):
        # test whether the var exists

        main_doc_dir = "%s/Documentation/doc" % self.abs_software_suite
        os.chdir(main_doc_dir)
        os.system("doxygen")
        os.system("%s html/index.html" % self.browser)

#i################################################################################
    def make_package_dox_files(self):

        # test whether the var exists
        main_dir = self.getenv("ABS_SOFT_SUITE")
        if main_dir in "NULL":
            main_dir = self.main_directory

        main_doc_dir = "%s/Documentation/package-config-files" % self.abs_software_suite 
        find_cmd = "find %s -maxdepth 2 -name %s" % (main_dir, self.package_name)
        for path in os.popen(find_cmd).readlines():
            rem_line = re.search(r'(.*)\n', path)
            package_doc_dir  =  "%s/doc" % rem_line.group(1)
            os.system("mkdir %s/%s_test" % (package_doc_dir, self.package_name))
            os.system("cp -r %s/%s/* %s/%s_test" % (package_doc_dir, self.package_name, package_doc_dir, self.package_name))
            os.system("cp -r %s/* %s/%s_test" % (main_doc_dir, package_doc_dir, self.package_name))
            if self.browser not in "NULL":
                os.chdir("%s/%s_test" % (package_doc_dir, self.package_name))
                os.system("doxygen")
                os.system("%s html/index.html" % self.browser)

#i################################################################################
                
    def run(self):
        if self.m_options.overall_doc:
            self.overall_doc()
        else:
            self.make_package_dox_files()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-d", dest="main_directory", type="string", default="..", help="Main directory (default is the parent one)")
parser.add_option("-P", dest="package_name", type="string", help="Name of the package (default are all)")
parser.add_option("-e", dest="browser", type="string", default="f", help="Browser used: f:firefox  g:chrome")
parser.add_option("-o", action="store_true", dest="overall_doc", default=False, help="Generate the overall doc")


(options, args) = parser.parse_args()

if options.package_name or options.overall_doc:
    manager = ABS_package_doc_tester(options)
    manager.run()
else:
    sys.exit("You should provide a type and a name of package !")
