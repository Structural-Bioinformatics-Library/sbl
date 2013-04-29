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

        self.browser = options.browser

## Accessing environment variable
#i################################################################################
    def getenv(self, name):
        if not(name in os.environ.keys()):
            return "NULL"
        else:
            return os.environ.get(name)

#i################################################################################

    def make_package_dox_files(self):

        # test whether the var exists
        main_dir = self.getenv("ABS_SOFT_SUITE")
        if main_dir in "NULL":
            main_dir = self.main_directory

        main_doc_dir = "%s/Documentation/package-config-files" % main_dir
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

        self.make_package_dox_files()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-d", dest="main_directory", type="string", default="..", help="Main directory (default is the parent one)")
parser.add_option("-P", dest="package_name", type="string", help="Name of the package (default are all)")
parser.add_option("-e", dest="browser", type="string", default="NULL", help="Execute also the doxygen command and launch html/index.html using the mentioned web browser")

(options, args) = parser.parse_args()

if options.package_name:
    manager = ABS_package_doc_tester(options)
    manager.run()
else:
    sys.exit("You should provide a type and a name of package !")
