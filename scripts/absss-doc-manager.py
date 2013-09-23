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
                   
        self.internal_docs = options.internal_docs

        self.list_packages = options.list_packages

        self.abs_software_suite = self.getenv("ABS_SOFT_SUITE")
        if self.abs_software_suite in "NULL":
            sys.exit("ABS_SOFT_SUITE environment variable is not defined !")

#i################################################################################
    def getenv(self, name):
        if not(name in os.environ.keys()):
            return "NULL"
        else:
            return os.environ.get(name)

#i################################################################################
    def list_part_packages(self, part_name):

        find_cmd = "find %s/%s -mindepth 1 -maxdepth 1" % (self.abs_software_suite, part_name)
        for path in os.popen(find_cmd).readlines():
            rem_package_name = re.search(r'ABS-.+/(.+)', path)
            print rem_package_name.group(1)



#i################################################################################
    def list_core_packages(self):

        print "\n###################"
        print "#ABS-core packages#"
        print "###################\n"
        self.list_part_packages("ABS-core")


#i################################################################################
    def list_models_packages(self):

        print "\n#####################"
        print "#ABS-models packages#"
        print "#####################\n"
        self.list_part_packages("ABS-models")


#i################################################################################
    def list_applications_packages(self):

        print "\n###########################"
        print "#ABS-applications packages#"
        print "###########################\n"
        self.list_part_packages("ABS-applications")


#i################################################################################
    def list_all_packages(self):

        self.list_core_packages()
        self.list_models_packages()
        self.list_applications_packages()

#i################################################################################
    def overall_doc(self):
        # test whether the var exists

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

        if self.list_packages:
            self.list_all_packages()
        else:
            self.overall_doc()



# main
#i################################################################################

parser = OptionParser()

parser.add_option("-i", action="store_true", dest="internal_docs", default=False, help="Make the internal version of the documentation")
parser.add_option("-b", dest="browser", choices=["NULL", "f","g","c"], default="NULL", help="Browser used: f:firefox  g:google c:chrome")
parser.add_option("-l", action="store_true", dest="list_packages", default=False, help="List the available packages")


(options, args) = parser.parse_args()

manager = ABS_package_doc_manager(options)
manager.run()
