#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


class ABS_package_doxygen_layout_updater:

    def __init__(self, main_directory):

        self.main_directory = main_directory

#i################################################################################

    def update_all_doxyfiles_of_abs_core(self):

        for package in os.listdir("%s/ABS-core" % self.main_directory):
            os.system("cp %s/Documentation/ABSPackageDoxygenLayout.xml %s/ABS-core/%s/doc/%s/DoxygenLayout.xml" % (self.main_directory, self.main_directory, package, package))
        

#i################################################################################

    def update_all_doxyfiles_of_abs_models(self):

        for package in os.listdir("%s/ABS-models" % self.main_directory):
            os.system("cp %s/Documentation/ABSPackageDoxygenLayout.xml %s/ABS-models/%s/doc/%s/DoxygenLayout.xml" % (self.main_directory, self.main_directory, package, package))

#i################################################################################

    def update_all_doxyfiles_of_abs_applications(self):

        for package in os.listdir("%s/ABS-applications" % self.main_directory):
            os.system("cp %s/Documentation/ABSPackageDoxygenLayout.xml %s/ABS-applications/%s/doc/%s/DoxygenLayout.xml" % (self.main_directory, self.main_directory, package, package))

#i################################################################################

    def update_all_doxyfiles(self):

        self.update_all_doxyfiles_of_abs_core()
        self.update_all_doxyfiles_of_abs_models()
        self.update_all_doxyfiles_of_abs_applications()
        
#i################################################################################

    def run(self):

        self.update_all_doxyfiles()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-d", dest="main_directory", type="string", default="..", help="Main directory (default is the parent one)")

(options, args) = parser.parse_args()

manager = ABS_package_doxygen_layout_updater(options.main_directory)
manager.run()
