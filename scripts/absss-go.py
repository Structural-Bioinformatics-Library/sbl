#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb

class ABS_go:

    def __init__(self, options):
        self.m_options = options

        self.abs_software_suite = options.abs_software_suite
        if self.abs_software_suite in "NULL":
            self.abs_software_suite = self.getenv("ABSSS_DIR")
        if self.abs_software_suite in "NULL":
            sys.exit("Environment variable ABSSS_DIR is not defined !")

        if self.m_options.package:
            self.package = self.m_options.package
        else:
            sys.exit("Please provides a package name (-p) !")

        if self.m_options.section:
            self.section = self.m_options.section
        else:
            sys.exit("Please provides a section name (-s [doc, examples, include, src, tests]) !")

        self.go_path = self.get_path()

#i################################################################################
    def getenv(self, name):
        if not(name in os.environ.keys()):
            return "NULL"
        else:
            return os.environ.get(name)

#i################################################################################
    def is_in_part(self, part):
        
        find_cmd = "find %s/%s -mindepth 1 -maxdepth 1" % (self.abs_software_suite, part)
        for path in os.popen(find_cmd).readlines():
            rem_package_name = re.search(r'ABS-.+/(.+)', path)
            if rem_package_name.group(1) in self.package:
                return True;

        return False

#i################################################################################

    def get_core_type(self, go_path):

        find_cmd = "find %s -mindepth 1 -maxdepth 1" % (go_path)
        for path in os.popen(find_cmd).readlines():
            rem_package_name = re.search(r'CADS', path)
            if rem_package_name:
                return "CADS"
            rem_package_name = re.search(r'GT', path)
            if rem_package_name:
                return "GT"
            rem_package_name = re.search(r'CSB', path)
            if rem_package_name:
                return "CSB"
            rem_package_name = re.search(r'STATS', path)
            if rem_package_name:
                return "STATS"

        sys.exit("Warning: bad architecture of package !")

#i################################################################################

    def get_path(self):

        go_path = self.abs_software_suite
        
        if self.is_in_part("ABS-core"):
            go_path += "/ABS-core/" + self.package
            if self.section in "doc":
                return go_path + "/doc/" + self.package
            elif self.section in "examples":
                return go_path + "/examples/" + self.package
            elif self.section in "tests":
                return go_path + "/tests/" + self.package
            elif self.section in "include":
                go_path += "/include/"
                return go_path + self.get_core_type(go_path)
            else:
                sys.exit("Please provides a valid section name (-s [doc, examples, include, tests]) !")
        
        if self.is_in_part("ABS-models"):
            go_path += "/ABS-models/" + self.package
            if self.section in "doc":
                return go_path + "/doc/" + self.package
            elif self.section in "include":
                return go_path + "/include/ABS-models"
            else:
                sys.exit("Please provides a valid section name (-s [doc, include]) !")

        if self.is_in_part("ABS-applications"):
            go_path += "/ABS-applications/" + self.package
            if self.section in "doc":
                return go_path + "/doc/" + self.package
            elif self.section in "src":
                return go_path + "/src"
            else:
                sys.exit("Please provides a valid section name (-s [doc, src]) !")
            
        sys.exit("Please provides a valid package name (-p) !")
                

#i################################################################################
                
    def run(self):

        os.chdir(self.go_path)



# main
#i################################################################################

parser = OptionParser()

parser.add_option("-w", dest="abs_software_suite", default="NULL", help="Working directory pointing to the root of the project (type andrea for andrea's project)")
parser.add_option("-p", dest="package", help="Package where to move")
parser.add_option("-s", dest="section", help="Section of the package [doc, examples, include, src, tests]")


(options, args) = parser.parse_args()

manager = ABS_go(options)
manager.run()
