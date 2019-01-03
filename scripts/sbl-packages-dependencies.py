#! /usr/bin/python
# -*- coding: utf-8 -*-

"""
Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France). All rights reserved.

This script lists the dependencies incurred by -- 3 modes:

1. a single cpp file:
 scripts/sbl-packages-dependencies.py -f Applications/Molecular_distances_flexible/src/Molecular_distances_flexible/sbl-rmsd-flexible-motifs.cpp

2. all cpp files from a package:
 scripts/sbl-packages-dependencies.py -p Applications/Molecular_distances_flexible

3. all cpp files found a  list of pacakges listed in a text file
 scripts/sbl-packages-dependencies.py -P list_of_pacakges.txt


The method used is as follows:
1. collect one or more cpp file
2. recursively parse each file, seeking 2 types of includes:
    #include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
    #include "Structural_motifs_conformations_traits.hpp"

3. Recover the pacakge names from the file names

Todo:


Author(s)     : Frederic Cazals <Frederic.Cazals@inria.fr>
"""

import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import pdb

## Accessing environment variable
#i################################################################################

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)


## Main class
#i################################################################################
class Project:

    def __init__(self, options):
        self.options = options

        self.my_home = getenv_or_die("HOME")
        self.sbl = getenv_or_die("SBL_DIR")

        # lists
        self.packages_core = []
        self.packages_models = []
        self.packages_applications = []

        # sets
        self.cpp_files_processed = set()
        self.incl_files_processed = set()
        self.packages_found = set()

    def _list_packages(self, dir):
        packages = []
        cmd = "ls -d %s/%s/*" % (getenv_or_die("SBL_DIR"), dir)
        print "Executing %s" % cmd
        for dir in os.popen(cmd).readlines():
            dir = dir[:-1]
            packages.append(dir)
        return packages

    def list_packages(self):
        self.packages_core = self._list_packages("Core")
        self.packages_models = self._list_packages("Models")
        self.packages_applications = self._list_packages("Applications")
        str =  "Number of  packages in Core/Models/Applications: %d/%d/%d\n\n" % \
            (len(self.packages_core),len(self.packages_models),len(self.packages_applications))
        print str


    def get_package_from_file_name(self, fname):
        self.tmp_re = re.compile(r'(Core|Models|Applications)/([\d\w_]+)')
        rem = self.tmp_re.search( fname )

        if not rem:
            print fname
            sys.exit("Error, exiting")
        return "%s/%s" % (rem.group(1), rem.group(2))


    # To process a list of packages: collect all cpp files, and call the function process_cpp_files()
    def process_packages(self, lpackages):
        lines = open(lpackages).readlines()
        print "Processing the following pacakges:",lines
        found = []
        for line in lines:
            cmd = "find %s/%s -name  \"*.cpp\"" % (self.sbl, line[:-1])
            found = found + os.popen(cmd).readlines()

        self.process_cpp_files( found )

    # To process a list of packages: collect all cpp files, and call the function process_cpp_files()
    def process_package(self, package):
        cmd = "find %s/%s -name  \"*.cpp\"" % (self.sbl, package)
        found = os.popen(cmd).readlines()
        self.process_cpp_files( found )


    # For a list of processed files: find the corresponding pacakge
    # Done with the re self.tmp_re applied to the whole name, as reported by unix find
    def list_packages_from_processed_files(self):
        # list of packages from files
        all = self.cpp_files_processed.union( self.incl_files_processed)
        for ifn in all:
            words = os.path.split(ifn)
            found = []
            for d in ["Core", "Models", "Applications"]:
                cmd = "find %s/%s -name  %s" % (self.sbl, d, words[1])
                found = found +  os.popen(cmd).readlines()
            if len(found) != 1 and not self.options.duplicated_names_valid:
                print "\n\nMore than one file with the same name, exiting:"
                sys.exit( found)

            for fname in found:
                self.packages_found.add( self.get_package_from_file_name(fname) )

        print "Summary:"
        print("Num files processed: ",len(self.incl_files_processed))
        print("Packages found:", len(self.packages_found), self.packages_found)


    # Main function,which calls _rec_process_file()
    def process_cpp_files(self, files):

        # cleanup: remove spurious cpp files
        clean = []
        for ifn in files:
            if not (re.search("build", ifn) or re.search("CMake", ifn) or re.search("Compiler", ifn)):
                clean.append(ifn.rstrip())

        # init DS
        self.cpp_files_processed = set()
        self.incl_files_processed = set()
        self.packages_found = set()

        # recursive processing of included files, starting from a cpp file
        for ifn in clean:
            self.cpp_files_processed.add(ifn)
            self._rec_process_file(ifn)

        self.list_packages_from_processed_files()



    # resursive inclusion parsing. note that there are 2 types of includes:
    #include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
    #include "Structural_motifs_conformations_traits.hpp"
    def _rec_process_file(self, fname):
        if fname in self.incl_files_processed:
            return

        # first add to the list of processed files
        if  re.search(".hpp", fname): self.incl_files_processed.add(fname)

        # rem.group(1): group rem.group(2): fname
        #include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
        self.include_nloc_re = re.compile(r'#include <SBL/([\d\w_]+)/([\d\w_-]+.[\w]+)')

        #include "Structural_motifs_conformations_traits.hpp"
        self.include_loc_re = re.compile(r'#include "([\d\w_-]+.[\w]+)"')

        #print "processing this one ",fname
        fp = open(fname, "r")
        lines = fp.readlines()

        for line in lines:
            nloc_rem = self.include_nloc_re.search(line)
            loc_rem = self.include_loc_re.search(line)

            # recursive file inclusion
            tmp = ""
            if nloc_rem:
                tmp = nloc_rem.group(2)
            elif loc_rem:
                #print "here",line
                #print loc_rem.group(1)
                tmp = loc_rem.group(1)
                #pdb.set_trace()

            if tmp == "": continue
            found = []
            for d in ["Core", "Models", "Applications"]:
                cmd = "find %s/%s -name  %s" % (self.sbl, d, tmp)
                found = found +  os.popen(cmd).readlines()

            # for the files (but not the directories): recurse
            for ifile in found:
                if os.path.isfile( ifile[:-1] ):
                    self._rec_process_file(ifile[:-1])


    def run(self):
        self.list_packages()

        if self.options.ifname:
            self.process_cpp_files([ self.options.ifname])
        elif self.options.package:
            self.process_package(  self.options.package )
        elif self.options.packages:
            self.process_packages(  self.options.packages )

        sys.exit()

        try:
            fp = open(self.options.ifname, "r")
        except IOError:
            print "Fatal error, as I Could not open ",self.options.ifname
        else:
            self.process_file(self.options.ifname)


# main
#i################################################################################

parser = OptionParser()

# some action
parser.add_option("-d", action="store_true", dest="duplicated_names_valid", default=False, help="Allow duplicated filenames. Default is nope")

# one input cpp file
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="File to be process")

# one package
parser.add_option("-p", "--pack", dest="package", help="Package to process")

# a list of packages
parser.add_option("-P", "--packs", dest="packages", help="Packages to process")



(options, args) = parser.parse_args()

proj = Project(options)
proj.run()
