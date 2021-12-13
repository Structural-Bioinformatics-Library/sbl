#! /usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France). All rights reserved.

This script lists the dependencies incurred by -- 3 modes:

1. a single cpp file:
 scripts/sbl-packages-dependencies.py -f Applications/Molecular_distances_flexible/src/Molecular_distances_flexible/sbl-rmsd-flexible-motifs.cpp

2. all cpp files from a package:
 scripts/sbl-packages-dependencies.py -p Applications/Molecular_distances_flexible -w

3. all cpp files found a  list of pacakges listed in a text file
 scripts/sbl-packages-dependencies.py -P list_of_pacakges.txt


The method used is as follows:
1. collect one or more cpp file
2. recursively parse each file, seeking 2 types of includes:
    #include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
    #include "Structural_motifs_conformations_traits.hpp"

3. Recover the pacakge names from the file names

Todolist:
* incorporate function list_dependencies_of_package() from sbl-package-manager.py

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


## SBL_package and SBL_packages
#i################################################################################

#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
class SBL_package:

    # In $SBL_DIR/doc/SBL/Doxyfile: macros  sbl_new_*_package
    # Each declaration has 3 params, separated by 2 commas
    # \sbl_new_IO_package{Multiple_archives_serialization, F. Cazals and T. Dreyfus, Boost based framework for serializing a data structure over multiple files.}
    def __init__(self, dox_fname):

        self.newpack_re = re.compile(r'sbl_new_([\w_-]+)_package{(.+)}')
        self.set_from_dox_fname(dox_fname)

    def set_from_dox_fname(self, dox_fname):
        # the line containing the declarion may be the first or second one, typically
        lines = open(dox_fname).readlines()

        # grab the block /** bla bla  */
        #block = ""
        for line in lines:
            if re.search(r'sbl_new_([\w_-]+)_package', line):
                break

        rem = self.newpack_re.search( line )
        if not rem:
            pdb.set_trace()
            print( ("Second line of file %s does not declare a new SBL package" % dox_fname) )
            sys.exit()
        all = re.split(",", rem.group(2))

        self.pack_group = rem.group(1)
        self.pack_name = all[0]
        self.who = all[1]
        self.brief = all[2]

    @staticmethod
    def infer_package_from_processed_fname(fname):
        tmp_re = re.compile(r'(Core|Models|Applications)/([\d\w_]+)')
        rem = tmp_re.search( fname )

        if not rem:
            print(fname)
            sys.exit("Error, exiting")
        return "%s/%s" % (rem.group(1), rem.group(2))


#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
class SBL_packages:

    def __init__(self, options):
        self.options = options

        # lists
        self.packages_core = []
        self.packages_models = []
        self.packages_applications = []

        self.packages_idcards = set()

        print("+++SBL_packages:bulding database")
        self.packages_core_str = self._list_all_packages("Core")
        self.packages_models_str = self._list_all_packages("Models")
        self.packages_applications_str = self._list_all_packages("Applications")

        str =  "Number of  packages listed in Core/Models/Applications: %d/%d/%d\n" % \
            (len(self.packages_core_str),len(self.packages_models_str),len(self.packages_applications_str))
        print(str)
        print("Number of packages whose id card were determined from user manuals:",len(self.packages_idcards))
        print("---SBL_packages\n\n")

    def _list_all_packages(self, dir):
        packages = []
        cmd = "ls -d %s/%s/*" % (getenv_or_die("SBL_DIR"), dir)
        print("Executing %s" % cmd)
        for dir in os.popen(cmd).readlines():
            dir = dir.rstrip()
            packages.append(dir)

            cmd = "find %s -name UserManual.dox" % dir
            lines = os.popen(cmd).readlines()
            if len(lines) != 1:
                if self.options.warning:
                    print("WARNING: could not find UserManual.dox for %s" % dir)
                else:
                    sys.exit( ("Could not find UserManual.dox for %s" % dir) )
            else:
                dox_file = lines[0].rstrip()
                sbl_pack = SBL_package(dox_file)
                self.packages_idcards.add(sbl_pack)
        return packages


    # For a list of processed files: find the corresponding pacakge
    # Done with the re self.tmp_re applied to the whole name, as reported by unix find
    def infer_packages_used_from_processed_files(self, files):
        # list of packages from files

        sbl = getenv_or_die("SBL_DIR")
        packages_found = set()
        for ifn in files:
            words = os.path.split(ifn)
            found = []
            for d in ["Core", "Models", "Applications"]:
                cmd = "find %s/%s -name  %s" % (sbl, d, words[1])
                found = found +  os.popen(cmd).readlines()
            if len(found) != 1 and not self.options.warning:
                print("\n\nMore than one file with the same name, exiting:")
                sys.exit( found)

            for fname in found:
                pack_name = SBL_package.infer_package_from_processed_fname(fname)
                packages_found.add( pack_name )
                # todo: use pack_name to retrieve info from self.sbl_packages

        print("Summary for this request:")
        print("Num files processed: ",len(files))
        print("Packages used:", len(packages_found), packages_found)
        return packages_found

## Processing py files
#i################################################################################
class PY_file_processor:

    def __init__(self, options):
        self.options = options
        self.sbl = getenv_or_die("SBL_DIR")

        self.hits = set()

    def rec_process_py_file(self, ifile):

        lines = open(ifile.rstrip(), "r").readlines()

        self.sbl_import_re = re.compile(r'from SBL\s+import\s+([\d\w_-]+)')
        for line in lines:
            rem = self.sbl_import_re.search(line)
            if rem:
                #pdb.set_trace()
                #print("found", rem.group(1))
                self.hits.add(ifile)

                # eg: from SBL import PALSE -> locate PALSE.py and add to list of hits
                cmd = "find %s -name  %s.py" % (self.sbl, rem.group(1))
                found = os.popen(cmd).readlines()
                self.hits.add(found[0].rstrip())


    def process_py_files(self, files):

        for ifile in files:
            self.rec_process_py_file(ifile)

        # final analysis of packages used
        pack_manager = SBL_packages(self.options)
        self.packages_found = pack_manager.infer_packages_used_from_processed_files( list(self.hits))
        return self.packages_found

## Processing cpp files
#i################################################################################
class CPP_file_processor:

    def __init__(self, options):
        self.options = options
        self.sbl = getenv_or_die("SBL_DIR")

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
            self._rec_process_cpp_file(ifn)

        # final analysis of packages used
        all = self.cpp_files_processed.union( self.incl_files_processed)

        pack_manager = SBL_packages(self.options)
        self.packages_found = pack_manager.infer_packages_used_from_processed_files(all)
        return self.packages_found

    # resursive inclusion parsing. note that there are 2 types of includes:
    #include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
    #include "Structural_motifs_conformations_traits.hpp"
    def _rec_process_cpp_file(self, fname):
        if fname in self.incl_files_processed:
            return

        # first add to the list of processed files
        if  re.search(".hpp", fname): self.incl_files_processed.add(fname)

        # rem.group(1): group rem.group(2): fname
        #include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
        self.include_nloc_re = re.compile(r'#include <SBL/([\d\w_]+)/([\d\w_-]+.[\w]+)')

        #include "Structural_motifs_conformations_traits.hpp"
        self.include_loc_re = re.compile(r'#include "([\d\w_-]+.[\w]+)"')

        #print("processing this one ",fname)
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
                #print("here",line)
                #print(loc_rem.group(1))
                tmp = loc_rem.group(1)

            if tmp == "": continue
            found = []
            for d in ["Core", "Models", "Applications"]:
                cmd = "find %s/%s -name  %s" % (self.sbl, d, tmp)
                found = found +  os.popen(cmd).readlines()

            # for the files (but not the directories): recurse
            for ifile in found:
                if os.path.isfile( ifile[:-1] ):
                    self._rec_process_cpp_file(ifile[:-1])




## Main class
#i################################################################################
class SBL_packages_dependencies:

    def __init__(self, options):
        self.options = options
        self.sbl = getenv_or_die("SBL_DIR")
        #self.my_home = getenv_or_die("HOME")

        # sets
        self.cpp_files_processed = set()
        self.incl_files_processed = set()
        self.packages_found = set()

        self.sbl_packages = SBL_packages(options)

    # To process a list of packages: collect all cpp files, and call the function process_cpp_files()
    def process_packages(self, lpackages):
        lines = open(lpackages).readlines()
        print("Processing the following pacakges:",lines)
        cpp_found = []
        py_found = []
        for line in lines:
            if re.search("^#", line): continue

            cmd = "find %s/%s -name  \"*.cpp\"" % (self.sbl, line[:-1])
            cpp_found = cpp_found + os.popen(cmd).readlines()

            cmd = "find %s/%s -name  \"*.py\"" % (self.sbl, line[:-1])
            py_found = py_found + os.popen(cmd).readlines()

        # process all cpp files collected
        cpp_proc = CPP_file_processor(self.options)
        cpp_packs = cpp_proc.process_cpp_files(cpp_found)

        py_proc = PY_file_processor(self.options)
        py_packs = py_proc.process_py_files(py_found)

        # Final list of pacakge used, from cpp and py files
        print(lines)
        print("\n\nFinal list of packages used, from cpp and py files")
        all_packs = py_packs.union(cpp_packs)
        print(len(all_packs), all_packs)

    # To process a list of packages: collect all cpp files, and call the function process_cpp_files()
    def process_package(self, package):

        # cpp files in the package
        cmd = "find %s/%s -name  \"*.cpp\"" % (self.sbl, package)
        cpp_found = os.popen(cmd).readlines()

        cpp_proc = CPP_file_processor(self.options)
        cpp_proc.process_cpp_files(cpp_found)

        # py files in the package
        cmd = "find %s/%s -name  \"*.py\"" % (self.sbl, package)
        py_found = os.popen(cmd).readlines()

        py_proc = PY_file_processor(self.options)
        py_proc.process_py_files(py_found)

    def run(self):

        print("+++SBL_packages_dependencies:starting analysis")
        if self.options.ifname:

            cpp_proc = CPP_file_processor(self.options)
            cpp_packs = cpp_proc.process_cpp_files( [ self.options.ifname] )

            print("\n\nFinal list of packages used, from cpp and py files")
            print(len(cpp_packs), cpp_packs)


        elif self.options.package:
            self.process_package(  self.options.package )
        elif self.options.packages:
            self.process_packages(  self.options.packages )

        print("---SBL_packages_dependencies\n")

# main
#i################################################################################

parser = OptionParser()

# some action
parser.add_option("-w", action="store_true", dest="warning", default=False, help="Warning instead of abort")

# one input cpp file
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="File to be process")

# one package
parser.add_option("-p", "--pack", dest="package", help="Package to process")

# a list of packages
parser.add_option("-P", "--packs", dest="packages", help="Packages to process")



(options, args) = parser.parse_args()

proj = SBL_packages_dependencies(options)
proj.run()
