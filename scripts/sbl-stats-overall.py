#! /usr/bin/python

import os
import glob
import argparse
import pdb
import re
import sys

# Project
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

class Project:

    def __init__(self, options):
        self.options = options
        self.sbl = getenv_or_die("SBL_DIR")

        self.exes_cpp = []

        self.exes_cmake = []
        self.num_add_executable = []
        self.num_create_sbl_appli = []
        self.num_create_sbl_program = []

        self.exes_manifest = []

    # todo: count the 2 classes
    def find_exes(self):
        cpp_re = re.compile(r"(?:create_sbl_application|add_executable|create_sbl_program)\((.*)\)")

        cmd = "find %s/*/*/src -name CMakeLists.txt" % self.sbl
        cmakes = os.popen(cmd).readlines()
        num_core=0; num_applis=0
        for cm in cmakes:
            f = open(cm.rstrip(), "r")
            lines = f.readlines()

            for line in lines:
                if re.search(r"\s*\#", line):
                    continue
                # if not (re.search("add_executable", line) or re.search("create_sbl_application", line)): continue

                cpp_rem = cpp_re.search(line)
                if cpp_rem:
                    if re.search("add_executable", line):
                        self.num_add_executable.append(line)
                        print(line)
                        print("WARNING Use create_sbl_program/application instead")
                    elif re.search("create_sbl_application", line): self.num_create_sbl_appli.append(line)
                    elif re.search("create_sbl_program", line): self.num_create_sbl_program.append(line)

                    # print("found", line, cpp_rem.group(2))
                    exes = re.split(r'\s+', cpp_rem.group(1))
                    exes_nosuffix = [ re.sub(r"\.\w+", "", exe) for exe in exes]
                    if len(exes_nosuffix)>1:
                        print("WARNING more than one", exes_nosuffix)
                    #self.exes_cmake.extend(exes_nosuffix) # concatenation at the end of the list
                    self.exes_cmake.append(exes_nosuffix[0])# add only first argument since the other ones in create_sbl_program/application are for the link
                    if re.search("Core", cm):
                        num_core+= 1
                    elif re.search("Applications", cm):
                        num_applis+=1

        print("Num of executables found:")
        print("\t from-cmake:", len(set(self.exes_cmake)), "fom core:", num_core, "from applis:", num_applis)
        print("\t add_executable", len(self.num_add_executable), self.num_add_executable)
        print("\t create_sbl_appli", len(self.num_create_sbl_appli))
        print("\t create_sbl_program:", len(self.num_create_sbl_program), self.num_create_sbl_program)

        cmd = "ls -l %s/Applications/*/src/*/*cpp" % self.sbl
        tmp = os.popen(cmd).readlines()
        cpp_applis = [ os.path.split(cm.rstrip())[1] for cm in tmp]

        cmd = "ls -l %s/Core/*/src/*/*cpp" % self.sbl
        tmp = os.popen(cmd).readlines()
        cpp_core = [ os.path.split(cm.rstrip())[1] for cm in tmp]

        # cmd = "ls -l %s/Models/*/src/*/*cpp" % self.sbl
        # tmp = os.popen(cmd).readlines()
        # cpp_models = [ os.path.split(cm.rstrip())[1] for cm in tmp]

        self.cpp_all = cpp_applis+cpp_core
        self.cpp_all = [re.sub(r"\.cpp", "", cpp) for cpp in self.cpp_all]

        diff = set(self.exes_cmake)-set(self.cpp_all)
        if len(diff)>0:
            print(diff)
            sys.exit("Mismatch in executables")


    def check_install_manifest(self, manifest):
        f = open(manifest, "r")
        lines = f.readlines()
        self.exes_manifest = [ re.sub(r"\.exe", "", os.path.split(line.rstrip())[1]) for line in lines]

        print(manifest, len(self.exes_manifest), len(set(self.exes_manifest)))
        print(set(self.exes_manifest)-set(self.exes_cmake))


    def run(self):
        core = glob.glob(("%s/Core/*" % self.sbl))
        print('Number of packages in Core:', len(core))

        models  = glob.glob( ("%s/Models/*" % self.sbl) )
        print('Number of packages in Models:', len(models))

        applis   = glob.glob( ("%s/Applications/*" % self.sbl) )
        print('Number of packages in Applications:', len(applis))
        print()

        # executables
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        self.find_exes()

        # scripts
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        cmd = "find %s/*/*/scripts -name \'*.py\'" % self.sbl
        pys =  os.popen(cmd).readlines()
        print('Number of python scripts in packages/scripts:', len(pys))

        cmd = "find %s/Applications/*/scripts -name \'*.py\'" % self.sbl
        pys =  os.popen(cmd).readlines()
        print('Number of python scripts in Applications/scripts:', len(pys))

        cmd = "find %s/Core/*/scripts -name \'*.py\'" % self.sbl
        pys =  os.popen(cmd).readlines()
        print('Number of python scripts in Core:', len(pys))

        # print('Number of lines in .hpp files:')
	# find $SBL_DIR -name '*.hpp' | xargs wc -l | grep total
        cmd = "find %s -name \'*.hpp\' | xargs wc -l | grep total" % self.sbl
        tot = os.popen(cmd).readlines()
        print('Number of lines in .hpp files:', tot)

        print()
	# print('Number of lines in .cpp files:')
	# find $SBL_DIR -name '*.cpp' | xargs wc -l | grep total
        cmd = "find %s -name \'*.cpp\' | xargs wc -l | grep total" % self.sbl
        tot = os.popen(cmd).readlines()
        print('Number of lines in .cpp files:', tot)

	# print('Number of lines in .py files:')
	# find $SBL_DIR -name '*.py' | xargs wc -l | grep total
        cmd = "find %s -name \'*.py\' | xargs wc -l | grep total" % self.sbl
        tot = os.popen(cmd).readlines()
        print('Number of lines in .py files:', tot)

#        manifest_apps = "%s/build/install_manifest_apps.txt" % self.sbl
#        self.check_install_manifest(manifest_apps)

	# # /tmp/sbl_doc/
	# print('Number of pages in documentation:')
	# ls $SBL_DIR_DOC/share/doc/SBL/html/*.html | wc -l
	# print('Number of classes:')
	# ls $SBL_DIR_DOC/share/doc/SBL/html/class*.html | wc -l
	# print('Number of structs:')
	# ls $SBL_DIR_DOC/share/doc/SBL/html/struct*.html | wc -ll

# fi
# if [ $# -eq 1 ]
#    then
# 	print("Number of lines in .hpp files of $1")
# 	find $SBL_DIR/*/$1 -name '*.hpp' | xargs wc -l
# 	print("Number of lines in .py files of $1")
# 	find $SBL_DIR/*/$1 -name '*.py' | xargs wc -l
# fi

#options
#i################################################################################

parser = argparse.ArgumentParser(description='My parser')
parser.add_argument('-C', action="store", dest="c", type=int, help="c action")
parser.add_argument('-a', action="store_true", default=False)

options = parser.parse_args()
proj   = Project(options)
proj.run()
