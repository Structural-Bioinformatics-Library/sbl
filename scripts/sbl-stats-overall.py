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
        self.all_exes = []

    def find_exes(self):
        cpp_re = re.compile("(?:create_sbl_application|add_executable)\((.*)\)")

        cmd = "find %s/*/*/src -name CMakeLists.txt" % self.sbl
        cmakes = os.popen(cmd).readlines()
        for cm in cmakes:
            f = open(cm.rstrip(), "r")
            lines = f.readlines()

            for line in lines:
                if re.search("\s*\#", line):
                    continue
                # if not (re.search("add_executable", line) or re.search("create_sbl_application", line)): continue

                cpp_rem = cpp_re.search(line)
                if cpp_rem:
                    # print("found", line, cpp_rem.group(2))
                    exes = re.split('\s+', cpp_rem.group(1))
                    exes_nosuffix = [ re.sub("\.\w+", "", exe) for exe in exes]
                    self.all_exes.extend(exes_nosuffix)
        print("Num of executables found:", len(set(self.all_exes)))

        cmd = "ls -l %s/Applications/*/src/*/*cpp" % self.sbl
        tmp = os.popen(cmd).readlines()
        cpp_applis = [ os.path.split(cm.rstrip())[1] for cm in tmp]

        cmd = "ls -l %s/Core/*/src/*/*cpp" % self.sbl
        tmp = os.popen(cmd).readlines()
        cpp_core = [ os.path.split(cm.rstrip())[1] for cm in tmp]

        # cmd = "ls -l %s/Models/*/src/*/*cpp" % self.sbl
        # tmp = os.popen(cmd).readlines()
        # cpp_models = [ os.path.split(cm.rstrip())[1] for cm in tmp]

        cpp_all = cpp_applis+cpp_core
        cpp_all = [re.sub("\.cpp", "", cpp) for cpp in cpp_all]

        diff = set(self.all_exes)-set(cpp_all)
        if len(diff)>0:
            print(diff)
            sys.exit("Mismatch in executables")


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
