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
        cmd = "find %s/*/*/src -name \'*.cpp\'" % self.sbl
        exes = os.popen(cmd).readlines()
        cpp_names_a = [os.path.split(s.rstrip())[1] for s in exes]
        print('Number of cpp executables:', len(exes))

        cmd = "find %s/*/*/src -name CMakeLists.txt | xargs ack --no-color \"add_executable|create_sbl_application\" | ack -v \#" % self.sbl
        lines = os.popen(cmd).readlines()
        cpp_re = re.compile("([\w\d_-]+(\.cpp)?)")
        cpp_names_b = []
        for line in lines:
            cpp_rem = cpp_re.search(line)
            if cpp_rem:
                cpp_names_b.append(cpp_rem.group(1))
            else:
                print("pb"); sys.exit(line)
        cpp_names_c = set([os.path.split(s.rstrip())[1] for s in lines])
        #pdb.set_trace()
        print("Num add_executable o create_sbl_application", len(lines))
        print(set(cpp_names_a)-set(cpp_names_b))
        print(len(cpp_names_a), len(cpp_names_b), len(cpp_names_c))
        sys.exit()

        # scripts
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        cmd = "find %s/*/*/scripts -name \'*.py\'" % self.sbl
        pys =  os.popen(cmd).readlines()
        print('Number of python scripts:', len(pys))

        cmd = "find %s/Applications/*/scripts -name \'*.py\'" % self.sbl
        pys =  os.popen(cmd).readlines()
        print('Number of python scripts in Applications:', len(pys))

        cmd = "find %s/Core/*/scripts -name \'*.py\'" % self.sbl
        pys =  os.popen(cmd).readlines()
        print('Number of python scripts in Core:', len(pys))


	# print('Number of lines in .hpp files:')
	# find $SBL_DIR -name '*.hpp' | xargs wc -l | grep total
	# print('Number of lines in .cpp files:')
	# find $SBL_DIR -name '*.cpp' | xargs wc -l | grep total
	# print('Number of lines in .py files:')
	# find $SBL_DIR -name '*.py' | xargs wc -l | grep total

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
