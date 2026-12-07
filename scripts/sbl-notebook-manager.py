#!/usr/bin/env python3

"""
This script compiles the notebooks of input packages, and can either
check or update the output html page. One can :

-- give a simple package name :

./sbl-notebook-manager.py -p Space_filling_model_interface

-- give a text file listing package names

./sbl-notebook-manager.py -P packages.txt

-- indicate to compile all existing notebooks

./sbl-notebook-manager.py -A

It is possible to only check (option -m check) or to only update the
html file (option -m update). If no option is specified (or if option
"-m all" is specified), then the script both checks and updates all
input notebooks.

"""

import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import pdb
import time
import shutil
import SBL

class Notebook_manager:

    def __init__(self, options):
        self.options = options
        self.sbl  = SBL.get_env_or_die("SBL_DIR")
        #self.ipython3 = "ipython3"
        self.ipython3 = "jupyter"

        # a list of pairs
        # [('/user/fcazals/home/projects/proj-soft/sbl/Applications/Structural_motifs', 'Structural_motifs')]
        self.packages_path_name  = []

    def get_package(self, package_name):
        if os.path.exists("%s/Applications/%s" % (self.sbl, package_name)) and \
           os.path.exists("%s/Applications/%s/demos/%s.ipynb" % (self.sbl, package_name, package_name)):
            return "%s/Applications/%s" % (self.sbl, package_name), package_name
        if os.path.exists("%s/Core/%s" % (self.sbl, package_name)) and \
           os.path.exists("%s/Core/%s/demos/%s.ipynb" % (self.sbl, package_name, package_name)):
            return "%s/Core/%s" % (self.sbl, package_name), package_name
        if os.path.exists("%s/Models/%s" % (self.sbl, package_name)) and \
           os.path.exists("%s/Models/%s/demos/%s.ipynb" % (self.sbl, package_name, package_name)):
            return "%s/Models/%s" % (self.sbl, package_name), package_name
        return None

    def get_packages(self, packages_list):
        packages = []
        fp = open(packages_list)
        for line in fp:
            P = get_package(line.replace("\n", ""))
            if P:
                packages.append(P)
        fp.close()
        return packages

    def get_all_packages(self):
        packages = []
        dirs = os.listdir("%s/Applications" % self.sbl)
        dirs.extend(os.listdir("%s/Core" % self.sbl))
        dirs.extend(os.listdir("%s/Models" % self.sbl))
        for p in dirs:
            P = get_package(p)
            if P:
                packages.append(P)
        return packages

    def make_html_file(self, package, name):
        # print("Generating html file %s/demos/%s.html" % (package, name))
        # cmd = "%s nbconvert --to=html --ExecutePreprocessor.enabled=True %s/demos/%s.ipynb" % \
        #     (self.ipython3, package, name)
        # os.system(cmd)
        # if os.path.exists("%s/demos/%s.html" % (package, name)):
        #     return "%s/demos/%s.html" % (package, name)
        # else:
        #     return None

        print("Generating html file %s/demos/%s.html" % (package, name))
        os.chdir( ("%s/demos" % package) )
        cmd = "%s nbconvert --to=html --ExecutePreprocessor.enabled=True %s.ipynb" % (self.ipython3, name)
        if self.options.timeout:
            cmd += " --ExecutePreprocessor.timeout=%d " %  int(self.options.timeout)

        print( ("Executing: %s" % cmd) )
        os.system(cmd)

        if os.path.exists( ("%s.html" % name) ):
            return "%s/demos/%s.html" % (package, name)
        else:
            return None



    def update_notebook_html_file(self, package, name, html_file):
        print("Updating notebook %s/doc/SBL/%s/jupyter.html" % (package, name))
        shutil.copyfile(html_file, "%s/doc/SBL/%s/jupyter.html" % (package, name))


    def check_notebook(self, html_file):
        print("Checking file %s" % html_file)
        calculationStarted = False
        findTrouble = []
        fp = open(html_file)
        for line in fp:
            if not calculationStarted:
                if re.search("Marker\s*:\s*Calculation\s+Ended", line):
                    findTrouble.append(True)
                elif re.search("Marker\s*:\s*Calculation\s+Started", line):
                    calculationStarted = True
            else:
                if re.search("Marker\s*:\s*Calculation\s+Started", line):
                    findTrouble.append(True)
                elif re.search("Marker\s*:\s*Calculation\s+Ended", line):
                    calculationStarted = False
                    findTrouble.append(False)

        if calculationStarted:
            findTrouble.append(True )

        fp.close()

        n = 0
        for ft in findTrouble:
            if not ft:
                n += 1
        return len(findTrouble), n



    def list_all_notebooks(self):
        cmd = "find %s -type f \( -iname \"*.ipynb\" -and -not -iname \"\.ipynb\" -and -not -iname \"*checkpoint*\" \)" % self.sbl
        lines = os.popen(cmd).readlines()
        for line in lines: print(line.rstrip())

        # merging all jupyter files
        cmd = "find %s -iname jupyter.html" % self.sbl
        lines = os.popen(cmd).readlines()
        cmd = "pandoc -s "
        for line in lines:
            cmd += "%s " % line.rstrip()
        cmd += " -o jupyter-all.html"
        os.system(cmd)
        print(cmd)

    def join_all_notebooks(self):
        # use ipynb files -- not a good idea since files are too large
        #cmd = "find %s -type f \( -iname \"*.ipynb\" -and -not -iname \"\.ipynb\" -and -not -iname \"*checkpoint*\" \)" % self.sbl
        #lines = os.popen(cmd).readlines()

        # use html files
        cmd = "find %s -iname jupyter.html" % self.sbl
        lines = os.popen(cmd).readlines()

        cmd = "pandoc -s " # output is standalone file
        for line in lines:
            cmd += "%s " % line.rstrip()
        cmd += " -o jupyter-all.html"
        os.system(cmd)
        print(cmd)

    def run(self):

        if self.options.list_packages:
            self.list_all_notebooks()
            return
        if self.options.join_notebooks:
            self.join_all_notebooks()
            return


        print("Gathering packages")
        if options.package_name:
            P = self.get_package(options.package_name)
            if P:
                self.packages_path_name.append(P)
        if options.packages_list:
            self.packages_path_name.extend(get_packages(options.packages_list))
        if options.all_packages:
            self.packages_path_name = self.get_all_packages()

        self.packages_path_name = sorted(set(self.packages_path_name))
        stats = []
        for P, N in self.packages_path_name:
            #pdb.set_trace()
            f = self.make_html_file(P, N)
            if f is None:
                stats.append((N, 0, 0))
            else:
                if options.mode == "update" or options.mode == "all":
                    self.update_notebook_html_file(P, N, f)
                    if options.mode == "check" or options.mode == "all":
                        tot, checked = self.check_notebook(f)
                        stats.append((N, tot, checked))

        for N, tot, checked in stats:
            if tot == 0:
                print("%s : not able to generate the html file" % N)
            else:
                print("%s : %d/%d checked" % (N, checked, tot))


# main
#i################################################################################

parser = OptionParser()
parser.add_option("-p","--package", dest="package_name", type="string", help="Name of the package containing the ipynb file--name and not location")
parser.add_option("-P","--Packages", dest="packages_list", type="string",  help="Filepath to a text file listing the packages containing ipynb files")
parser.add_option("-A","--All", dest="all_packages", action="store_true", default=False, help="Parse all packages and find all packages containing a ipynb file")
parser.add_option("-m","--mode", dest="mode", type="string",  default="all", help="Mode : update|check|all")
parser.add_option("-L","--list", dest="list_packages", action="store_true", default=False, help="List packages with a notebook")
parser.add_option("-j","--join", dest="join_notebooks", action="store_true", default=False, help="Join all notebooks into single html file")

parser.add_option("-t","--timeout", dest="timeout", type="string", help="Time out in seconds")

(options, args) = parser.parse_args()
proj = Notebook_manager(options)
proj.run()
