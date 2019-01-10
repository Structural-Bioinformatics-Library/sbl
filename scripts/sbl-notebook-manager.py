#!/usr/bin/python

"""Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France). All rights reserved.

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

env = SBL.get_env_or_die("SBL_DIR")
def get_package(package_name):
    if os.path.exists("%s/Applications/%s" % (env, package_name)) and os.path.exists("%s/Applications/%s/demos/%s.ipynb" % (env, package_name, package_name)):
        return "%s/Applications/%s" % (env, package_name), package_name
    if os.path.exists("%s/Core/%s" % (env, package_name)) and os.path.exists("%s/Core/%s/demos/%s.ipynb" % (env, package_name, package_name)):
        return "%s/Core/%s" % (env, package_name), package_name
    if os.path.exists("%s/Models/%s" % (env, package_name)) and os.path.exists("%s/Models/%s/demos/%s.ipynb" % (env, package_name, package_name)):
        return "%s/Models/%s" % (env, package_name), package_name
    return None
    
def get_packages(packages_list):
    packages = []
    fp = open(packages_list)
    for line in fp:
        P = get_package(line.replace("\n", ""))
        if P:
            packages.append(P)
    fp.close()
    return packages
    
def get_all_packages():
    
    packages = []
    dirs = os.listdir("%s/Applications" % env)
    dirs.extend(os.listdir("%s/Core" % env))
    dirs.extend(os.listdir("%s/Models" % env))
    for p in dirs:
        P = get_package(p)
        if P:
            packages.append(P)
    return packages
    
def make_html_file(package, name):
    print("Generating html file %s/demos/%s.html" % (package, name))
    cmd = "ipython nbconvert --to=html --ExecutePreprocessor.enabled=True %s/demos/%s.ipynb" % (package, name)
    os.system(cmd)
    if os.path.exists("%s/demos/%s.html" % (package, name)):
        return "%s/demos/%s.html" % (package, name)
    else:
        return None
    
def update_notebook(package, name, html_file):
    print("Updating notebook %s/doc/SBL/%s/jupyter.html" % (package, name))
    shutil.copyfile(html_file, "%s/doc/SBL/%s/jupyter.html" % (package, name))
    
    
def check_notebook(html_file):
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

# main
#i################################################################################

parser = OptionParser()
parser.add_option("-p","--package", dest="package_name", type="string", help="Name of the package containing the ipynb file")
parser.add_option("-P","--Packages", dest="packages_list", type="string",  help="Filepath to a text file listing the packages containing ipynb files")
parser.add_option("-A","--All", dest="all_packages", action="store_true", default=False, help="Parse all packages and find all packages containing a ipynb file")
parser.add_option("-m","--mode", dest="mode", type="string",  default="all", help="Mode : update|check|all")

(options, args) = parser.parse_args()

print("Gathering packages")

packages = []
if options.package_name:
    P = get_package(options.package_name)
    if P:
        packages.append(P)
if options.packages_list:
    packages.extend(get_packages(options.packages_list))
if options.all_packages:
    packages = get_all_packages()

packages = sorted(set(packages))

stats = []
for P, N in packages:
    f = make_html_file(P, N)
    if f is None:
        stats.append((N, 0, 0))
    else:
        if options.mode == "update" or options.mode == "all":
            update_notebook(P, N, f)
            if options.mode == "check" or options.mode == "all":
                tot, checked = check_notebook(f)
                stats.append((N, tot, checked))

for N, tot, checked in stats:
    if tot == 0:
        print("%s : not able to generate the html file" % N)
    else:
        print("%s : %d/%d checked" % (N, checked, tot))
