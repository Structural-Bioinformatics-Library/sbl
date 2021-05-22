#! /usr/bin/python

"""
This utility script serves two main purposes.

GOAL 1: tuned to FC's directory setup
1/ upon running calculations on mouflage20 for examples, prepare the zip archive on mouflage20
sblprod-hmc-housekeep.py -d har-check -a zip

2/ pull back the archive onto the personal machine
sblprod-hmc-housekeep.py -d har-check -a mv

3/ compute the statistics: tables and plots
sblprod-hmc-compute.py -m hmc-all.spec har-W500-4-2.spec -s -d ~/hmc/hmc-prod-d5

4/ move all tex tables +  plots into the latex folder
sblprod-hmc-housekeep.py -d har-check -a mvs

GOAL 2: open inkscape with the png scatter plots, to link symbols. from the directory containing the plots
nb: save the files under inkscape as -png.svg

sblprod-hmc-housekeep.py -a link
"""

import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse

## Accessing environment variable
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

# Project
#i################################################################################

class Project:

    def __init__(self, options):
        self.options = options

        self.home = getenv_or_die("HOME")
        self.res_dir_s = self.options.res_dir
        self.res_dir_base = "%s/hmc" % self.home
        self.res_dir_t = "%s/%s" % (self.res_dir_base, self.res_dir_s)

        self.res_file_s = "%s.zip" % self.res_dir_s
        self.res_file_t = "%s/%s" % (self.res_dir_t, self.res_file_s)

    def zip(self):
        cmd = "rm /tmp/%s"  % self.res_file_s
        print(cmd)
        if not self.options.dry:
            os.system(cmd)

        cmd = "zip /tmp/%s -r %s" % (self.res_file_s, self.res_dir_s)
        print(cmd)
        if not self.options.dry:
            os.system(cmd)

    def copy_unpack(self):
        if os.path.exists(self.res_dir_t):
            cmd = "rm -rf %s" % self.res_dir_t
            print(cmd)
            if not self.options.dry:
                os.system(cmd)


        cmd = "scp mouflage20.inria.fr:/tmp/%s %s/hmc" % (self.res_file_s,self.home)
        print(cmd)
        if not self.options.dry:
            os.system(cmd)

        cmd = "rm %s" % self.res_dir_t
        print(cmd)
        if not self.options.dry:
            os.system(cmd)

        cmd = "unzip %s/%s" % (self.res_dir_base, self.res_file_s)
        print(cmd)
        os.chdir(self.res_dir_base)
        if not self.options.dry:
            os.system(cmd)


    def stats(self):
        odir = "/home/fcazals/projects/proj-research/convexvol-hmc/tex/%s" % self.res_dir_s
        if not os.path.exists(odir):
            cmd = "mkdir %s" % odir
            print(cmd)
        cmd = "mv ~/batch*tex ~/scatter*.png ~/ann-*png %s" % odir
        print(cmd)
        if not self.options.dry:
            os.system(cmd)

    def link_symbols(self, figprefix, linkmode):
        # copy the fig
        edit_in = "%s-%s.png" % (figprefix, linkmode)
        edit_out = "%s-%s-png.svg" % (figprefix, linkmode)
        edit_out_png = "%s-%s-png.png" % (figprefix, linkmode)

        cmd = "cp %s.png %s" % (figprefix, edit_in)
        print(cmd)
        os.system(cmd)

        # edit the fig with inkscape
        cmd = "inkscape %s" % edit_in
        print("Save as -png.svg")
        os.system(cmd)

        cmd = "convert %s %s" % (edit_out, edit_out_png)
        print(cmd)
        os.system(cmd)



    def run(self):
        if self.options.action == "zip":
            self.zip()
        elif self.options.action == "copy" or self.options.action == "mv":
            self.copy_unpack()
        elif self.options.action == "mvs":
            self.stats()
        elif self.options.action == "link":
            self.link_symbols("scatter-error_med-time_med-xlogFalse-ylogTrue", "linkbydim")
            self.link_symbols("scatter-error_med-time_med-xlogFalse-ylogTrue", "linkbyalgo")

            self.link_symbols("scatter-error_stdev-time_med-xlogFalse-ylogTrue", "linkbydim")
            self.link_symbols("scatter-error_stdev-time_med-xlogFalse-ylogTrue", "linkbyalgo")




#options
#i################################################################################

# ATT: % is the help="" must be double ie %%
parser = argparse.ArgumentParser(description='My parser')

parser.add_argument('-a', dest="action", type=str, help="Action: zip scp/mv mvs linkSymbols")
parser.add_argument("-d", dest="res_dir", help="Resutlts directory")
parser.add_argument("--dry", action="store_true",  default=False, dest="dry", help="Dry")

options = parser.parse_args()
proj   = Project(options)
proj.run()
