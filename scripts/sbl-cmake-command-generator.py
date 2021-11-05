#! /usr/bin/env python3

import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse
import string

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

    def run(self):
        cmd = "cmake .."
        if self.options.local:
            cmd += " -DCMAKE_INSTALL_PREFIX=%s" % getenv_or_die("SBL_DIR_INSTALL")

        if self.options.debug:
            cmd += " -DCMAKE_BUILD_TYPE=Debug"

        if self.options.static:
            cmd += " -DBUILD_STATIC_SBL=ON"

        if self.options.applis:
            app = str.upper(self.options.applis)
            if app == "Core" or app == "SFM" or app == "CA" or app == "DM" or app == "TEST" or app == "ON":
                cmd += " -DSBL_APPLICATIONS=%s" % app

        if not self.options.dry:
            os.system(cmd)
        print(cmd)

#options
#i################################################################################

# ATT: % is the help="" must be double ie %%
parser = argparse.ArgumentParser(description='My parser')

parser.add_argument("-a", "--applis",   nargs='?', const="ON", dest="applis", help="Build applications: SFM:Space filling models; CA:Conformational analyssi Core: executables from the Core; Test: test on one package predifined in CMakeLists.txt")
parser.add_argument('-l', "--local", action="store_true", help="Local install. Nb: requires the env variable SBL_DIR_INSTALL")
parser.add_argument('-d', "--debug", action="store_true", default=False, help="Debug mode for compilation")
parser.add_argument('-s', "--static", action="store_true", default=False, help="Static mode for compilation")

parser.add_argument('--dry', action="store_true", default=False, help="Dry run ie dump command but do not execute")

options = parser.parse_args()
proj   = Project(options)
# dico = options.__dict__
proj.run()
