#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import shutil
import os
from optparse import OptionParser
import pdb
import SBL

# Installer
#i################################################################################

class SBL_plugins_installer:

    def __clone_sbl__(self, sbl_dir):

        dirname = os.path.dirname(os.path.abspath(sbl_dir))
        if not os.path.isdir(dirname):
            os.mkdir(dirname)

        os.chdir(dirname)
        os.system("git clone git://sbl.inria.fr/git/sbl.git")
        os.chdir(sbl_dir)

    def __pull_sbl__(self, sbl_dir):

        os.chdir(sbl_dir)
        os.system("git pull")

    def __go_sbl__(self, sbl_dir):

        os.chdir(sbl_dir)
                
    def __mkdir_install__(self):

        if os.path.isdir("install"):
            shutil.rmtree("install")
        os.mkdir("install")
        
    def __mkdir_build__(self):

        if os.path.isdir("build"):
            shutil.rmtree("build")
        os.mkdir("build")
        os.chdir("build")
        
    def __run_cmake__(self, platform):

        cmd = "cmake .. -DCMAKE_INSTALL_PREFIX=../install -DSBL_PYMOL_PLUGINS=ON -DSBL_VMD_PLUGINS=ON "
        if platform in "linux":
            cmd += "-DSBL_DOWNLOAD_PROGRAMS_LINUX=ON;"
        elif platform in "macos":
            cmd += "-DSBL_DOWNLOAD_PROGRAMS_MACOS=ON;"
        cmd += "make; make install"
            
        os.system(cmd)
        
#################################################################################
                
    def run(self, sbl_dir, sbl_install, platform):

        if sbl_install in "clone":
            self.__clone_sbl__(sbl_dir)
        elif sbl_install in "pull":
            self.__pull_sbl__(sbl_dir)
        elif sbl_install in "none":
            self.__go_sbl__(sbl_dir)

        self.__mkdir_install__()
        self.__mkdir_build__()
        self.__run_cmake__(platform)
        print("You should add the following environment variables:\nSBL_DIR=%s\nPATH=%s" % (sbl_dir, os.path.abspath("../install/bin")))
            
    
# main
#i################################################################################

if __name__ == '__main__':
    parser = OptionParser()
    parser.add_option("--sbl-dir", dest="sbl_dir", type="string", default=".", help="Root directory for the sbl")
    parser.add_option("--sbl-install", dest="sbl_install", action='store', choices=["none", "pull", "clone"], default="none", help="SBL installation before plugins installation (none for nothing, pull just for updating, clone for downloading)")
    parser.add_option("--platform", dest="platform", action='store', choices=["linux", "macos"], default="linux", help="Platform on which the plugins are installed (linux or macos).")

    (options, args) = parser.parse_args()

    installer = SBL_plugins_installer()
    installer.run(os.path.join(options.sbl_dir, "sbl"), options.sbl_install, options.platform)
    
