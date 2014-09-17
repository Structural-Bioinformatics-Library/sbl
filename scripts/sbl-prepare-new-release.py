#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


class New_release_maker:

    def __init__(self, options):

        self.run_release = options.run_release 
        self.verbose =     options.verbose 

    def execute(self, cmd):
        if self.run_release:
            if self.verbose:
                print cmd
            os.system(cmd)
        else:
            print cmd

    def get_tmp_dir(self):
        return "/tmp/sbl_unreleased_packages"

    def get_sbl_dir(self):
        if not("SBL_DIR" in os.environ.keys()):
            sys.exit("environment variable SBL_DIR is not defined !")
        else:
            return os.environ.get("SBL_DIR")

    def get_released_packages(self, applications):
        released_packages = []

        for package in applications:
            released_packages.append("Applications/%s" % package)
            if os.path.isdir("%s/Applications/%s/src" % (self.get_sbl_dir(), package)):
                print "Looking for  dependencies of %s..." % package
                os.system("%s/scripts/sbl-package-manager.py -t Applications -p %s -D > dependencies.txt" % (self.get_sbl_dir(), package))
                dependencies_file = open("dependencies.txt", 'r')
                
                for line in dependencies_file:
                    rem_core   = re.search(r'(Core/.+)$', line)
                    rem_models = re.search(r'(Models/.+)$', line)
                    if rem_core:
                        released_packages.append(rem_core.group(1))
                    elif rem_models:
                        released_packages.append(rem_models.group(1))

        return sorted(set(released_packages))

    def get_all_packages(self):
        all_packages = []

        for package in os.listdir("%s/Applications" % self.get_sbl_dir()):
            all_packages.append("Applications/%s" % package)
        for package in os.listdir("%s/Core" % self.get_sbl_dir()):
            all_packages.append("Core/%s" % package)
        for package in os.listdir("%s/Models" % self.get_sbl_dir()):
            all_packages.append("Models/%s" % package)

        return sorted(set(all_packages))


    def copy_unreleased_packages(self, unreleased_packages):
        self.execute("rm -rf %s" % self.get_tmp_dir())
        self.execute("mkdir -p %s" % self.get_tmp_dir())
        for package in unreleased_packages:
            self.execute("cp -r %s/%s %s/%s" % (self.get_sbl_dir(), package, self.get_tmp_dir(), package))

    def remove_unreleased_packages(self, unreleased_packages):
        self.execute("git rm -r %s/administration" % self.get_sbl_dir())
        for package in unreleased_packages:
            self.execute("git rm -r %s" % package)

    def get_back_unreleased_packages(self, unreleased_packages):
        self.execute("rm -rf %s/administration" % self.get_sbl_dir())
        self.execute("cp -r %s/administration administration" % self.get_tmp_dir())
        self.execute("git add administration")
        for package in unreleased_packages:
            self.execute("rm -rf %s" % package)
            self.execute("cp -r %s/%s %s" % (self.get_tmp_dir(), package, package))
            self.execute("git add %s" % package)

    def run(self, applications):

        #1: move on branch develop and make a pull
        os.chdir(self.get_sbl_dir())     
        self.execute("git checkout develop")  
        self.execute("git pull")  

        #2: find packages to release and not to release
        released_packages = self.get_released_packages(applications)
        all_packages = self.get_all_packages()
        unreleased_packages = set(all_packages).difference(released_packages)

        #3: save in tmp the unreleased packages.
        self.copy_unreleased_packages(unreleased_packages)

        #4: move on branch master, make a pull and merge with develop
        self.execute("git checkout master")  
        self.execute("git pull")  
        self.execute("git merge develop")

        #5: remove all unrelease packages, and commit
        self.remove_unreleased_packages(unreleased_packages)
        self.execute("git commit -m \"new release\"")

        #6: move on branch develop and merge with master
        self.execute("git checkout develop")  
        self.execute("git merge master")

        #7: keep back all removed packages and add them again
        self.get_back_unreleased_packages(unreleased_packages)
        self.execute("git commit -m \"merge the new release and save unreleased\"")

    def run_from_file(self, filename):

        applications = []
        fp = open(filename, "r")
        for line in fp:
            applications.append(re.search(r'([^\s]+)\s*\n', line).group(1))
        fp.close()

        self.run(applications)

    def run_for_all(self):

        applications = os.listdir("%s/Applications" % self.get_sbl_dir())
        self.run(applications)

# main
#i################################################################################

parser = OptionParser()
parser.add_option("-r", dest="run_release", action="store_true", help="Run the release rather than printing the commands")
parser.add_option("-f", dest="filename", type="string", help="File listing the applications to release")
parser.add_option("-v", dest="verbose", action="store_true", help="Each command is also printed")


(options, args) = parser.parse_args()

if options.filename:
    New_release_maker(options).run_from_file(options.filename)
else:
    New_release_maker(options).run_for_all()

