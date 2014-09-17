#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


class New_release_maker:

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
        os.system("mkdir -p /tmp/sbl_unreleased_packages")
        for package in unreleased_packages:
            os.system("cp -r %s/%s /tmp/sbl_unreleased_packages/%s" % (self.get_sbl_dir(), package, package))

    def remove_unreleased_packages(self, unreleased_packages):
        os.system("git rm -r %s/administration" % self.get_sbl_dir())
        for package in unreleased_packages:
            os.system("git rm -r %s" % package)

    def get_back_unreleased_packages(self, unreleased_packages):
        os.system("rm -rt %s/administration" % self.get_sbl_dir())
        os.system("cp -r /tmp/sbl_unreleased_packages/administration administration")
        os.system("git add administration")
        for package in unreleased_packages:
            os.system("rm -rf %s" % package)
            os.system("cp -r /tmp/sbl_unreleased_packages/%s %s" % (package, package))
            os.system("git add %s" % package)

    def run(self, applications):

        #1: move on branch develop and make a pull
        os.chdir(self.get_sbl_dir())     
        os.system("git checkout develop")  
        os.system("git pull")  

        #2: find packages to release and not to release
        released_packages = self.get_released_packages(applications)
        all_packages = self.get_all_packages()
        unreleased_packages = all_packages.difference(released_packages)

        #3: save in tmp the unreleased packages.
        self.copy_unreleased_packages(unreleased_packages)

        #4: move on branch master, make a pull and merge with develop
        os.system("git checkout master")  
        os.system("git pull")  
        os.system("git merge develop")

        #5: remove all unrelease packages, and commit
        self.remove_unreleased_packages(unreleased_packages)
        os.system("git commit -m \"new release\"")

        #6: move on branch develop and merge with master
        os.system("git checkout develop")  
        os.system("git merge master")

        #7: keep back all removed packages and add them again
        self.get_back_unreleased_packages(unreleased_packages)
        os.system("git commit -m \"merge the new release and save unreleased\"")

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
parser.add_option("-f", dest="filename", type="string", help="File listing the applications to release")


(options, args) = parser.parse_args()

if options.filename:
    New_release_maker().run_from_file(options.filename)
else:
    New_release_maker().run_for_all()

