#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb

#todo: add versioning

#example of run: ./sbl-release --print -r , will just compute the dependencies and print the commands for a new release

#example of run: ./sbl-release -r -v, will compute the dependencies of applications listed in input file and run the new release

#example of run: ./sbl-release -p -v, will add the new packages listed in input file to the release

#example of run: ./sbl-release -m -v, will modify the listed packages listed in input file in the new release

class New_release_maker:

    def __init__(self, options):

        self.printing    = options.printing 
        self.verbose     = options.verbose 

        if not self.check_clean_repository():
            sys.exit("Error: SBL repository is not clean !")

    def execute(self, cmd):
        if not self.printing:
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

    def check_clean_repository(self):
        os.chdir(self.get_sbl_dir())
        os.system("mkdir -p %s" % self.get_tmp_dir())
        os.system("git status > %s/sbl_release_git_status.txt" % self.get_tmp_dir())
        fp = open("%s/sbl_release_git_status.txt" % self.get_tmp_dir())
        for line in fp:
            if re.search(r'nothing\ to\ commit,\ working\ directory\ clean', line):
                return True
        fp.close()
        return False

    def get_already_released_packages(self):
        released_packages = []
        self.execute("git checkout master")
        for package in os.path.listdir("%s/Applications" % self.get_sbl_dir()):
            if os.path.isdir("%s/Applications/%s" % (self.get_sbl_dir(), package)):
                released_packages.append("Applications/%s" % package)
        for package in os.path.listdir("%s/Core" % self.get_sbl_dir()):
            if os.path.isdir("%s/Core/%s" % (self.get_sbl_dir(), package)):
                released_packages.append("Core/%s" % package)
        for package in os.path.listdir("%s/Models" % self.get_sbl_dir()):
            if os.path.isdir("%s/Models/%s" % (self.get_sbl_dir(), package)):
                released_packages.append("Models/%s" % package)

        return sorted(set(released_packages))

    def get_released_packages(self, applications):
        released_packages = []

        for package in applications:
            print package
            released_packages.append("Applications/%s" % package)
            if os.path.isfile("%s/Applications/%s/dependencies.txt" % (self.get_sbl_dir(), package)):
                print "Looking for  dependencies of %s..." % package
                dependencies_file = open("%s/Applications/%s/dependencies.txt" % (self.get_sbl_dir(), package), 'r')
                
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
        self.execute("mkdir -p %s/administration" % self.get_tmp_dir())
        self.execute("cp -r %s/administration %s" % (self.get_sbl_dir(), self.get_tmp_dir()))
        self.execute("mkdir -p %s/Core" % self.get_tmp_dir())
        self.execute("mkdir -p %s/Models" % self.get_tmp_dir())
        self.execute("mkdir -p %s/Applications" % self.get_tmp_dir())
        for package in unreleased_packages:                
            self.execute("cp -r %s/%s %s/%s" % (self.get_sbl_dir(), package, self.get_tmp_dir(), package))

    def remove_unreleased_packages(self, unreleased_packages):
        self.execute("git rm -r administration")
        for package in unreleased_packages:
            self.execute("git rm -r %s" % package)

    def get_back_unreleased_packages(self, unreleased_packages):
        self.execute("rm -rf %s/administration" % self.get_sbl_dir())
        self.execute("cp -r %s/administration ." % self.get_tmp_dir())
        self.execute("git add administration")
        for package in unreleased_packages:
            self.execute("rm -rf %s" % package)
            self.execute("cp -r %s/%s %s" % (self.get_tmp_dir(), package, package))
            self.execute("git add %s" % package)

    def make_new_version_number(self, mode):


        first  = 0
        second = 0
        third  = 0
        if os.path.isfile("%s/VERSION" % self.get_sbl_dir()):
            fp = open("%s/VERSION" % self.get_sbl_dir(), "r")
            for line in fp:
                rem_version = re.search(r'(\d+)\.(\d+)\.(\d+)', line)
                if rem_version:
                    first  = int(rem_version.group(1))
                    second = int(rem_version.group(2))
                    third  = int(rem_version.group(3))
            fp.close()

        if mode is 'r':
            first = first + 1
        elif mode is 'p':
            second = second + 1
        elif mode is 'm':
            third = third + 1
        else:
            sys.exit("Error: unknown mode parsed when creating the version number")

        fp = open("%s/VERSION" % self.get_sbl_dir(), "w")
        fp.write("%d.%d.%d\n" % (first, second, third))
        fp.close()
        
        self.execute("git add VERSION")

    def run(self, released_packages, mode):

        #1: move on branch develop and make a pull
        os.chdir(self.get_sbl_dir())     
        self.execute("git checkout develop")  
        self.execute("git pull")  

        if mode is 'r':
            released_packages = self.get_released_packages(released_packages)
        all_packages = self.get_all_packages()
        unreleased_packages = set(all_packages).difference(released_packages)

        #3: save in tmp the unreleased packages.
        self.copy_unreleased_packages(unreleased_packages)

        #4: move on branch master, make a pull and merge with develop
        self.execute("git checkout master")  
        self.execute("git pull")  
        self.execute("git merge develop -m \"merging for preparing the new release\"")
        if not self.printing:
            self.make_new_version_number(mode)

        #5: remove all unrelease packages, and commit
        self.remove_unreleased_packages(unreleased_packages)
        self.execute("git commit -m \"new release\"")

        #6: move on branch develop and merge with master
        self.execute("git checkout develop")  
        self.execute("git merge master -m \"merging the new release\"")

        #7: keep back all removed packages and add them again
        self.get_back_unreleased_packages(unreleased_packages)
        self.execute("git commit -m \"merge the new release and save unreleased\"")

    def run_release(self, filename):
        
        if filename in "all":
            applications = os.listdir("%s/Applications" % self.get_sbl_dir())
            self.run(applications, 'r')
        else:
            applications = []
            fp = open(filename, "r")
            for line in fp:
                rem_package = re.search(r'([^\s]+)\s*\n', line)
                if rem_package:
                    applications.append(rem_package.group(1))
            fp.close()
            self.run(applications, 'r')

    def run_packages(self, filename):

        if filename in "":
            sys.exit("Error: you have to provide a file listing the packages to add")

        #first, check the packages under master, and add them to the release
        #then, add the new packages to add, and make a new release in mode 'p'
        packages = self.get_already_released_packages()
        fp = open(filename, 'r')
        for line in fp:
            rem_package = re.search(r'([^\s]+)\s*\n', line)
            if rem_package and  os.path.isdir("%s/%s" % (self.get_sbl_dir(), rem_package.group(1))):
                if rem_package.group(1) not in packages:
                    packages.add(rem_package.group(1))
        fp.close()
        self.run(packages, 'p')

    def run_modifications(self):

        #check the packages under master, and add them to the release
        #then make a new release in mode 'm'
        packages = self.get_already_released_packages()
        self.run(packages, 'm')

# main
#i################################################################################

parser = OptionParser()
parser.add_option("--print", dest="printing", action="store_true", help="Just print the commands")
parser.add_option("-r", dest="release", type="string", help="Run a new release (if a file is given, includes only the applications in the file)")
parser.add_option("-p", dest="packages", type="string", default="", help="Add new packages listed in the input file to the release")
parser.add_option("-m", dest="modifications", type="string", default="", help="Modify the packages listed in the input file in the release")
parser.add_option("-v", dest="verbose", action="store_true", help="Each command is also printed")


(options, args) = parser.parse_args()

if options.release:
    New_release_maker(options).run_release(options.release)
if options.packages:
    New_release_maker(options).run_packages(options.packages)
if options.modifications:
    New_release_maker(options).run_modifications()


