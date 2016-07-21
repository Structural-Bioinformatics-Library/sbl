#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb

import py_compile
py_compile.compile("%s/sbl-doc-manager.py" % os.path.dirname(os.path.abspath(__file__)), "/tmp/sbl_doc_manager.pyc")
import imp
sbl_doc_manager = imp.load_compiled("sbl_doc_manager", "/tmp/sbl_doc_manager.pyc")

"""This script updates the online library by performing a major release
(adding a new group of applications), a minor release (adding new
packages) or a patch (modifying the current version). The different updates are :

-- the source code, i.e the online git repository,

-- the static executables and library archives,

-- the documentation.

Note that the web-site it-self is not updated by this manipulation
since it should be more static than the library it-self. Note also
that the executables and archives being heavy, they are only updated
for new releases with an even minor release number. For example
version 1.2.0 will update executables and archives, while 2.3.0 (odd
minor release) or 1.2.1 (patch update) will not.

This script works as follows:

-- 1) make a new local git repository to have a clean version. It will
   have the master and develop branches.

-- 2) if it is a patch, just update all existing files in the master
   branch from the develop branch; if it is a release, an input file
   has to list all new packages to add from the develop branch to the
   master branch

-- 3) check that the documentation has no unfinished work (check option of sbl_doc_manager)

-- 4) check that the documentation is clean (no warning on documentation compilation)

-- 5) if is a minor release with an even number, compile the whole
   library in static mode. Check that there is no error.

-- 6) If no error until now, push the master branch online, push the
   documentation online and push (if any) the executables and archives
   online.

Note that the version number of the library is automatically
incremented at each release or patch. The option -n specifies that
this number should not be incremented and will act exactly as it was
the current version number.

"""

#This script allows to make a major or minor release, or to patch the
#current version. It works by defining a list of the packages to
#update or to add, and selecting the mode (M for major, m for minor and p for patch).

#It first update the master branch of the current repository from the
#develop branch, for the selected packages.

#If everything is fine, it then pushes the master branch on both
#gforge and slb.inria.fr

#It also increments the version numbers on the develop branch so as to
#maintain a continuous versioning of the library.

#example of run: ./sbl-release.py --print -M <path/to/file> , will just compute the dependencies and print the commands for a new release

#example of run: ./sbl-release.py -M <path/to/file> -v, will compute the dependencies of applications listed in input file and run the new release

#example of run: ./sbl-release.py -m <path/to/file> -v, will add the new packages listed in input file to the release

#example of run: ./sbl-release.py -p -v, will modify the base files not includedin the packages

#./sbl-release.py -p ../administration/release-packages/patch-1-0-1 -d /user/tdreyfus/home/projects/sbl-production/sbl

class New_release_maker:

    def __init__(self, options):

        self.printing    = options.printing 
        self.verbose     = options.verbose

        self.sbl_dir     = options.directory
        if self.sbl_dir in "SBL_DIR":
            if not("SBL_DIR" in os.environ.keys()):
                sys.exit("environment variable SBL_DIR is not defined !")
            else:
                self.sbl_dir = os.environ.get("SBL_DIR")
        

        if not self.check_clean_repository():
            sys.exit("Error: SBL repository is not clean !")
        if not self.check_remote_repositories():
            sys.exit("Error: define remote repositories sbl.inria.fr and gforge")
    """
    1) Create a new local git repository that is totally clean.
    """
    def __create_local_repository__(self):

        

        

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
        return self.sbl_dir

    def check_remote_repositories(self):
        os.chdir(self.get_sbl_dir())
        os.system("git remote show > %s/sbl_release_git_remote_repositories.txt" % self.get_tmp_dir())
        fp = open("%s/sbl_release_git_remote_repositories.txt" % self.get_tmp_dir())
        found_gforge = False
        found_sbl_inria_fr = False
        for line in fp:
            if re.match(r'^gforge\n$', line):
                found_gforge = True
            if re.match(r'^sbl.inria.fr\n$', line):
                found_sbl_inria_fr = True
        fp.close()
        return found_gforge and found_sbl_inria_fr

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

    def get_relative_packages(self, packages):
        relative_packages = []
        for package in packages:
            if os.path.isdir("%s/Applications/%s" % (self.get_sbl_dir(), package)):
                relative_packages.append("Applications/%s" % package)
            if os.path.isdir("%s/Core/%s" % (self.get_sbl_dir(), package)):
                relative_packages.append("Core/%s" % package)
            if os.path.isdir("%s/Models/%s" % (self.get_sbl_dir(), package)):
                relative_packages.append("Models/%s" % package)
            if os.path.isdir("%s/Third_party_libraries/%s" % (self.get_sbl_dir(), package)):
                relative_packages.append("Third_party_libraries/%s" % package)

        return sorted(set(relative_packages))

    def get_dependencies(self, package):
        dependencies = []
        
        if os.path.isfile("%s/%s/dependencies.txt" % (self.get_sbl_dir(), package)):
            print "Looking for  dependencies of %s..." % package
            dependencies_file = open("%s/%s/dependencies.txt" % (self.get_sbl_dir(), package), 'r')              
            for line in dependencies_file:
                rem_core   = re.search(r'(Core/.+)$', line)
                rem_models = re.search(r'(Models/.+)$', line)
                if rem_core:
                    dependencies.append(rem_core.group(1))
                elif rem_models:
                    dependencies.append(rem_models.group(1))
                    
        return sorted(set(dependencies))

    def get_not_package_directories(self):
        directories = []
        directories.append("python")
        directories.append("website")
        directories.append("doc")
        directories.append("scripts")
        directories.append("cmake")
        directories.append("CMakeLists.txt")
        directories.append("SBLConfig.cmake")
        directories.append("LICENSE.txt")
        directories.append("README.txt")
        directories.append("VERSION")
        return directories
        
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

        if mode is 'M':
            first = first + 1
            second = 0
            third = 0
        elif mode is 'm':
            second = second + 1
            third = 0
        elif mode is 'p':
            third = third + 1
        else:
            sys.exit("Error: unknown mode parsed when creating the version number")

        version_number = "%d.%d.%d" % (first, second, third)
        if not self.printing:
            fp = open("%s/VERSION" % self.get_sbl_dir(), "w")
            fp.write("%s\n" % version_number)
            fp.close()
        
        self.execute("git commit -m \"version number updated\" -a")
        self.execute("git push gforge develop")

        return version_number

    def run(self, packages, mode):

        #1: move on branch develop and make a pull
        os.chdir(self.get_sbl_dir())     
        self.execute("git checkout develop")  
        self.execute("git pull")

        #1 bis : make the new version number and push it
        version_number = self.make_new_version_number(mode)

        #2: resolve dependencies and add the path from SBL root dir to the packages directory
        release_packages = self.get_relative_packages(packages)
        for package in release_packages:
            if "Applications/" in package:
                release_packages.extend(self.get_dependencies(package))
        release_packages = sorted(set(release_packages))
        
        #3: add directories that are not packages but have to be released, even with no modification
        release_packages.extend(self.get_not_package_directories())

        print("All this packages will be added / updated: ", release_packages)
            
        #4: move on branch master and make a pull
        os.chdir(self.get_sbl_dir())     
        self.execute("git checkout master")  
        self.execute("git pull gforge")
        
        #5: for each package to update, checkout it from the develop
        #branch. Note that the master branch should be never modified
        #directly, since this operation will erase all modifications
        for package in release_packages:
            self.execute("git checkout develop %s" % package)
            self.execute("git add %s" % package)

        if mode is 'M':
            self.execute("git commit -m \"major release %s\" -a" % version_number)
        elif mode is 'm':
            self.execute("git commit -m \"minor release %s\" -a" % version_number)
        elif mode is 'p':
            self.execute("git commit -m \"patch %s\" -a" % version_number)       
        self.execute("git push sbl.inria.fr master")
        self.execute("git push gforge master")
        
        #6 regenerate online documentation
        self.make_documentation()

        #7 return to develop branch
        os.chdir(self.get_sbl_dir())
        self.execute("git checkout develop")  
        
    def run_major_release(self, filename):

        applications = []
        if filename in "all":
            applications = os.listdir("%s/Applications" % self.get_sbl_dir())
        else:
            fp = open(filename, "r")
            for line in fp:
                rem_package = re.search(r'([^\s]+)\s*', line)
                if rem_package:
                    applications.append(rem_package.group(1))
            fp.close()
        print("Applications to add: ", applications)
        self.run(applications, 'M')

    def run_minor_release(self, filename):

        packages = []
        if filename in "":
            sys.exit("Error: you have to provide a file listing the packages to add")

        fp = open(filename, 'r')
        for line in fp:
            rem_package = re.search(r'(.*)\s*\n?', line)
            if rem_package:
                packages.append(rem_package.group(1))
            else:
                print("Warning: this line does not match standard package name: %s" % line)
        fp.close()
        print("Packages to add: ", packages)
        self.run(packages, 'm')

    def run_patch(self, filename):
        packages = []
        if filename not in "base":

            fp = open(filename, 'r')
            for line in fp:
                rem_package = re.search(r'(.*)\s*\n?', line)
                packages.append(rem_package.group(1))
            fp.close()
        print("Packages to modify: ", packages)
        self.run(packages, 'p')


    def make_documentation(self):

        options.browser = "NULL"
        options.package_doc = False
        options.internal_docs = False
        options.directory_output = "/tmp/production_sbl_doc"
        options.sbl = self.get_sbl_dir()
        options.cleaning = True
        options.Bibtex = False
        options.Macros = False
        options.Check = False
        options.server_based_search = "http://sbl.inria.fr"
        manager = sbl_doc_manager.SBL_package_doc_manager(options)
        manager.run()

        self.execute("ssh -t -oStrictHostKeyChecking=no sbl.inria.fr 'sudo rm -rf /srv/www/git/html; rm -rf ~/html; mkdir ~/html'")
        self.execute("scp -oStrictHostKeyChecking=no -r /tmp/production_sbl_doc/include sbl.inria.fr:\"~/html/include\"")
        self.execute("scp -oStrictHostKeyChecking=no -r /tmp/production_sbl_doc/lib sbl.inria.fr:\"~/html/lib\"")
        self.execute("scp -oStrictHostKeyChecking=no -r /tmp/production_sbl_doc/share sbl.inria.fr:\"~/html/share\"")
        self.execute("ssh -t -oStrictHostKeyChecking=no sbl.inria.fr 'sudo mv ~/html /srv/www/git/html'")
        
# main
#i################################################################################

parser = OptionParser()
parser.add_option("--print", dest="printing", action="store_true", help="Just print the commands")
parser.add_option("-d", dest="directory", type="string", default="SBL_DIR", help="Root directory for the sbl (default is SBL_DIR)")
parser.add_option("-M", dest="Major", type="string", help="Run a major release (if a file is given, includes only the applications in the file)")
parser.add_option("-m", dest="minor", type="string", help="Add new packages listed in the input file to the minor release")
parser.add_option("-p", dest="patch", action="store_true", help="Update all files in the master branch with no new package")
parser.add_option("-n", dest="no_increment", action="store_true", help="Do not increment the version number")
parser.add_option("-v", dest="verbose", action="store_true", help="Each command is also printed")


(options, args) = parser.parse_args()

if options.Major:
    New_release_maker(options).run_major_release(options.Major)
if options.minor:
    New_release_maker(options).run_minor_release(options.minor)
if options.patch:
    New_release_maker(options).run_patch(options.patch)
    

