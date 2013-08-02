#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


class ABS_package_creator:

    def __init__(self, options):

        if options.main_directory:
            self.main_directory = options.main_directory
        else:
            self.main_directory = self.getenv("ABS_SOFT_SUITE")

        self.package_name = options.package_name

        self.package_type = options.package_type

#i################################################################################

    def getenv(self, name):
        if not(name in os.environ.keys()):
            sys.exit("%s is not defined !" % name)
        else:
            return os.environ.get(name)

#i################################################################################

    def get_package_directory(self, package_name, package_type):

        if "core" in package_type:
            type_dir = "ABS-core"
        elif "models" in package_type:
            type_dir = "ABS-models"
        elif "applications" in package_type:
            type_dir = "ABS-applications"
        else:
            sys.exit("Error: %s is not a package type !" % package_type)

        return "%s/%s/%s" % (self.main_directory, type_dir, package_name)

#i################################################################################

    def make_include(self, package_dir):

        if self.package_type not in "applications":
            os.system("mkdir %s/include" % package_dir) 

        if "core" in self.package_type:
            os.system("mkdir %s/include/ABS-core" % package_dir) 
        if "models" in self.package_type:
            os.system("mkdir %s/include/ABS-models" % package_dir) 

        if "CADS" in self.package_type:
            os.system("mkdir %s/include/ABS-core/CADS" % package_dir) 
        elif "GT" in self.package_type:
            os.system("mkdir %s/include/ABS-core/GT" % package_dir) 
        elif "CSB" in self.package_type:
            os.system("mkdir %s/include/ABS-core/CSB" % package_dir) 
        elif "STATS" in self.package_type:
            os.system("mkdir %s/include/ABS-core/STATS" % package_dir) 

#i################################################################################
            
    def make_doc(self, package_dir):

        os.system("mkdir %s/doc" % package_dir) 
        os.system("mkdir %s/doc/%s" % (package_dir, self.package_name)) 

#i################################################################################

    def make_tests(self, package_dir):

        os.system("mkdir %s/tests" % package_dir) 
        os.system("mkdir %s/tests/%s" % (package_dir, self.package_name)) 

#i################################################################################

    def make_examples(self, package_dir):

        os.system("mkdir %s/examples" % package_dir) 
        os.system("mkdir %s/examples/%s" % (package_dir, self.package_name)) 

#i################################################################################

    def make_sources(self, package_dir):

        os.system("mkdir %s/src" % package_dir) 

#i################################################################################

    def make_plugins(self, package_dir):

        os.system("mkdir %s/plugins" % package_dir) 

#i################################################################################

    def make_web(self, package_dir):

        os.system("mkdir %s/web" % package_dir) 

#i################################################################################

    def make_hierarchy_of_directories(self):

        package_dir = self.get_package_directory(self.package_name, self.package_type)

        if os.path.isdir(package_dir):
            sys.exit("Error: Package %s alerady existing !!!" % self.package_name)

        os.system("mkdir %s" % package_dir) 

        if self.package_type not in "ABS-applications":
            self.make_include(package_dir)

        self.make_doc(package_dir)

        if self.package_type not in "ABS-models" and self.package_type not in "ABS-applications":
            self.make_tests(package_dir)
        if self.package_type not in "ABS-models" and self.package_type not in "ABS-applications":
            self.make_examples(package_dir)
        if self.package_type in "ABS-applications":
            self.make_sources(package_dir)
        if self.package_type in "ABS-applications":
            self.make_plugins(package_dir)
        if self.package_type in "ABS-applications":
            self.make_web(package_dir)

#i################################################################################
#i################################################################################

    def make_package_description_file(self):

        package_dir = self.get_package_directory(self.package_name, self.package_type)
        doc_dir = "%s/doc/%s" % (package_dir, self.package_name)

        if "CADS" in self.package_type:
            typeP = "CADS"
        elif "GT" in self.package_type:
            typeP = "GT"
        elif "CSB" in self.package_type:
            typeP = "CSB"
        elif "STATS" in self.package_type:
            typeP = "STATS"
        elif "models" in self.package_type:
            typeP = "Models"
        elif "applications" in self.package_type:
            typeP = "Applications"
        else:
            sys.exit("Error: %s is not a package type !" % self.package_type)

        os.system("mkdir %s/fig" % doc_dir)
        f = open("%s/UserManual.dox" % doc_dir , "w")

        f.write("/**\n")
        f.write("\\new%sPackage{%s, Here you should put an abstract of your package}\n" % (typeP, self.package_name))
        f.write("*/\n\n")

        f.write("/**\n")
        f.write("\\startPackageUserManual{%s}\n\n" % self.package_name)
        f.write("\\tableofcontents.\n\n")
        f.write("Here, you should provide the User Manual of your package.\n\n")
        f.write("\\endPackageUserManual{%s}\n" % self.package_name)
        f.write("*/\n")

        f.close()

#i################################################################################
#i################################################################################

    def prepare_documentation(self):

        self.make_package_description_file()

#i################################################################################
#i################################################################################

    def create_new_package(self):

        if self.package_name in "all":
            sys.exit("You should provide a name for the package to be created !")

        self.make_hierarchy_of_directories()
        self.prepare_documentation()
        
#i################################################################################

    def run(self):

        self.create_new_package()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-d", dest="main_directory", type="string", help="Main directory (default is the parent one)")
parser.add_option("-p", dest="package_name", type="string", default="all", help="Name of the package (default are all)")
parser.add_option("-t", dest="package_type", type="string",  help="Type of the package (core-cads, core-gt, core-csb, core-stats, models, applications)")

(options, args) = parser.parse_args()

if options.package_type and options.package_name:
    manager = ABS_package_creator(options)
    manager.run()
else:
    sys.exit("You should provide a type of package and a name !")
