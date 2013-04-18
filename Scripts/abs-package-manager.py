#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


class ABS_package_doc_merger:

    def __init__(self, options):

        self.main_directory = options.main_directory

        self.package_name = options.package_name

        self.package_type = options.package_type

#i################################################################################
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
#i################################################################################

    def move_to_working_directory(self, package_type, package_name):

        if "core" in package_type:
            type_dir = "ABS-core"
        elif "models" in package_type:
            type_dir = "ABS-models"
        elif "applications" in package_type:
            type_dir = "ABS-applications"
        else:
            sys.exit("Error: %s is not a package type !" % package_type)

        package_directory = "%s/%s/%s/doc/%s" % (self.main_directory, type_dir, package_name, package_name)
        os.chdir(package_directory)       

#i################################################################################

    def prepare(self, package_type, package_name):

        os.system("rm -rf html")
        
        if "core" in package_type:
            typeP = "Core"
        elif "models" in package_type:
            typeP = "Models"
        elif "applications" in package_type:
            typeP = "Applications"
        else:
            sys.exit("Error: %s is not a package type !" % package_type)

        os.system("cp ../../../../Documentation/ABS%sDoxyfile Doxyfile" % typeP)

        self.rename_from_what_to_what_in_file("PROJECT_NAME.*=", "PROJECT_NAME = %s" % package_name, "Doxyfile")
        os.system("doxygen")
        os.system("rm -rf Doxyfile")

#i################################################################################

    def rename_from_what_to_what_in_file(self, first, replaced, filename):

        tmp = open("%s.tmp" % filename, "w")
        infile = open("%s" % filename, "r")
        for line in infile:
            if re.search(first, line):
                tmp.write(re.sub(first, replaced, line))
            else:
                tmp.write(line)
            
        tmp.close()
        infile.close()
        os.system("mv %s.tmp %s" % (filename, filename))

#i################################################################################

    def rename_from_what_to_what_in_dir(self, first, replaced, indir):

        for filename in os.listdir(indir):
            if os.path.isfile("%s/%s" % (indir, filename)):
                if re.search(r'\.html', filename):
                    self.rename_from_what_to_what_in_file(first, replaced, "%s/%s" % (indir, filename))

#i################################################################################

    def rename(self):

        self.rename_from_what_to_what_in_dir(r'index.html\"><span>.+</span>', "../index.html\"><span>Home</span>", "html")
        self.rename_from_what_to_what_in_dir(r'annotated.html\"><span>.+</span>', "../annotated.html\"><span>Reference&#160;Manual</span>", "html")
        self.rename_from_what_to_what_in_dir("pages.html\"><span>.+</span>", "../pages.html\"><span>ABS-applications</span>", "html")
        self.rename_from_what_to_what_in_dir("modules.html\"><span>.+</span>", "../modules.html\"><span>ABS-models</span>", "html")
        self.rename_from_what_to_what_in_dir("namespaces.html\"><span>.+</span>", "../namespaces.html\"><span>ABS-core</span>", "html")

        self.rename_from_what_to_what_in_dir("index.html\"><span>.+</span>", "../../index.html\"><span>Home</span>", "html/search")
        self.rename_from_what_to_what_in_dir("annotated.html\"><span>.+</span>", "../../annotated.html\"><span>Reference&#160;Manual</span>", "html/search")
        self.rename_from_what_to_what_in_dir("pages.html\"><span>.+</span>", "../../pages.html\"><span>ABS-applications</span>", "html/search")
        self.rename_from_what_to_what_in_dir("modules.html\"><span>.+</span>", "../../modules.html\"><span>ABS-models</span>", "html/search")
        self.rename_from_what_to_what_in_dir("namespaces.html\"><span>.+</span>", "../../namespaces.html\"><span>ABS-core</span>", "html/search")


#i################################################################################

    def move(self, package_name):

        os.system("rm -rf ../../../../Documentation/html/%s" % package_name)
        os.system("mv html ../../../../Documentation/html/%s" % package_name)

#i################################################################################

    def list_packages(self):

        package_type_names = []

        return package_type_names    
            

#i################################################################################

    def merge_one_documentation(self, package_type, package_name):

        self.move_to_working_directory(package_type, package_name)

        self.prepare(package_type, package_name)

        self.rename()

        self.move(package_name)

#i################################################################################

    def merge_documentation(self):

        if self.package_name in "all":
            package_type_names = self.list_packages()
            for package_type_name in package_type_names:
                self.merge_one_documentation(package_type_name[0], package_type_name[1])
        else:
            self.merge_one_documentation(self.package_type, self.package_name)


#i################################################################################

    def run(self):

        self.merge_documentation()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-d", dest="main_directory", type="string", default="..", help="Main directory (default is the parent one)")
parser.add_option("-P", dest="package_name", type="string", default="all", help="Name of the package (default are all)")
parser.add_option("-t", dest="package_type", type="string",  help="Type of the package (core-cads, core-gt, core-csb, core-stats, models, applications)")

(options, args) = parser.parse_args()

if options.package_type:
    manager = ABS_package_doc_merger(options)
    manager.run()
else:
    sys.exit("You should provide a type of package !")
