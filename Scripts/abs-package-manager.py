#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


class ABS_package_manager:

    def __init__(self, options):

        self.main_directory = options.main_directory

        self.package_name = options.package_name

        self.package_type = options.package_type

        self.manage_mode = options.manage_mode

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

    def make_include(self, package_dir):

        os.system("mkdir %s/include" % package_dir) 
        if self.package_type in "core-cads":
            os.system("mkdir %s/include/CADS" % package_dir) 
        elif self.package_type in "core-gt":
            os.system("mkdir %s/include/GT" % package_dir) 
        elif self.package_type in "core-csb":
            os.system("mkdir %s/include/CSB" % package_dir) 
        elif self.package_type in "core-stats":
            os.system("mkdir %s/include/STATS" % package_dir) 
        elif self.package_type in "applications":
            os.system("mkdir %s/include/%s" % (package_dir, self.package_name)) 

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

        os.system("mkdir %s/sources" % package_dir) 
        os.system("mkdir %s/sources/%s" % (package_dir, self.package_name)) 

#i################################################################################

    def make_plugins(self, package_dir):

        os.system("mkdir %s/plugins" % package_dir) 
        os.system("mkdir %s/plugins/%s" % (package_dir, self.package_name)) 

#i################################################################################

    def make_web(self, package_dir):

        os.system("mkdir %s/web" % package_dir) 
        os.system("mkdir %s/web/%s" % (package_dir, self.package_name)) 

#i################################################################################

    def make_hierarchy_of_directories(self):

        package_dir = self.get_package_directory(self.package_name, self.package_type)

        if os.path.isdir(package_dir):
            sys.exit("Error: Package %s alerady existing !!!" % self.package_name)

        os.system("mkdir %s" % package_dir) 

        self.make_include(package_dir)
        self.make_doc(package_dir)

        if self.package_type not in "models" and self.package_type not in "applications":
            self.make_tests(package_dir)
        if self.package_type not in "models" and self.package_type not in "applications":
            self.make_examples(package_dir)
        if self.package_type in "applications":
            self.make_sources(package_dir)
        if self.package_type in "applications":
            self.make_plugins(package_dir)
        if self.package_type in "applications":
            self.make_web(package_dir)

#i################################################################################
#i################################################################################

    def make_package_description_file(self):

        package_dir = self.get_package_directory(self.package_name, self.package_type)
        doc_dir = "%s/doc/%s" % (package_dir, self.package_name)

        if "core-cads" in self.package_type:
            typeP = "CADS"
        elif "core-gt" in self.package_type:
            typeP = "GT"
        elif "core-csb" in self.package_type:
            typeP = "CSB"
        elif "core-stats" in self.package_type:
            typeP = "STATS"
        elif "models" in self.package_type:
            typeP = "Models"
        elif "applications" in self.package_type:
            typeP = "Applications"
        else:
            sys.exit("Error: %s is not a package type !" % self.package_type)

        f = open("%s/PackageDescription.dox" % doc_dir , "w")

        f.write("/**\n")
        f.write("\\start%sPackage{my-package, My Package Overview}\n" % typeP)
        f.write("Here, you should provide an overview of your package (5 lines maximally).\n")
        f.write("\\end%sPackage\n" % typeP)
        f.write("*/\n")

        f.write("/**\n")
        f.write("\\page user-manual-page My Package User Manual\n")
        f.write("Here, you should provide the User Manual of your package.\n")
        f.write("*/\n")

        f.close()

#i################################################################################

    def make_doxyfile_file(self):

        main_doc_dir = "%s/Documentation" % self.main_directory
        package_doc_dir  =  "%s/doc/%s" % (self.get_package_directory(self.package_name, self.package_type), self.package_name)
        os.system("cp %s/ABSPackageDoxyfile %s/Doxyfile" % (main_doc_dir, package_doc_dir))


#i################################################################################

    def make_doxygen_style_sheet_file(self):

        main_doc_dir = "%s/Documentation" % self.main_directory
        package_doc_dir  =  "%s/doc/%s" % (self.get_package_directory(self.package_name, self.package_type), self.package_name)
        os.system("cp %s/Doxygen.css %s/Doxygen.css" % (main_doc_dir, package_doc_dir))


#i################################################################################

    def make_doxygen_layout_file(self):

        main_doc_dir = "%s/Documentation" % self.main_directory
        package_doc_dir  =  "%s/doc/%s" % (self.get_package_directory(self.package_name, self.package_type), self.package_name)
        os.system("cp %s/ABSPackageDoxygenLayout.xml %s/DoxygenLayout.xml" % (main_doc_dir, package_doc_dir))


#i################################################################################
#i################################################################################

    def prepare_documentation(self):

        self.make_package_description_file()
        self.make_doxyfile_file()
        self.make_doxygen_style_sheet_file()
        self.make_doxygen_layout_file()

#i################################################################################
#i################################################################################

    def create_new_package(self):

        if self.package_name in "all":
            sys.exit("You should provide a name for the package to be created !")

        self.make_hierarchy_of_directories()
        self.prepare_documentation()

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

        if self.manage_mode in "new":
            self.create_new_package()
        else:
            self.merge_documentation()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-d", dest="main_directory", type="string", default="..", help="Main directory (default is the parent one)")
parser.add_option("-P", dest="package_name", type="string", default="all", help="Name of the package (default are all)")
parser.add_option("-t", dest="package_type", type="string",  help="Type of the package (core-cads, core-gt, core-csb, core-stats, models, applications)")

parser.add_option("-m", dest="manage_mode", type="string", default="new", help="Mode of management of packages (new or merge, default is new)")

(options, args) = parser.parse_args()

if options.package_type:
    manager = ABS_package_manager(options)
    manager.run()
else:
    sys.exit("You should provide a type of package !")
