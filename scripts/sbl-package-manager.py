#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


class SBL_package_creator:

    def __init__(self, options):



        if options.package_name:
            self.package_name = options.package_name
        else:
            self.package_name = False

        if options.package_type:
            self.package_type = options.package_type
        else:
            self.package_type = False

        if options.package_rename:
            self.package_rename = options.package_rename
        else:
            self.package_rename = False

        if options.list_packages:
            self.list_packages = options.list_packages
        else:
            self.list_packages = False

        if not options.list_packages and options.package_type in "Applications":
            self.application_group = options.application_group
            self.authors = options.authors

        self.sbl = self.getenv("SBL_DIR")
        if self.sbl in "NULL":
            sys.exit("SBL_DIR environment variable is not defined !")

#i################################################################################

    def getenv(self, name):
        if not(name in os.environ.keys()):
            sys.exit("%s is not defined !" % name)
        else:
            return os.environ.get(name)

#i################################################################################
    def list_part_packages(self, part_name):

        find_cmd = "find %s/%s -mindepth 1 -maxdepth 1" % (self.sbl, part_name)
        for path in os.popen(find_cmd).readlines():
            path = path.replace("\n", "")
            rem_package_name = re.search(r'%s/(.+)' % part_name, path)
            if rem_package_name:
                print rem_package_name.group(1)
            find_src_cmd = "find %s -mindepth 1 -maxdepth 2 -name \"*cpp\"" % path
            for src_path in os.popen(find_src_cmd).readlines():
                rem_src_name = re.search(r'%s/src/(.+)\.cpp' % path, src_path)
                if rem_src_name:
                    print "-- " + rem_src_name.group(1) + ".exe"
                
            


#i################################################################################
    def list_core_packages(self):

        print "\n###################"
        print "#Core packages#"
        print "###################\n"
        self.list_part_packages("Core")


#i################################################################################
    def list_models_packages(self):

        print "\n#####################"
        print "#Models packages#"
        print "#####################\n"
        self.list_part_packages("Models")


#i################################################################################
    def list_applications_packages(self):

        print "\n###########################"
        print "#Applications packages#"
        print "###########################\n"
        self.list_part_packages("Applications")


#i################################################################################
    def list_all_packages(self):

        self.list_core_packages()
        self.list_models_packages()
        self.list_applications_packages()

#i################################################################################

    def get_package_directory(self, package_name, package_type):

        if "Core" in package_type:
            type_dir = "Core"
        elif "Models" in package_type:
            type_dir = "Models"
        elif "Applications" in package_type:
            type_dir = "Applications"
        else:
            sys.exit("Error: %s is not a package type !" % package_type)

        return "%s/%s/%s" % (self.sbl, type_dir, package_name)


#i################################################################################
    def rename_core_package(self):

        package_dir = self.get_package_directory(self.package_name, self.package_type)
        new_package_dir = self.get_package_directory(self.package_rename, self.package_type)
        os.system("mv %s %s\n" % (package_dir, new_package_dir))

        doc_dir = "%s/doc/SBL/%s" % (new_package_dir, self.package_name)
        new_doc_dir = "%s/doc/SBL/%s" % (new_package_dir, self.package_rename)
        os.system("mv %s %s\n" % (doc_dir, new_doc_dir))

        examples_dir = "%s/examples/%s" % (new_package_dir, self.package_name)
        new_examples_dir = "%s/examples/%s" % (new_package_dir, self.package_rename)
        os.system("mv %s %s\n" % (examples_dir, new_examples_dir))

        tests_dir = "%s/tests/%s" % (new_package_dir, self.package_name)
        new_tests_dir = "%s/tests/%s" % (new_package_dir, self.package_rename)
        os.system("mv %s %s\n" % (tests_dir, new_tests_dir))



#i################################################################################
    def rename_models_package(self):

        package_dir = self.get_package_directory(self.package_name, self.package_type)
        new_package_dir = self.get_package_directory(self.package_rename, self.package_type)
        os.system("mv %s %s\n" % (package_dir, new_package_dir))

        doc_dir = "%s/doc/SBL/%s" % (new_package_dir, self.package_name)
        new_doc_dir = "%s/doc/SBL/%s" % (new_package_dir, self.package_rename)
        os.system("mv %s %s\n" % (doc_dir, new_doc_dir))


        

#i################################################################################
    def rename_applications_package(self):

        package_dir = self.get_package_directory(self.package_name, self.package_type)
        new_package_dir = self.get_package_directory(self.package_rename, self.package_type)
        os.system("mv %s %s\n" % (package_dir, new_package_dir))

        doc_dir = "%s/doc/SBL/%s" % (new_package_dir, self.package_name)
        new_doc_dir = "%s/doc/SBL/%s" % (new_package_dir, self.package_rename)
        os.system("mv %s %s\n" % (doc_dir, new_doc_dir))


#i################################################################################
    def rename_package(self):

        if "Core" in self.package_type:
            self.rename_core_package()
        elif "Models" in self.package_type:
            self.rename_models_package()
        elif "Applications" in self.package_type:
            self.rename_applications_package()

#i################################################################################

    def make_include(self, package_dir):

        if self.package_type not in "Applications":
            os.system("mkdir %s/include" % package_dir) 

        if "Models" in self.package_type:
            os.system("mkdir -p %s/include/SBL/Models" % package_dir) 

        if "CADS" in self.package_type:
            os.system("mkdir -p  %s/include/SBL/CADS" % package_dir) 
        elif "GT" in self.package_type:
            os.system("mkdir -p  %s/include/SBL/GT" % package_dir) 
        elif "CSB" in self.package_type:
            os.system("mkdir -p  %s/include/SBL/CSB" % package_dir) 
        elif "STATS" in self.package_type:
            os.system("mkdir %s/include/SBL/STATS" % package_dir) 
        elif "IO" in self.package_type:
            os.system("mkdir %s/include/SBL/IO" % package_dir) 

#i################################################################################
            
    def make_doc(self, package_dir):

        os.system("mkdir -p %s/doc/SBL/%s" % (package_dir, self.package_name)) 

#i################################################################################

    def make_tests(self, package_dir):

        os.system("mkdir -p %s/tests/%s" % (package_dir, self.package_name)) 

#i################################################################################

    def make_examples(self, package_dir):

        os.system("mkdir -p %s/examples/%s" % (package_dir, self.package_name)) 

#i################################################################################

    def make_sources(self, package_dir):

        os.system("mkdir -p %s/src/%s" % (package_dir, self.package_name)) 

#i################################################################################

    def make_plugins(self, package_dir):

        os.system("mkdir %s/plugins" % package_dir) 

#i################################################################################

    def make_demos(self, package_dir):

        os.system("mkdir -p %s/demos/data" % package_dir) 
        os.system("mkdir -p %s/demos/results" % package_dir) 
        os.system("touch %s/demos/run_%s.txt" % (package_dir, self.package_name)) 

#i################################################################################

    def make_web(self, package_dir):

        os.system("mkdir %s/web" % package_dir) 

#i################################################################################

    def make_hierarchy_of_directories(self):

        package_dir = self.get_package_directory(self.package_name, self.package_type)

        if os.path.isdir(package_dir):
            sys.exit("Error: Package %s alerady existing !!!" % self.package_name)

        os.system("mkdir %s" % package_dir) 

        if self.package_type not in "Applications":
            self.make_include(package_dir)

        self.make_doc(package_dir)

        if self.package_type not in "Models" and self.package_type not in "Applications":
            self.make_tests(package_dir)
        if self.package_type not in "Models" and self.package_type not in "Applications":
            self.make_examples(package_dir)
        if self.package_type in "Applications":
            self.make_sources(package_dir)
            self.make_plugins(package_dir)
            self.make_demos(package_dir)
            self.make_web(package_dir)

#i################################################################################
#i################################################################################

    def write_user_manual_applications_sections(self, f):

        f.write("\\section sec-%s-goals  Goals: bla bla\n" % self.package_name)
        f.write("\\comment{%%i%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%}\n\n")

        f.write("\\section sec-%s-using  Using %s\n" % (self.package_name, self.package_name))
        f.write("\\comment{%%i%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%}\n\n")

        f.write("\\subsection sec-%s-using-prereqs Pre-requisites\n" % self.package_name)
        f.write("\\comment{%%ii-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%}\n\n")

        f.write("\\subsection sec-%s-using-input Input: Specifications and File Types\n" % self.package_name)
        f.write("\\comment{%%ii-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%}\n\n")

        f.write("\\subsection sec-%s-using-output Output: Specifications and File Types\n" % self.package_name)
        f.write("\\comment{%%ii-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%-%}\n\n")

        f.write("\\section sec-%s-algos   Algorithms and Methods\n" % self.package_name)
        f.write("\\comment{%%i%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%}\n\n")

        f.write("\\section sec-%s-code  Programmer's Workflow\n" % self.package_name)
        f.write("\\comment{%%i%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%}\n\n")

        f.write("\\section sec-%s-depend  External dependencies\n" % self.package_name)
        f.write("\\comment{%%i%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%}\n\n")

    def make_package_description_file(self):

        package_dir = self.get_package_directory(self.package_name, self.package_type)
        doc_dir = "%s/doc/SBL/%s" % (package_dir, self.package_name)

        if "CADS" in self.package_type:
            typeP = "CADS"
        elif "GT" in self.package_type:
            typeP = "GT"
        elif "CSB" in self.package_type:
            typeP = "CSB"
        elif "STATS" in self.package_type:
            typeP = "STATS"
        elif "IO" in self.package_type:
            typeP = "IO"
        elif "Models" in self.package_type:
            typeP = "Models"
        elif "Applications" in self.package_type:
            typeP = "Applications"
        else:
            sys.exit("Error: %s is not a package type !" % self.package_type)

        os.system("mkdir %s/fig" % doc_dir)
        f = open("%s/UserManual.dox" % doc_dir , "w")

        f.write("/**\n")
        if typeP in "Applications":
            if self.application_group in "Data Analysis":
                f.write("\\newDataPackage{%s, %s, Here you should put an abstract of your package}\n" % (self.package_name, self.authors))
            elif self.application_group in "Space Filling Model":
                f.write("\\newSFMPackage{%s, %s, Here you should put an abstract of your package}\n" % (self.package_name, self.authors))
            elif self.application_group in "Conformational Analysis":
                f.write("\\newConformationalPackage{%s, %s, Here you should put an abstract of your package}\n" % (self.package_name, self.authors))
            elif self.application_group in "Assemblies":
                f.write("\\newAssembliesPackage{%s, %s, Here you should put an abstract of your package}\n" % (self.package_name, self.authors))
            else:
                print "Not an existing group !"
                exit(1)
        else:
            f.write("\\new%sPackage{%s, Here you should put an abstract of your package}\n" % (typeP, self.package_name))
            
        f.write("*/\n\n")

        f.write("/**\n")
        f.write("\\startPackageUserManual{%s}\n\n" % self.package_name)
        if typeP in "Applications":
            f.write("\\addAuthors{%s}\n\n" % self.authors)
        f.write("\\addLogoLegend{%s}\n\n" % self.package_name)
        f.write("\\tableofcontents\n\n")
        f.write("Here, you should provide the User Manual of your package.\n\n")
        if typeP in "Applications":
            self.write_user_manual_applications_sections(f)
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

        self.make_hierarchy_of_directories()
        self.prepare_documentation()
        
#i################################################################################

    def run(self):

        if self.list_packages:
            self.list_all_packages()
        elif self.package_rename:
            self.rename_package()
        else:
            self.create_new_package()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-p", dest="package_name", type="string", help="Name of the new package")
parser.add_option("-t", dest="package_type", type="string",  help="Type of the new package (Core::CADS, Core::GT, Core::CSB, Models, Applications)")
parser.add_option("-g", dest="application_group", type="string",  help="For applications only: group containing the application")
parser.add_option("-a", dest="authors", type="string",  help="For applications only: authors of the application")

parser.add_option("-l", action="store_true", dest="list_packages", default=False, help="List the available packages with their executables if any (excluding examples and tests)")

parser.add_option("-r", dest="package_rename", type="string", help="Rename an existing package")

(options, args) = parser.parse_args()

if not options.list_packages and not options.package_rename:
    if options.package_type in "Applications" and (not options.application_group or not options.authors):
        sys.exit("For applications, you have to provide a group of applications (-g) and the authors (-a) !")

if (options.package_type and options.package_name) or options.list_packages:
    manager = SBL_package_creator(options)
    manager.run()
else:
    sys.exit("You should provide one of the options (package creation, renaming or listing) !")
