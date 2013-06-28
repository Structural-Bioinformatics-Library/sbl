#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb

class ABS_package_doc_manager:

    def __init__(self, options):
        self.m_options = options
        
        self.main_directory = options.main_directory
        self.package_name = options.package_name

        if not options.browser:
            self.browser = "NULL"
        if options.browser == "f" or options.browser == "":
            self.browser = "firefox"
        elif options.browser == "g":
            self.browser = "google-chrome"
            
        self.list_packages = options.list_packages

        self.abs_software_suite = self.getenv("ABS_SOFT_SUITE")
        if self.abs_software_suite in "NULL":
            self.abs_software_suite = self.main_directory

#i################################################################################
    def getenv(self, name):
        if not(name in os.environ.keys()):
            return "NULL"
        else:
            return os.environ.get(name)

#i################################################################################
    def generate_figures(self):
        # test whether the var exists

        if self.m_options.overall_doc:
            fig_dir = "%s/Documentation/doc/fig" % self.abs_software_suite
        else:
            return 0
        
        dirList=os.listdir(fig_dir)
        for fname in dirList:
            m = re.search(r'(.*)\.pdf$', fname)
            if m:
                os.system("convert -antialias %s/%s.pdf  %s/%s.jpg" % (fig_dir, m.group(1), fig_dir, m.group(1)))


#i################################################################################
    def list_part_packages(self, part_name):

        main_dir = self.getenv("ABS_SOFT_SUITE")
        if main_dir in "NULL":
            main_dir = self.main_directory
        find_cmd = "find %s/%s -mindepth 1 -maxdepth 1" % (main_dir, part_name)
        for path in os.popen(find_cmd).readlines():
            rem_package_name = re.search(r'ABS-.+/(.+)', path)
            print rem_package_name.group(1)



#i################################################################################
    def list_core_packages(self):

        print "\n###################"
        print "#ABS-core packages#"
        print "###################\n"
        self.list_part_packages("ABS-core")


#i################################################################################
    def list_models_packages(self):

        print "\n#####################"
        print "#ABS-models packages#"
        print "#####################\n"
        self.list_part_packages("ABS-models")


#i################################################################################
    def list_applications_packages(self):

        print "\n###########################"
        print "#ABS-applications packages#"
        print "###########################\n"
        self.list_part_packages("ABS-applications")


#i################################################################################
    def list_all_packages(self):

        self.list_core_packages()
        self.list_models_packages()
        self.list_applications_packages()

#i################################################################################
    def overall_doc(self):
        # test whether the var exists

        main_doc_dir = "%s/Documentation/doc" % self.abs_software_suite
        os.chdir(main_doc_dir)
        os.system("doxygen")
        os.system("%s html/index.html" % self.browser)

#i################################################################################
    def make_package_dox_files(self):

        # test whether the var exists
        main_dir = self.getenv("ABS_SOFT_SUITE")
        if main_dir in "NULL":
            main_dir = self.main_directory

        main_doc_dir = "%s/Documentation/package-config-files" % self.abs_software_suite 
        find_cmd = "find %s -maxdepth 2 -name %s" % (main_dir, self.package_name)
        for path in os.popen(find_cmd).readlines():
            rem_line = re.search(r'(.*)\n', path)
            package_doc_dir  =  "%s/doc" % rem_line.group(1)
            os.system("mkdir %s/%s_test" % (package_doc_dir, self.package_name))
            os.system("cp -r %s/%s/* %s/%s_test" % (package_doc_dir, self.package_name, package_doc_dir, self.package_name))
            os.system("cp -r %s/* %s/%s_test" % (main_doc_dir, package_doc_dir, self.package_name))

            os.chdir("%s/%s_test" % (package_doc_dir, self.package_name))

            #convert figs if option allows
            if self.m_options.generate_fig:
                fig_dir = "%s/%s_test/fig" % (package_doc_dir, self.package_name)
                dirList=os.listdir(fig_dir)
                for fname in dirList:
                    m = re.search(r'(.*)\.pdf$', fname)
                    if m:
                        os.system("convert -antialias %s/%s.pdf  %s/%s.jpg" % (fig_dir, m.group(1), fig_dir, m.group(1)))


            os.system("doxygen")
            if self.browser not in "NULL":
                os.system("%s html/index.html" % self.browser)

#i################################################################################
                
    def run(self):

        if self.list_packages:
            self.list_all_packages()

        if self.m_options.generate_fig:
            self.generate_figures()

        if self.m_options.overall_doc:
            self.overall_doc()
        else:
            self.make_package_dox_files()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-d", dest="main_directory", type="string", default="..", help="Main directory (default is the parent one)")
parser.add_option("-f", action="store_true", dest="generate_fig", default=False, help="Generate the figures from the pdf")
parser.add_option("-p", dest="package_name", type="string", help="Name of the package (default are all)")
parser.add_option("-b", dest="browser", choices=["NULL", "f","g"], default="NULL", help="Browser used: f:firefox  g:chrome")
parser.add_option("-o", action="store_true", dest="overall_doc", default=False, help="Generate the overall doc")
parser.add_option("-l", action="store_true", dest="list_packages", default=False, help="List the available packages")


(options, args) = parser.parse_args()

if options.package_name or options.overall_doc or options.list_packages:
    manager = ABS_package_doc_manager(options)
    manager.run()
else:
    sys.exit("You should provide a type and a name of package !")
