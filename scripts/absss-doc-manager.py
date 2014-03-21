#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb

class ABS_package_doc_manager:

    def __init__(self, options):
        self.options = options

        if options.browser == "f" or options.browser == "":
            self.browser = "firefox"
        elif options.browser == "g" or options.browser == "c":
            self.browser = "google-chrome"
        else:
            self.browser = "NULL"

        self.internal_docs = options.internal_docs

        self.package_doc = options.package_doc

        self.output_directory = options.directory_output

        self.abs_software_suite = options.abs_software_suite

        if self.abs_software_suite in "NULL":
            self.abs_software_suite = self.getenv("ABSSS_DIR")
        elif self.abs_software_suite in "andrea":
            self.abs_software_suite = "%s/projects/proj-research/andrea-thesis/trunk/abs-soft-suite" % self.getenv("HOME")

        if self.abs_software_suite in "NULL":
            sys.exit("environment variable ABSSS_DIR is not defined !")

#i################################################################################
    def getenv(self, name):
        if not(name in os.environ.keys()):
            return "NULL"
        else:
            return os.environ.get(name)

#i################################################################################

    def add_packages_logo(self):
        output_html = "html"
        output_fig = "fig"
        files = os.listdir(output_fig)
        for filename in files:
            if re.search(r'.+_logo\.jpg', filename):
                os.system("cp fig/%s html" % filename)

        files = os.listdir(output_html)
        for filename in files:
            if re.search(r'^group\_\_.+\.html', filename):
                html_group_file = open("html/" + filename, "r")
                new_html_group_file = open("html/new_" + filename, "w")
                for line in html_group_file:
                    rem_package_name = re.search(r'memdesc:group\_\_(.+)\-package', line)
                    if rem_package_name:
                        package_name = re.sub("__", "_", rem_package_name.group(1))
                        new_line = re.sub("<td class=\"mdescLeft\">", "<td class=\"mdescLeft\"><img src=\"%s_logo.jpg\" height=150 width=150/>" % package_name, line)
                    else:
                        new_line = line
                    new_html_group_file.write(new_line)
                html_group_file.close() 
                new_html_group_file.close() 
                os.system("mv html/new_%s html/%s" % (filename, filename))

#i################################################################################
    def one_package_doc(self):

        package_dir = "ABS-core/%s/doc" % self.package_doc
        if not os.path.isdir(package_dir):
            package_dir = "ABS-models/%s/doc" % self.package_doc
            if not os.path.isdir(package_dir):
                package_dir = "ABS-applications/%s/doc" % self.package_doc
                if not os.path.isdir(package_dir):
                    str  = "%s is not a valid package name! Lauch the command from the root" % self.package_doc
                    sys.exit(str)

        if not os.path.isdir(self.output_directory):
            print "Creating directory %s ..." % self.output_directory
            os.system("mkdir %s" % self.output_directory)
            
        os.chdir("%s" % self.output_directory)                
        os.system("cp -r %s/%s ." % (self.abs_software_suite,package_dir))
        os.system("cp -r %s/Documentation/doc ." % self.abs_software_suite)
        os.chdir("doc")

        if self.internal_docs:
            doxyfile = open("Doxyfile", "a")
            doxy_internal = open("DoxyfileInternalSwitch", "r")
            for line in doxy_internal:
                doxyfile.write(line)
            doxy_internal.close()
            doxyfile.close()

        os.system("doxygen Doxyfile > doxy.log")

        self.add_packages_logo()

        if not (self.browser in "NULL"):
            os.system("%s html/index.html" % self.browser)

#i################################################################################
    def overall_doc(self):

        if not os.path.isdir(self.output_directory):
            print "Creating directory %s ..." % self.output_directory
            os.system("mkdir %s" % self.output_directory)
            
        os.chdir("%s" % self.output_directory)

        os.system("cmake %s; make; make install;" % self.abs_software_suite)
        os.chdir("doc")

        if self.internal_docs:
            doxyfile = open("Doxyfile", "a")
            doxy_internal = open("DoxyfileInternalSwitch", "r")
            for line in doxy_internal:
                doxyfile.write(line)
            doxy_internal.close()
            doxyfile.close()

        os.system("doxygen Doxyfile > doxy.log")

        self.add_packages_logo()

        if not (self.browser in "NULL"):
            os.system("%s html/index.html" % self.browser)
        else:
            print "Main page in: %s/doc/html/index.html" % (self.output_directory)

#i################################################################################
                
    def run(self):

        if self.options.package_doc:
            self.one_package_doc()
        else:
            self.overall_doc()


# main
#i################################################################################

parser = OptionParser()

parser.add_option("-w", dest="abs_software_suite", default="NULL", help="Working directory pointing to the root of the project (type andrea for andrea's project)")
parser.add_option("-d", dest="directory_output", default="/tmp/abs_doc", help="Output directory containing the built documentation (default is abs_doc)")
parser.add_option("-b", dest="browser", choices=["NULL", "f","g","c"], default="NULL", help="Browser used: f:firefox  g:google c:chrome")
parser.add_option("-i", dest="internal_docs", action="store_true", help="Build the internal version of the doc.")
parser.add_option("-p", dest="package_doc", help="make the documentation of one package.")


(options, args) = parser.parse_args()

manager = ABS_package_doc_manager(options)
manager.run()
