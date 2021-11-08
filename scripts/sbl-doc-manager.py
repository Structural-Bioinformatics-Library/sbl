#!/usr/bin/env python3

import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import pdb
# import SBL: SBL.get_env() replaced by local_get_env() to make this script autonomous ... used by sbl-release.py

def local_get_env(name):
    if not(name in os.environ.keys()):
        return None
    else:
        return os.environ.get(name)

class SBL_package_doc_manager:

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
        if self.output_directory in "NULL":
            self.output_directory = local_get_env("SBL_DIR_DOC") # SBL.get_env()
        if self.output_directory == None:
            self.output_directory = "/tmp/sbl_doc"

        self.sbl = options.sbl

        self.cleaning = options.cleaning

        self.server_based_search = options.server_based_search

        if self.sbl in "NULL":
            self.sbl = local_get_env("SBL_DIR") # SBL.get_env()

        if self.sbl in "NULL":
            sys.exit("environment variable SBL_DIR is not defined !")

#i################################################################################

    def add_css(self):
        os.chdir("%s/share/doc/SBL" % self.output_directory)
        os.system("mv Doxygen.css html/doxygen.css")

    def add_packages_logo(self):
        output_html = "html"
        output_fig = "fig"
        if self.options.debug:
            print("===(Debug) Add_package_logos from ",os.getcwd())
            print("output_fig is ",output_fig)

        files = os.listdir(output_fig)
        for filename in files:
            if re.search(r'.+_logo\.png', filename):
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
                        new_line = re.sub("<td class=\"mdescLeft\">", "<td class=\"mdescLeft\"><img src=\"%s_logo.png\" height=150 width=150/>" % package_name, line)
                    else:
                        new_line = line
                    new_html_group_file.write(new_line)
                html_group_file.close()
                new_html_group_file.close()
                os.system("mv html/new_%s html/%s" % (filename, filename))

#i################################################################################
    def one_package_doc(self):

        package_dir = "%s/Core/%s/doc" % (self.sbl, self.package_doc)
        if not os.path.isdir(package_dir):
            package_dir = "%s/Models/%s/doc" % (self.sbl, self.package_doc)
            if not os.path.isdir(package_dir):
                package_dir = "%s/Applications/%s/doc" % (self.sbl, self.package_doc)

                if not os.path.isdir(package_dir):
                    str  = "%s is not a valid package name! Lauch the command from the root" % self.package_doc
                    sys.exit(str)

        if not os.path.isdir(self.output_directory):
            print("Creating directory %s ..." % self.output_directory)
            os.system("mkdir %s" % self.output_directory)

        os.chdir("%s" % self.output_directory)
        os.system("mkdir -p share/doc/SBL")

        os.system("cp -r %s share" % (package_dir))
        os.system("cp -r %s/doc share" % self.sbl)
        print(os.getcwd())
        os.chdir("share/doc/SBL")

        if self.internal_docs:
            os.system("cp -r %s/doc/SBL/* ." % self.sbl)
            doxyfile = open("Doxyfile", "a")
            doxy_internal = open("DoxyfileInternalSwitch", "r")
            for line in doxy_internal:
                doxyfile.write(line)
            doxy_internal.close()
            doxyfile.close()

        os.system("doxygen Doxyfile > doxy.log")

        self.add_packages_logo()
        self.add_css()

        if not (self.browser in "NULL"):
            os.system("%s html/index.html" % self.browser)
        else:
            print("Main page in: %s/share/doc/SBL/html/index.html" % (self.output_directory))

#i################################################################################
    def overall_doc(self):

        if not os.path.isdir(self.output_directory):
            print("Creating directory %s ..." % self.output_directory)
            os.system("mkdir %s" % self.output_directory)

        os.chdir("%s" % self.output_directory)
        os.system("mkdir -p share/doc/SBL")
        cmd = "cmake %s -DCMAKE_INSTALL_PREFIX=%s > /dev/null; make install > /dev/null;" % (self.sbl, self.output_directory)
        if self.options.debug:
            print("===(Debug) cmd which copies the doc is " + cmd)
        os.system(cmd)
        print(os.getcwd())
        os.chdir("share/doc/SBL")


        if self.internal_docs:
            os.system("cp -r %s/doc/SBL/* ." % self.sbl)
            doxyfile = open("Doxyfile", "a")
            doxy_internal = open("DoxyfileInternalSwitch", "r")
            for line in doxy_internal:
                doxyfile.write(line)
            doxy_internal.close()
            doxyfile.close()

        doxyfile = open("Doxyfile", "a")

        if self.server_based_search != None:
            doxyfile.write("\nSERVER_BASED_SEARCH    = YES\n")
            doxyfile.write("SEARCHENGINE_URL        = %s/cgi-bin/doxysearch.cgi\n" % self.server_based_search)
            doxyfile.write("EXTERNAL_SEARCH         = YES\n")
        else:
            doxyfile.write("\nSERVER_BASED_SEARCH    = NO\n")
            doxyfile.write("EXTERNAL_SEARCH         = NO\n")
        doxyfile.close()

        os.system("doxygen Doxyfile > doxy.log 2> doxy.err")
        fp = open("doxy.err", 'r')

        fp_filtered = open("doxy-filtered.err", 'w')
        lines_filtered = ""
        for line in fp:
            #print(line)

            # the name '\_linebr' supplied as the argument of the \class, \struct, \union, or \include command is not an input file
            if re.search("linebr", line):
                continue
            if re.search("DEBUG: FC_WEIGHT", line):
                continue

            lines_filtered += line
        fp_filtered.write(lines_filtered)
        fp.close()
        fp_filtered.close()

        print("Check the error files:")
        print("Native: doxy.err")
        print("Filtered: doxy-filtered.err")

        self.add_packages_logo()
        self.add_css()

        if not (self.browser in "NULL"):
            os.system("%s html/index.html" % self.browser)

        else:
            print("Main page in: %s/share/doc/SBL/html/index.html" % (self.output_directory))

        #If an external search engine, create the database and move it in html directory using doxyindexer
        if self.server_based_search != None:
            os.system("rm -rf html/doxysearch.db")
            os.system("doxyindexer searchdata.xml")
            os.system("mv doxysearch.db html")

#i################################################################################
    def __create_ackrc_sbl_file__(self):

        if not os.path.isfile("%s/ackrc_sbl.txt"):
            os.system("ack --create-ackrc > %s/ackrc_sbl.txt" % self.output_directory)
            fp = open("%s/ackrc_sbl.txt" % self.output_directory, "a")
            fp.write("--type-add=dox:ext:dox\n")
            fp.close()

#i################################################################################
    def check_doc(self):

        self.__create_ackrc_sbl_file__()
        os.system("ack -i --color --ackrc %s/ackrc_sbl.txt --type=dox todo %s/share/doc > %s/sbl_check_doc.txt" % (self.output_directory,self.output_directory, self.output_directory))
        os.system("ack -i --color --ackrc %s/ackrc_sbl.txt --type=dox '\\\\toblue' %s/share/doc >> %s/sbl_check_doc.txt" % (self.output_directory,self.output_directory, self.output_directory))
        os.system("ack -i --color --ackrc %s/ackrc_sbl.txt --type=dox 'sbl_begin.blue.' %s/share/doc >> %s/sbl_check_doc.txt" % (self.output_directory,self.output_directory, self.output_directory))
        os.system("ack -i --color --ackrc %s/ackrc_sbl.txt --type=dox '\\\\tored' %s/share/doc >> %s/sbl_check_doc.txt" % (self.output_directory,self.output_directory, self.output_directory))
        os.system("ack -i --color --ackrc %s/ackrc_sbl.txt --type=dox 'sbl_begin.red.' %s/share/doc >> %s/sbl_check_doc.txt" % (self.output_directory,self.output_directory, self.output_directory))


        fp = open("%s/sbl_check_doc.txt" % self.output_directory, 'r')
        for line in fp:
            print(line)
        fp.close()

#i################################################################################

    def run(self):

        if self.options.Check:
            self.check_doc()
        else:
            if self.cleaning:
                os.system("rm -rf %s" % (self.output_directory))

            if self.options.package_doc:
                self.one_package_doc()
            else:
                self.overall_doc()


# main
#i################################################################################
if __name__ == '__main__':
    parser = OptionParser()

    parser.add_option("-w", "--sbl", dest="sbl", default="NULL", help="Working directory pointing to the root of the project")
    parser.add_option("-d", "--directory_output", dest="directory_output", default="NULL", help="Output directory containing the built documentation (default is sbl_doc)")
    parser.add_option("-b", "--browser", dest="browser", choices=["NULL", "f","g","c"], default="NULL", help="Browser used: f:firefox  g:google c:chrome")
    parser.add_option("-i", "--internal_docs", dest="internal_docs", default=False, action="store_true", help="Build the internal version of the doc.")
    parser.add_option("-p", "--package_doc", dest="package_doc", default=False,  action="store_true", help="Make the documentation of one package.")
    parser.add_option("-c", "--cleaning", dest="cleaning", default=False,  action="store_true", help="Clean the documentation before running.")
    parser.add_option("-s", "--server_based_search", dest="server_based_search", default=None, help="Use a server based approach for search engine in the documentation at the specified url (used when the documentation is set on a server).")

    parser.add_option("-C", "--check-doc", dest="Check", action="store_true", help="Check unfinished works in the documentation.")
    parser.add_option("--debug", dest="debug", default=False, action="store_true", help="Debug -- verbose")

    (options, args) = parser.parse_args()

    manager = SBL_package_doc_manager(options)
    manager.run()
