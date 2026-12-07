#!/usr/bin/env python3

import re  #regular expressions
import sys #misc system
import os
import pdb
import argparse
import shutil



def local_get_env(name):
    if not(name in os.environ.keys()):
        return None
    else:
        return os.environ.get(name)

# Main class
#i################################################################################
class SBL_package_doc_manager:

    def __init__(self, options):
        self.options = options

        if self.options.doxygen is None:
            self.doxygen = "doxygen"
        else:
            self.doxygen = self.options.doxygen

        # source files of the SBL
        self.sbl = options.sbl
        if self.sbl in "NULL":
            self.sbl = local_get_env("SBL_DIR") # SBL.get_env()
        if self.sbl in "NULL":
            sys.exit("environment variable SBL_DIR is not defined !")

        # output
        self.sbl_dir_doc = options.directory_output
        if self.sbl_dir_doc in "NULL":
            self.sbl_dir_doc = local_get_env("SBL_DIR_DOC") # SBL.get_env()
        if self.sbl_dir_doc == None:
            self.sbl_dir_doc = "/tmp/sbl_doc"

        # browser used to see the doc
        if options.browser == "f" or options.browser == "":
            self.browser = "firefox"
        elif options.browser == "g" or options.browser == "c":
            self.browser = "google-chrome"
        else:
            self.browser = "NULL"

        # self.internal_docs = options.internal_docs
        # self.package_doc = options.package_doc
        # self.cleaning = options.cleaning
        # self.server_based_search = options.server_based_search



    def add_css(self):
        os.chdir("%s/share/doc/SBL" % self.sbl_dir_doc)
        # NB: we no longer replace the generated doxygen.css with the old
        # Doxygen.css because modern Doxygen versions generate HTML that
        # relies on CSS rules absent from that legacy file.  Custom style
        # overrides live in sbl.css (HTML_EXTRA_STYLESHEET in the Doxyfile).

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

        package_dir = "%s/Core/%s/doc" % (self.sbl, self.options.package_doc)
        if not os.path.isdir(package_dir):
            package_dir = "%s/Models/%s/doc" % (self.sbl, self.options.package_doc)
            if not os.path.isdir(package_dir):
                package_dir = "%s/Applications/%s/doc" % (self.sbl, self.options.package_doc)

                if not os.path.isdir(package_dir):
                    str  = "%s is not a valid package name! Lauch the command from the root" % self.options.package_doc
                    sys.exit(str)

        if not os.path.isdir(self.sbl_dir_doc):
            print("Creating directory %s ..." % self.sbl_dir_doc)
            os.system("mkdir %s" % self.sbl_dir_doc)

        os.chdir("%s" % self.sbl_dir_doc)
        os.system("mkdir -p share/doc/SBL")

        os.system("cp -r %s share" % (package_dir))
        os.system("cp -r %s/doc share" % self.sbl)

        # Package manuals reference images from ../fig.  Mirror the CMake
        # documentation install by merging the selected package's figures into
        # the shared SBL figure directory.
        package_fig_dir = "%s/SBL/%s/fig" % (package_dir, self.options.package_doc)
        if os.path.isdir(package_fig_dir):
            shutil.copytree(package_fig_dir, "share/doc/SBL/fig", dirs_exist_ok=True)

        # Keep links to package notebooks valid in a package-only build.  The
        # full CMake documentation install stages the same demos directory.
        package_root = os.path.dirname(package_dir)  # e.g. $SBL_DIR/Core/Loop_sampling
        package_demo_dir = "%s/demos/%s" % (package_root, self.options.package_doc)
        if os.path.isdir(package_demo_dir):
            shutil.copytree(
                package_demo_dir,
                "share/doc/SBL/demos/%s" % self.options.package_doc,
                dirs_exist_ok=True,
            )

        print(os.getcwd())
        os.chdir("share/doc/SBL")

        if self.options.internal_docs:
            os.system("cp -r %s/doc/SBL/* ." % self.sbl)
            doxyfile = open("Doxyfile", "a")
            doxy_internal = open("DoxyfileInternalSwitch", "r")
            for line in doxy_internal:
                doxyfile.write(line)
            doxy_internal.close()
            doxyfile.close()

        # In one_package_doc mode cmake never runs, so ../../../include does not
        # exist.  Append the package's actual include (and src) directories so
        # that doxygen can parse the C++ headers and expand \sbl_add_package_main_class.
        doxyfile = open("Doxyfile", "a")
        for sub in ("include", "src"):
            d = "%s/%s" % (package_root, sub)
            if os.path.isdir(d):
                doxyfile.write("\nINPUT += %s" % d)
        # The package's examples and programs, for \include and \snippet (the full CMake install copies them to
        # examples/ and src/)
        for sub in ("examples", "src"):
            d = "%s/%s" % (package_root, sub)
            if os.path.isdir(d):
                doxyfile.write("\nEXAMPLE_PATH += %s" % d)
        doxyfile.write("\n")
        doxyfile.close()

        cmd = "%s Doxyfile > doxy.log" % self.doxygen
        print(cmd)
        os.system(cmd)


        self.add_packages_logo()
        self.add_css()

        if not (self.browser in "NULL"):
            os.system("%s html/index.html" % self.browser)
        else:
            print("Main page in: %s/share/doc/SBL/html/index.html" % (self.sbl_dir_doc))

#i################################################################################
    def overall_doc(self):

        if not os.path.isdir(self.sbl_dir_doc):
            print("Creating directory %s ..." % self.sbl_dir_doc)
            os.system("mkdir %s" % self.sbl_dir_doc)

        os.chdir("%s" % self.sbl_dir_doc)
        os.system("mkdir -p share/doc/SBL")
        # Use SBL_DOC_ONLY to skip compilation and only install documentation
        # Use -j for parallel make (80% of CPU count, minimum 1)
        import multiprocessing
        #num_jobs = max(1, int(multiprocessing.cpu_count() * 0.8))
        num_jobs = 1
        cmd = "cmake %s -DCMAKE_INSTALL_PREFIX=%s -DSBL_DOC_ONLY=ON > /dev/null; make -j%d install > /dev/null;" % (self.sbl, self.sbl_dir_doc, num_jobs)
        if self.options.debug:
            print( ("===(Debug) From %s, cmd which copies the doc is %s " % (os.getcwd(), cmd) ) )
        os.system(cmd)
        os.chdir("share/doc/SBL")
        # note that default is False
        if self.options.internal_docs:
            os.system("cp -r %s/doc/SBL/* ." % self.sbl)
            doxyfile = open("Doxyfile", "a")
            doxy_internal = open("DoxyfileInternalSwitch", "r")
            for line in doxy_internal:
                doxyfile.write(line)
            doxy_internal.close()
            doxyfile.close()

        doxyfile = open("Doxyfile", "a")

        if self.options.server_based_search != None:
            doxyfile.write("\nSERVER_BASED_SEARCH    = YES\n")
            doxyfile.write("SEARCHENGINE_URL        = %s/cgi-bin/doxysearch.cgi\n" % self.options.server_based_search)
            doxyfile.write("EXTERNAL_SEARCH         = YES\n")
        else:
            doxyfile.write("\nSERVER_BASED_SEARCH    = NO\n")
            doxyfile.write("EXTERNAL_SEARCH         = NO\n")
        doxyfile.close()

        cmd = "%s Doxyfile > doxy.log 2> doxy.err" % self.doxygen
        if self.options.debug:
            print("Executing ",cmd)
        os.system(cmd)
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
            if re.search("warning: Detected potential recursive class relation", line):
                continue
            if re.search(r'\\iline', line):
                continue

            lines_filtered += line
        fp_filtered.write(lines_filtered)
        fp.close()
        fp_filtered.close()

        doc_dir = "%s/share/doc/SBL" % self.sbl_dir_doc
        print("Check the error files:")
        print( ("Native: %s/doxy.err" % doc_dir) )
        print( ("Filtered: %s/doxy-filtered.err" % doc_dir) )
        print( ("Nb: for problems in formulae, check %s/html/_formulas.{log,tex}" % doc_dir) )

        # Doxygen only leaves this file behind when LaTeX formula rendering failed
        log_formulae = "%s/html/_formulas.log" % doc_dir
        if os.path.isfile(log_formulae):
            print( ("Errors in log for latex formula: %s" % log_formulae) )
            sys.exit()

        self.add_packages_logo()
        self.add_css()

        if not (self.browser in "NULL"):
            os.system("%s html/index.html" % self.browser)

        else:
            print("Main page in: %s/share/doc/SBL/html/index.html" % (self.sbl_dir_doc))

        #If an external search engine, create the database and move it in html directory using doxyindexer
        if self.options.server_based_search != None:
            os.system("rm -rf html/doxysearch.db")
            os.system("doxyindexer searchdata.xml")
            os.system("mv doxysearch.db html")

#i################################################################################
    def __create_ackrc_sbl_file__(self):

        if not os.path.isfile("%s/ackrc_sbl.txt"):
            os.system("ack --create-ackrc > %s/ackrc_sbl.txt" % self.sbl_dir_doc)
            fp = open("%s/ackrc_sbl.txt" % self.sbl_dir_doc, "a")
            fp.write("--type-add=dox:ext:dox\n")
            fp.close()

#i################################################################################
    def check_doc(self):

        self.__create_ackrc_sbl_file__()
        os.system("ack -i --color --ackrc %s/ackrc_sbl.txt --type=dox todo\\s+%s/share/doc > %s/sbl_doc_check.txt" % (self.sbl_dir_doc,self.sbl_dir_doc, self.sbl_dir_doc))
        os.system("ack -i --color --ackrc %s/ackrc_sbl.txt --type=dox '\\\\toblue' %s/share/doc >> %s/sbl_doc_check.txt" % (self.sbl_dir_doc,self.sbl_dir_doc, self.sbl_dir_doc))
        os.system("ack -i --color --ackrc %s/ackrc_sbl.txt --type=dox 'sbl_begin.blue.' %s/share/doc >> %s/sbl_doc_check.txt" % (self.sbl_dir_doc,self.sbl_dir_doc, self.sbl_dir_doc))
        os.system("ack -i --color --ackrc %s/ackrc_sbl.txt --type=dox '\\\\tored' %s/share/doc >> %s/sbl_doc_check.txt" % (self.sbl_dir_doc,self.sbl_dir_doc, self.sbl_dir_doc))
        os.system("ack -i --color --ackrc %s/ackrc_sbl.txt --type=dox 'sbl_begin.red.' %s/share/doc >> %s/sbl_doc_check.txt" % (self.sbl_dir_doc,self.sbl_dir_doc, self.sbl_dir_doc))
        os.system("ack -i --color --ackrc %s/ackrc_sbl.txt --type=dox 'does not have an associated number' %s/share/doc >> %s/sbl_doc_check.txt" % (self.sbl_dir_doc,self.sbl_dir_doc, self.sbl_dir_doc))

        warnings = []
        fp = open("%s/sbl_doc_check.txt" % self.sbl_dir_doc, 'r')
        for line in fp:
            print(line)
            warnings.append(line)
        fp.close()
        if len(warnings)>0:
            print( ("sbl_doc_check.txt, num lines: %s " % len(warnings)) )

#i################################################################################

    def run(self):

        if self.options.cleaning:
            os.system("rm -rf %s" % (self.sbl_dir_doc))

        if self.options.package_doc:
            self.one_package_doc()
        else:
            self.overall_doc()

        if self.options.Check:
            self.check_doc()

# main
#i################################################################################
parser = argparse.ArgumentParser(description='My parser')

parser.add_argument("-w", "--sbl", dest="sbl", default="NULL", help="Working directory pointing to the root of the project")
parser.add_argument("-d", "--directory_output", dest="directory_output", default="NULL", help="Output directory containing the built documentation (default is sbl_doc)")
parser.add_argument("--dox", "--doxygen", dest="doxygen", help="Binary of doxygen to use")
parser.add_argument("-b", "--browser", dest="browser", choices=["NULL", "f","g","c"], default="NULL", help="Browser used: f:firefox  g:google c:chrome")
parser.add_argument("-i", "--internal_docs", dest="internal_docs", default=False, action="store_true", help="Build the internal version of the doc.")
#parser.add_argument("-p", "--package_doc", dest="package_doc", default=False,  action="store_true", help="Make the documentation of one package.")
parser.add_argument("-p", "--package_doc", dest="package_doc", default=None, help="Make the documentation of one package.")
parser.add_argument("-c", "--clean", dest="cleaning", default=False,  action="store_true", help="Clean the documentation before running.")
parser.add_argument("-s", "--server_based_search", dest="server_based_search", default=None, help="Use a server based approach for search engine in the documentation at the specified url (used when the documentation is set on a server).")

parser.add_argument("-C", "--check-doc", dest="Check", action="store_true", help="Check unfinished works in the documentation.")
parser.add_argument("--debug", dest="debug", default=False, action="store_true", help="Debug -- verbose")

options = parser.parse_args()
manager = SBL_package_doc_manager(options)
manager.run()
