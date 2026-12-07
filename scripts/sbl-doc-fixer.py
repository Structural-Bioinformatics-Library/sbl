#! /usr/bin/env python3

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess

## Accessing environment variable
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

# Project
#i################################################################################
class Project:

    def __init__(self, options):
        self.options = options
        self.sbl = getenv_or_die("SBL_DIR")

    def run(self):

        if not self.options.ifname:
            self.options.ifname = "%s/share/doc/SBL/doxy.err" % getenv_or_die("SBL_DIR_DOC")

        if self.options.braces:
            self.count_braces()
        else:
            self.run_count_or_fix()

    # Spot a file of #{ != #}
    # If so, dump each line with  #{ != #}, since such lines are candidates to account for the global mismatch
    def count_braces_in_file(self, ifname):

        # record lines for which #{ !=  #}
        buffer = []

        n_total = 0
        num_lines_with_mismatch = 0
        if os.path.exists(ifname):
            with open(ifname)  as fp:
                for line in fp:
                    n_line = 0
                    for word in line.split():
                        for letter in list(word):
                            if letter == '{':
                                n_line += 1; n_total += 1
                            if letter == '}':
                                n_line -= 1; n_total -= 1
                    # found a line with mismatch
                    if n_line != 0:
                        buffer.append(line)

        # dump buffer of lines iff there is a mismatch for the total number of { and }
        if n_total != 0:
            print(("\n\n========== File %s has a mismatch number %s" % (ifname,n_total)))
            for line in buffer:
                print(line.rstrip())
            print("done\n")
        return n_total


    # Apply the above to all dox files
    def count_braces(self):
        find_cmd = "find %s -name \"*.dox\"" % self.sbl
        dox_files = os.popen(find_cmd).readlines()

        print( ("Num dox files found:%d") % len(dox_files))
        nfound = 0
        num_errors = 0

        for ifile in dox_files:
            #doxfile = os.path.split(ifile)[1]

            num_lines_with_mismatch = self.count_braces_in_file(ifile.rstrip())

            if num_lines_with_mismatch:
                num_errors += 1
                print(ifile.rstrip())

                # no editing of files
                if int(self.options.fix_level)==0:
                    continue

                if self.options.nmax and (nfound>=int(self.options.nmax)):
                     print( ("Files with errors: %d") % num_errors)
                     sys.exit()

                nfound += 1
                cmd = "emacs %s" % ifile.rstrip()
                os.system(cmd)
        print( ("Files with errors: %d") % num_errors)

    # typical error
    # /home/fcazals/projects/proj-soft/sbl-doc/share/doc/SBL/src/Conformational_ensemble_analysis/Conformational_ensemble_analysis_traits.hpp:63: warning: the name '\ilinebr' supplied as the argument of the \class, \struct, \union, or \include command is not an input file
    # Thus: one file file in question Conformational_ensemble_analysis_traits.hpp and display the line to inspect
    def run_count_or_fix(self):


        # 1:pdir 2:line (3)warning tag (4) warning
        warning_re = re.compile(r"([\w\d\._-]+):(\d+):\s+(warning:)\ +(.*)")
        lines = open(self.options.ifname, "r")

        nfound = 0
        nfixed = 0
        wmap = {}
        for line in lines:


            # if suffix specified: focus on certain file types, eg .py of .hpp or .cpp
            if self.options.suffix:
                if not re.search(self.options.suffix, line.rstrip()):
                    # print("Skipping" + line)
                    continue

            #print(line)
            warning_rem = warning_re.search(line.rstrip())
            if warning_rem:
                aux = os.path.split(warning_rem.group(1))
                fname = aux[1]
                warning = warning_rem.group(4)

                # todo: count all warnings ... only if tag not provided.
                # two settings to count: all warning, or only those with specified string
                #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
                if not self.options.tag:
                    if warning in wmap:
                        wmap[warning] += 1
                    else:
                        wmap[warning] = 0
                # for warning containing the tag only: we count with the tag
                elif re.search(self.options.tag, warning) or re.search(self.options.tag, fname):
                    if self.options.tag in wmap:
                        wmap[self.options.tag] += 1
                    else:
                        wmap[self.options.tag] = 1

                # exit if we do not fix
                if int(self.options.fix_level)==0:
                    continue

                # we intend to fix the first nmax files
                #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
                # to fix: the particular tag targetted must be defined
                if not self.options.tag:
                    sys.exit("To fix: define a warning tag to target")

                # warning tag not found
                if not (re.search(self.options.tag, warning) or re.search(self.options.tag, fname)):
                    continue

                if self.options.nmax and (nfound>=int(self.options.nmax)):
                    sys.exit()

                # finally: let us work on the files in which the warning is present
                find_cmd = "find %s -name %s" % (self.sbl, fname)
                files_found = os.popen(find_cmd).readlines()
                nfound += 1

                # just print those files to fixe
                if int(self.options.fix_level)==1:
                    print(line.rstrip())
                    continue

                # open them with emacs
                if len(files_found)==1:
                    nfixed += 1
                    cmd = "emacs %s" % files_found[0].rstrip()
                    line = warning_rem.group(2)
                    print(line)
                    os.system(cmd)
                else:
                    print("MULTIPLE FILES")
                    print(files_found)
        print("Found and fixed: %d %d\n" % (nfound,nfixed))
        print(wmap)

#options
#i################################################################################

# Examples:

# List/process warnings "End of list marker warning" in hpp files:
# sbl-doc-fixer.py -t "End of list marker" -s hpp      # counting the num of warnings
# sbl-doc-fixer.py -t "End of list marker" -s hpp -n 5 -x 1 # listing the first n=5 files
# sbl-doc-fixer.py -t "End of list marker" -s hpp -n 5 -x 2 # opening the first n=5 files

# To extract all warnings with Molecular_potential_energy and then work on the "no uniquely matching warning"
# sbl-doc-fixer.py -s hpp -t Molecular_potential_energy.hpp -x 1 > poten.txt
# sbl-doc-fixer.py -s hpp -f poten.txt -t "no uniquely matching" -x 1

# To inspect the "End of list marker" pb
# sbl-doc-fixer.py -t "End of list marker" -n 2 -x 2

parser = OptionParser()
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Process one doxy.err file; default is $SBL_DIR_DOC/share/doc/SBL/doxy.err")

parser.add_option("-t", dest="tag", help="Tag characterizing a warning to focus on a specific problem")
parser.add_option("-x", dest="fix_level", default="0", help="Fix level for input files. 0: no fix: 1;print files to fix; 2:open them; generally used with option -s and -t")
parser.add_option("-s", dest="suffix", help="File suffix to focus on certain files; not set by default")
parser.add_option("-n", dest="nmax", help="Num max of files to process")

parser.add_option("-b", action="store_true", dest="braces", default=False, help="Count braces")


(options, args) = parser.parse_args()
proj = Project(options)
proj.run()
