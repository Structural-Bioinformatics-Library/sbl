#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb
import SBL

if __name__ == '__main__':
    parser = OptionParser()

    parser.add_option("-B", dest="Bibtex", action="store_true", help="Renice the bibtex files by copying the original ones into the SBL (requires the env. ABS_SOFT_COMMON).")
    parser.add_option("-M", dest="Macros", action="store_true", default=False, help="Renice the macros-*.sty  files by copying the original ones into the SBL (requires the env. ABS_SOFT_COMMON).")

    (options, args) = parser.parse_args()

    if options.Bibtex:
        os.system("cp %s/tex/bib/*bib %s/doc/SBL" % (SBL.get_env("ABS_SOFT_COMMON"), SBL.get_env("SBL_DIR")))
    elif options.Macros:
        os.system("cp %s/scripts_dev/latex/sty/macros-*.sty %s/doc/SBL" % (SBL.get_env("ABS_SOFT_COMMON"), SBL.get_env("SBL_DIR")))
        
