#!/usr/bin/env python3

import os
import sys
import glob
import multiprocessing
from dicttoxml import dicttoxml
from pathlib import Path

from SBL.Params_base import *

# Class to specify one run
#i################################################################################
class Params_run(Params_base, Params_zero):
    def __init__(self, fpath, odpath, verbose_level, viewflag, logflag, options):
        # set manually the options for IO and interaction
        Params_base.__init__(self, fpath, odpath, verbose_level, viewflag, logflag)

        # set automatically the options for the AF analysis application: here, pick options m_patterns from argparse
        needed = ["m_patterns"]
        Params_zero.configure(self, needed, **vars(options))

    # no params of real interest to add them to the ofnames
    @override
    def get_params_signature(self):
        return "--" + self.get_ifname_nosuffix()

# Static function executed for one run
#i################################################################################
def function_executed_one_run(params_one_run: Params_run):
    patterns = params_one_run.m_patterns
    ifpath = params_one_run.get_ifpath()
    assert(len(patterns)>0 and ifpath is not None)

    # count occurances of each pattern for the given input file
    counts = {}
    for pat in patterns:
        found = re.findall(pat, open(ifpath). read())
        if params_one_run.get_verbose_level()>0:
            print("Diagnosis file/pattern/count: ", os.path.basename(ifpath), pat, len(found))
            print("\tOutput file should be:", params_one_run.get_ofpath("-counts.txt"))
        counts[pat] = len(found)
    return (params_one_run, counts)

#i################################################################################
class Project:
    def __init__(self, options):
        self.m_options = options # provided by argparse

    def process_files(self, ifpaths):

            params_run_list = [Params_run(ifpath, self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag, self.m_options) for ifpath in ifpaths]
            print(len(params_run_list))

            # 2. execute in parallel mode or not
            results = []
            if self.m_options.m_noparflag is False:
                pool = multiprocessing.Pool()  # Create a multiprocessing Pool
                results = pool.map(function_executed_one_run, params_run_list)
                pool.close() # Close the pool
                pool.join()  # Wait for all processes to finish
            else:
                for p in params_run_list:
                    results.append( function_executed_one_run(p) )
            print("Num results", len(results))


            # 3. wrie an xml file containing all results
            for params_one_run,r in results:
                print("Stats analysis for ", params_one_run.get_ifname(), r)
                xml_bytes = dicttoxml(r, custom_root="root", attr_type=False)
                xml = xml_bytes.decode()
                #print(xml)

    def run(self):
        ifpaths = []
        if len(self.m_options.m_ifpaths)>0:
            ifpaths = self.m_options.m_ifpaths
        elif self.m_options.m_idpath is not None:
            # 1. collect files with specified suffixes
            inputdir = Path(self.m_options.m_idpath)
            extensions = {".txt", ".hpp", ".cpp", ".py"}
            ifpaths = [p for p in inputdir.rglob("*") if p.suffix in extensions]
        else:
            sys.exit("Specify input files with options --ifpaths or --idpath")

        self.process_files(ifpaths)

#i################################################################################
# Select the specific arguments of interest by specifying the set of discarded options
discarded = {"--inclfig", "--repeats"}
base_parser = SBL_base_parser.get_base_parser( discarded )
parser = argparse.ArgumentParser(description="My specific parser", parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)

# create the application specific parser with the new options
parser.add_argument("--patterns", nargs='+', dest="m_patterns", default=["class", "import"], help="Patterns sought in text file(s)")

# run
options = parser.parse_args()
proj = Project(options)
proj.run()
