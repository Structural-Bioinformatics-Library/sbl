#!/usr/bin/env python3

import os
import sys
import glob
import multiprocessing
from dicttoxml import dicttoxml
from pathlib import Path
import matplotlib.pyplot as plt

from SBL.SBL_pytools import *
from SBL.Params_base import *

# Class to specify one run. NB:
# * ioi_tuple: class instance to handle the file paths
# * options: all other options
#i################################################################################
class Params_run(Params_base, Params_zero):
    def __init__(self, ioi_tuple: IOI_tuple, options):
        # set manually the options for IO and interaction
        Params_base.__init__(self, ioi_tuple)

        # set automatically the options for the AF analysis application: here, pick options m_patterns from argparse
        needed = ["m_patterns"]
        defaults = [ [] ]
        params_defaults = dict(zip(needed, defaults))

        Params_zero.configure(self, params_defaults, **vars(options))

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

def make_barplot(dico, ofpath):
    # Extract keys and values
    keys = list(dico.keys())
    values = list(dico.values())
    # Create bar plot
    plt.figure()
    plt.bar(keys, values)
    plt.xlabel('Keys')
    plt.ylabel('Values')
    plt.title('Bar Plot from Dictionary')
    #plt.show()
    plt.savefig(ofpath)
    plt.close()

#i################################################################################
class Project:
    def __init__(self, options):
        self.m_options = options # provided by argparse

    def process_files(self, ifpaths):
        # 1. create one params_run for each file to be processed
        params_run_list = [Params_run(IOI_tuple(ifpath, self.m_options.m_odpath, self.m_options.m_verbose_level, self.m_options.m_viewflag, self.m_options.m_logflag),\
                                      self.m_options) for ifpath in ifpaths]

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


        # 3. write an xml file containing all results, and collect individual figures
        pictfpath_caption_pairs = [] # list pict-filepath, caption
        for params_one_run,dico in results:
            print("Stats analysis for ", params_one_run.get_ifname(), dico)
            xml_bytes = dicttoxml(dico, custom_root="root", attr_type=False)
            xml = xml_bytes.decode()
            #print(xml)

            # make a barplot for each file processed
            ofpath = params_one_run.get_ofpath("--barplot.png")
            make_barplot(dico, ofpath)
            caption = params_one_run.get_ifname()
            pictfpath_caption_pairs.append( (ofpath, caption) )

        # 4. prepare a tex report containing all figures
        params_one_run = results[0][0]
        self.make_tex_report(params_one_run, pictfpath_caption_pairs)

    def make_tex_report(self, params_one_run, pairs):
        ofpath_tex = "%s/report.tex" % params_one_run.get_odpath()
        fp = open(ofpath_tex, "w")
        fp.write( SBL_pytools_latex.latex_begin() )

        # dump all figs
        num_cols = 2
        incl_prefix = self.m_options.m_inclfig
        fp.write( SBL_pytools_latex.figs_in_tabular("All figs", "fig:all-figs", pairs, num_cols, incl_prefix) )
        fp.write( SBL_pytools_latex.latex_end() )
        print( ("Tex report is %s" % ofpath_tex) )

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
discarded = {"--repeats"}
base_parser = SBL_base_parser.get_base_parser( discarded )
parser = argparse.ArgumentParser(description="My specific parser", parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)

# create the application specific parser with the new options
parser.add_argument("--patterns", nargs='+', dest="m_patterns", default=["class", "import"], help="Patterns sought in text file(s)")

# run
options = parser.parse_args()
proj = Project(options)
proj.run()
