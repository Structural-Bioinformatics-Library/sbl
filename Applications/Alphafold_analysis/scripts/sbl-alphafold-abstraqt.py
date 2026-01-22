#!/usr/bin/env python3

import argparse
import warnings
from SBL.AF_scoring import *
from SBL.Params_base import *

class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.m_options = options
        self.m_file_to_chains = dict()

    def run(self):

        if self.m_options.m_mode.lower() == "training":
            model = Abstraqt(local_cutoffs=self.m_options.cutoffs,
                             arity_percents=self.m_options.percentages,
                             score2d_fn=self.m_options.score2d_path)
            model.fit(self.m_options.data_path, self.m_options.pdbdir_path)
            model.save(self.m_options.weights_path)
        elif self.m_options.m_mode.lower() == "scoring":
            #model = Abstraqt(local_cutoffs=self.m_options.cutoffs,
            #                 arity_percents=self.m_options.percentages,
            #                 score2d_fn=self.m_options.score2d_path)
            model = Abstraqt.load(self.m_options.weights_path)
            model.score2d_fn = self.m_options.score2d_path
            model.predict_pdb(self.m_options.m_ifpaths[0], self.m_options.outpdb_path)
            
        else:
            print("Error: unknown mode", self.m_options.m_mode.lower())


discarded = {"--repeats", "--odpath", "--idpath", "--inclfig", "--view"}
base_parser = SBL_base_parser.get_base_parser(discarded)
parser = argparse.ArgumentParser(description="Abstraqt parser",  parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)

parser.add_argument("--idpath",  dest="pdbdir_path", default=[], help="Input directory with input PDB/mmcif files")
parser.add_argument("--dspath",  dest="data_path", default="", help="Dataset file")
parser.add_argument("--mode", dest="m_mode", default='scoring', help="Modes offered: training, scoring (default)")
parser.add_argument("--wpath", dest="weights_path", default='abstraqt.joblib', help="Path to Abstraqt weights joblib file")
parser.add_argument("--cutoffs", nargs='+',  dest="cutoffs", default=[6, 8, 10, 12, 14], help="Distance cutoffs for arity calculation")
parser.add_argument("--percentages", nargs='+',  dest="percentages", default=[10, 30, 50, 70, 90], help="Percentages for arity calculation")
parser.add_argument("--outpath", dest="outpdb_path", default="out.pdb", help="Path to output PDB file (Abstraqt score in B factor column)")
parser.add_argument("--apath", dest="score2d_path", default='', help="Path to arity score file")

options = parser.parse_args()
proj   = Project(options)
proj.run()
