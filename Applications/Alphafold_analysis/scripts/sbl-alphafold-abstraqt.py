#!/usr/bin/env python3

import argparse
import warnings
from SBL.AF_scoring import *
from SBL.Params_base import *

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)


class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.m_options = options
        self.m_file_to_chains = dict()

        # secure the access to the file containing the weights of the scoring function
        if self.m_options.weights_path is not None:
            self.m_joblib = self.m_options.weights_path
        else:
            self.m_sbl = getenv_or_die("SBL_DIR")
            tmp = f"{self.m_sbl}/Applications/Alphafold_analysis/scripts/parameters/abstraqt.joblib.gz"
            if os.path.exists(tmp):
                self.m_joblib = tmp
        if self.m_joblib is None:
            sys.exit( "Weights scores file could not be found; exiting" )


        # also need to secure the access to reliability.txt
        where  = os.path.dirname(self.m_joblib)
        self.m_reliability = f"{where}/reliability.txt"
        assert(os.path.exists(self.m_reliability))

    def run(self):

        if self.m_options.m_mode.lower() == "training":
            model = Abstraqt(local_cutoffs=self.m_options.cutoffs,
                             arity_percents=self.m_options.percentages,
                             score2d_fn=self.m_reliability)
            model.fit(self.m_options.data_path, self.m_options.pdbdir_path)
            model.save(self.m_options.weights_path)
        elif self.m_options.m_mode.lower() == "scoring":
            model = Abstraqt.load(self.m_joblib)
            model.score2d_fn = self.m_reliability
            model.predict_pdb(self.m_options.m_ifpaths[0], self.m_options.outpdb_path)

        else:
            print("Error: unknown mode", self.m_options.m_mode.lower())


discarded = {"--repeats", "--odpath", "--idpath", "--inclfig", "--view"}
base_parser = SBL_base_parser.get_base_parser(discarded)
parser = argparse.ArgumentParser(description="Abstraqt parser",  parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)

parser.add_argument("--idpath",  dest="pdbdir_path", default=[], help="Input directory with input PDB/mmcif files")
parser.add_argument("--dspath",  dest="data_path", default="", help="Dataset file")
parser.add_argument("--mode", dest="m_mode", default='scoring', help="Modes offered: training, scoring (default)")
parser.add_argument("--weights-path", dest="weights_path", default=None, help="Path to Abstraqt weights joblib file")
parser.add_argument("--cutoffs", nargs='+',  dest="cutoffs", default=[6, 8, 10, 12, 14], help="Distance cutoffs for arity calculation")
parser.add_argument("--percentages", nargs='+',  dest="percentages", default=[10, 30, 50, 70, 90], help="Percentages for arity calculation")
parser.add_argument("--outpath", dest="outpdb_path", default="out.pdb", help="Path to output PDB file (Abstraqt score in B factor column)")

options = parser.parse_args()
proj   = Project(options)
proj.run()
