#!/usr/bin/env python3

import os
import sys
import glob
import argparse
import warnings
from multiprocessing import Pool, cpu_count

from SBL.AF_scoring import *
from SBL.Params_base import *

STRUCTURE_EXTENSIONS = ("*.pdb", "*.cif", "*.mmcif")

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)


# Parallel scoring: the model is shipped once per worker (initializer), not once per file
_worker_model = None

def _init_worker(model):
    global _worker_model
    warnings.simplefilter("ignore")
    _worker_model = model

def _score_one_file(ifpath, ofpath, corr_out_fn, set_occupancy):
    try:
        _worker_model.predict_pdb(ifpath, ofpath, corr_out_fn=corr_out_fn, set_occupancy=set_occupancy)
        return ifpath, None
    except Exception as e:
        return ifpath, repr(e)


class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.m_options = options
        self.m_file_to_chains = dict()

        # secure the access to the file containing the weights of the scoring function
        self.m_joblib = None
        if self.m_options.weights_path is not None:
            self.m_joblib = self.m_options.weights_path
        elif self.m_options.m_mode.lower() == "scoring":
            self.m_sbl = getenv_or_die("SBL_DIR")
            tmp = f"{self.m_sbl}/Applications/Alphafold_analysis/scripts/parameters/abstraqt.pkl.tar.gz"
            if os.path.exists(tmp):
                self.m_joblib = tmp
        if self.m_joblib is None:
            sys.exit( "Weights scores file could not be found; exiting" )

    def get_input_files(self):
        """Files passed with -f, plus all PDB/mmCIF files found in --idpath"""
        ifpaths = list(self.m_options.m_ifpaths)
        if self.m_options.pdbdir_path:
            if not os.path.isdir(self.m_options.pdbdir_path):
                sys.exit( ("Directory <%s> does not exist: exiting." % self.m_options.pdbdir_path) )
            for ext in STRUCTURE_EXTENSIONS:
                ifpaths += glob.glob(os.path.join(self.m_options.pdbdir_path, ext))
        return sorted(set(ifpaths))

    def score_one_file(self, model, ifpath):
        corr_out_fn = None if self.m_options.no_plots else self.m_options.corr_out_fn
        model.predict_pdb(ifpath, self.m_options.outpdb_path, corr_out_fn=corr_out_fn, set_occupancy=self.m_options.set_occupancy)

    def score_files_parallel(self, model, ifpaths):
        odpath = self.m_options.m_odpath
        os.makedirs(odpath, exist_ok=True)

        tasks = []
        for ifpath in ifpaths:
            prefix = os.path.splitext(os.path.basename(ifpath))[0]
            ofpath = os.path.join(odpath, f"{prefix}-abstraqt.pdb")
            corr_out_fn = None if self.m_options.no_plots else os.path.join(odpath, f"{prefix}-{os.path.basename(self.m_options.corr_out_fn)}")
            tasks.append((ifpath, ofpath, corr_out_fn, self.m_options.set_occupancy))

        n_jobs = self.m_options.n_jobs
        if n_jobs is None:
            n_jobs = max(1, cpu_count() - 4)
        if self.m_options.m_noparflag:
            n_jobs = 1
        n_jobs = min(n_jobs, len(tasks))

        print(f"Scoring {len(tasks)} files\nUsing {n_jobs} cores\nOutput directory: {odpath}")
        if n_jobs == 1:
            _init_worker(model)
            results = [_score_one_file(*t) for t in tasks]
        else:
            with Pool(n_jobs, initializer=_init_worker, initargs=(model,)) as pool:
                results = pool.starmap(_score_one_file, tasks)

        failures = [(f, err) for f, err in results if err is not None]
        for f, err in failures:
            print(f"Error processing {f}: {err}")
        print(f"Done: {len(results) - len(failures)} succeeded, {len(failures)} failed")

    def run(self):
        if self.m_options.m_mode.lower() == "training":
            model = Abstraqt(cutoffs=self.m_options.cutoffs,
                             k=self.m_options.k,
                             percents=self.m_options.percentages)
            model.fit(self.m_options.data_path, n_jobs=self.m_options.n_jobs)
            model.save(self.m_options.weights_path)
        elif self.m_options.m_mode.lower() == "scoring":
            ifpaths = self.get_input_files()
            if len(ifpaths) == 0:
                sys.exit( "No input PDB/mmCIF file: use -f and/or --idpath; exiting" )

            model = Abstraqt.load(self.m_joblib)
            # single file without --idpath: legacy behavior, output to --outpath
            if len(ifpaths) == 1 and not self.m_options.pdbdir_path:
                self.score_one_file(model, ifpaths[0])
            else:
                self.score_files_parallel(model, ifpaths)

        else:
            print("Error: unknown mode", self.m_options.m_mode.lower())


def main():
    discarded = {"--repeats", "--idpath", "--inclfig", "--view"}
    base_parser = SBL_base_parser.get_base_parser(discarded)
    parser = argparse.ArgumentParser(description="Abstraqt parser",  parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument("--idpath",  dest="pdbdir_path", default=None, help="Input directory with input PDB/mmCIF files (scored in parallel, outputs in --odpath)")
    parser.add_argument("--dspath",  dest="data_path", default="", help="Dataset file")
    parser.add_argument("--njobs",  dest="n_jobs", default=None, type=int, help="Number of parallel jobs (default: #cpus-4)")
    parser.add_argument("--mode", dest="m_mode", default='scoring', help="Modes offered: training, scoring (default)")
    parser.add_argument("--weights", dest="weights_path", default=None, help="Abstraqt parameters file")
    parser.add_argument("--cutoffs", nargs='+',  dest="cutoffs", default=[10], type=int, help="Distance cutoffs for arity calculation")
    parser.add_argument("--percentages", nargs='+',  dest="percentages", default=[10, 30, 50, 70, 90], help="Percentages for arity calculation")
    parser.add_argument("--outpath", dest="outpdb_path", default="out.pdb", help="Path to output PDB file (Abstraqt score in B factor column); single file mode only")
    parser.add_argument("--knn-neighbors",  dest="k", default=100, type=int, help="Number of neighbors for kNN regressor")
    parser.add_argument("--score-on-occupancy-col", dest="set_occupancy", default=False, action="store_true", help="Writes Abstraqt score on the occupancy column")
    parser.add_argument("--corr-outpath", dest="corr_out_fn", default="plddt-abstraqt-corr.pdf", help="Filename for abstraqt-pLDDT correlation plot (pLDDT read from B factor column of the input file); in directory mode, used as suffix")
    parser.add_argument("--no-plots", dest="no_plots", default=False, action="store_true", help="Does not create plots, only returns PDB file")

    options = parser.parse_args()
    proj   = Project(options)
    proj.run()

if __name__ == '__main__':
    main()
