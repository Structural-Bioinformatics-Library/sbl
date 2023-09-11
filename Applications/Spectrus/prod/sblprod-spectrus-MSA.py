#! /usr/bin/python3


from os import path
import os
import argparse
import sys
import pdb

import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import seaborn as sns

from SBL import Spectrus_experiment_T
from Spectrus_experiment_T import Spectrus_Experiment_options_T, Spectrus_Experiment_T

from SBL import Spectrus_dataset
from SBL import Spectrus_run
from Spectrus_run import Spectrus_options_map, Spectrus_run
from SBL import Spectrus_default_datasets as SPDD # as c # used to be constants
from Spectrus_tex_report import Tex_report

class Spectrus_exp_MSA_options(Spectrus_Experiment_options_T):
    def __init__(self):
        super().__init__()
        self.parser.add_argument("--dataset", dest="dataset_name", help="Dataset name", choices =  list(SPDD.Datasets.keys()))


class Spectrus_exp_MSA(Spectrus_Experiment_T):
    def __init__(self, options):
        super().__init__(options)
        if self.options.odir == None:
            self.options.odir = "exp-MSA"

        if self.options.dataset_name  is None:
            sys.exit("Specify the dataset name")

    def setup_runs(self):
        # this experiment only has one run (tbh, this script is a bit useless, but keeping every experiment as
        # a python script is better for consistency
        om = Spectrus_options_map()

        om.set("exp_path", path.join(self.options.odir, self.options.dataset_name))
        om.set("dataset_name", self.options.dataset_name)

        # make sure with have a MSA file
        ds = SPDD.Datasets[self.options.dataset_name]
        if not os.path.exists(ds.get_msa_file_path()):
            sys.exit("This experiment needs a fasta .fa MSA file")

        om.set("dataset",  ds)
        om.set("mode",  "MSA")
        om.set("dist_threshold",  20)

        self.run = Spectrus_run(om)
        self.commands.append(self.run.get_command())
        print(str(self.run.get_command()))

    def compute_stats(self):
        pass

    def write_output(self):
        self.run.save_quality_score_plot()
        self.run.generate_vmd_script_best_k()
        # self.report.finalize()



if __name__=="__main__":
    options = Spectrus_exp_MSA_options().parse_args()

    spectrus_exp_MSA = Spectrus_exp_MSA(options)
    spectrus_exp_MSA.run()
