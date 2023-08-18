#! /usr/bin/python3

import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import seaborn as sns

from os import path
import os



from Spectrus_experiment_T import Spectrus_Experiment_options_T, Spectrus_Experiment_T
from Spectrus_run import Spectrus_run 
import constants as c
from Tex_report import Tex_report

class Spectrus_exp_MSA_options(Spectrus_Experiment_options_T):
    def __init__(self):
        super().__init__()
        self.parser.add_argument("--dataset", dest="dataset_name", help="Dataset name", choices = [i for i in c.Datasets.keys()])

class Spectrus_exp_MSA(Spectrus_Experiment_T):
    def __init__(self,options):
        super().__init__(options)
        if self.options.exp_path == None:
            self.options.exp_path = "MSA"

    def setup_runs(self):
        # this experiment only has one run (tbh, this script is a bit useless, but keeping every experiment as
        # a python script is better for consistency
        self.run = Spectrus_run(
            exp_path = self.options.exp_path,
            dataset_name = self.options.dataset_name,
            mode = "MSA",
            dist_threshold = 20
        )

        self.commands.append(self.run.get_command())

    def compute_stats(self):
        pass

    def write_output(self):
        # self.report = Tex_report(self.options.exp_path)

        self.run.save_quality_score_plot()
        self.run.generate_vmd_script_best_k()

        # self.report.finalize()

if __name__=="__main__":
    options = Spectrus_exp_MSA_options().parse_args()

    spectrus_exp_MSA = Spectrus_exp_MSA(options)
    spectrus_exp_MSA.run()
