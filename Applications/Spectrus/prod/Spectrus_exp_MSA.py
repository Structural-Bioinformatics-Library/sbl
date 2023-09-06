#! /usr/bin/python3

import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import seaborn as sns

from os import path
import os
import argparse



from Spectrus_experiment_T import Spectrus_Experiment_options_T, Spectrus_Experiment_T
from Spectrus_run import Spectrus_run
import Spectrus_default_datasets  as c # used to be constants
from Spetrus_tex_report import Tex_report

class Spectrus_exp_MSA_options(Spectrus_Experiment_options_T):
    def __init__(self):
        super().__init__()


class Spectrus_exp_MSA(Spectrus_Experiment_T):
    def __init__(self, options):
        self.options = options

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
        self.run.save_quality_score_plot()
        self.run.generate_vmd_script_best_k()
        # self.report.finalize()



#options
#i################################################################################
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("--dataset", dest="dataset_name", help="Dataset name", choices = [i for i in c.Datasets.keys()])
parser.add_argument("--exp-path", dest="exp_path", default="MSA", help="Path for results")

options = parser.parse_args()
exp = Spectrus_exp_MSA exp(options)
exp.run()
