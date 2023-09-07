#! /usr/bin/python3

from os import path
import pdb
import sys

import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import seaborn as sns



# from Spectrus_experiment_T import Spectrus_Experiment_options_T, Spectrus_Experiment_T
# from Spectrus_run import Spectrus_run
# from Spectrus_stats_utils import VoI
# import Spectrus_default_datasets  as c # used to be constants

# from Spectrus_stats_utils import VoI
from SBL import Spectrus_experiment_T
from Spectrus_experiment_T import Spectrus_Experiment_options_T, Spectrus_Experiment_T

from SBL import Spectrus_dataset
from SBL import Spectrus_run
from Spectrus_run import Spectrus_options_map, Spectrus_run

import Spectrus_default_datasets as SPDD # as c # used to be constants

from Spectrus_stats_utils import VoI

class Spectrus_exp_stiffness_matrix_options(Spectrus_Experiment_options_T):
    def __init__(self):
        super().__init__()
        self.parser.add_argument("--dataset", dest="dataset_name", default="AcrB", help="Dataset name", choices = list(SPDD.Datasets.keys()), nargs = '?')

        self.parser.add_argument("--h-bond-stiff-range", dest="hbond_stiff",  nargs='+', type=float, default=[0, 100], help="min-max ange to be explored for hbond stiffness")
        self.parser.add_argument("--cov-stiff-range", dest="cov_stiff",  nargs='+', type=float, default=[0, 100], help="min-max ange to be explored for cov bonds stiffness")
        self.parser.add_argument("--ncov-stiff-range", dest="ncov_stiff",  nargs='+', type=float, default=[0, 100], help="min-max ange to be explored for cov bonds stiffness")
        self.parser.add_argument("--stiff-num-steps", dest="stiff_num_steps", type=int, default=11, help="Number of discretization steps for stiffness")

        # self.parser.add_argument("--h-bond-stiff-min", dest="hbond_stiff_min", type=float, default=0, help="Minimum H-bond stiffness constant to test")
        # self.parser.add_argument("--h-bond-stiff-max", dest="hbond_stiff_max", type=float, default=100, help="Maximum H-bond stiffness constant to test")
        # self.parser.add_argument("--nb-h-bond-stiff-step", dest="stiff_num_steps", type=int, default=11, help="Number of H-bond stiffness constant to test")

        # self.parser.add_argument("--cov-stiff-min", dest="cov_stiff_min", type=float, default=0, help="Minimum covalent bond stiffness constant to test")
        # self.parser.add_argument("--cov-stiff-max", dest="cov_stiff_max", type=float, default=100, help="Maximum covalent bond stiffness constant to test")
        # self.parser.add_argument("--nb-cov-stiff-step", dest="stiff_num_steps", type=int, default=11, help="Number of covalent bond stiffness constant to test")


class Spectrus_exp_stiffness_matrix(Spectrus_Experiment_T):
    def __init__(self,options):
        super().__init__(options)
        if self.options.exp_path == None:
            self.options.exp_path = "exp_stiffness_matrix"

    def setup_runs(self):
        # enm_run is a reference run to which the other run will be compared
        om_enm = Spectrus_options_map()
        om_enm.set("exp_path", path.join(self.options.exp_path, self.options.dataset_name))
        om_enm.set("dataset_name", self.options.dataset_name)
        om_enm.set("dataset",  SPDD.Datasets[self.options.dataset_name])

        om_enm.set("ncov_max_dist", 10)
        om_enm.set("mode",  "ENM")

        self.enm_run = Spectrus_run(om_enm)
        self.commands.append(self.enm_run.get_command())

        self.h_bond_stifness_values    =   list(np.linspace(self.options.hbond_stiff[0], self.options.hbond_stiff[1], self.options.stiff_num_steps))
        self.cov_bond_stifness_values  = list(np.linspace(self.options.cov_stiff[0], self.options.cov_stiff[1], self.options.stiff_num_steps))
        self.ncov_bond_stifness_values = list(np.linspace(self.options.ncov_stiff[0], self.options.ncov_stiff[1], self.options.stiff_num_steps))

        # create runs with varying stiffness constants
        self.dm_runs = []
        for h_bond_stiffness in self.h_bond_stifness_values:
            for cov_bond_stiffness in self.cov_bond_stifness_values:
                om = Spectrus_options_map()

                om.set("exp_path", self.options.exp_path)
                om.set("dataset_name", self.options.dataset_name)
                om.set("dataset",  SPDD.Datasets[self.options.dataset_name])

                om.set("ncov_max_dist", 10)
                om.set("mode", "DM")

                om.set("use_dssp",  True)
                om.set("stiffness_const",  {"NCOV" : 1, "COV" : cov_bond_stiffness, "HBOND" : h_bond_stiffness})
                self.dm_runs.append( Spectrus_run(om) )


        # then, add the commands for all those runs
        for run in self.dm_runs:
            self.commands.append(run.get_command())
            run.dump()
        #sys.exit()

    def compute_stats(self):
        ref_clustering = self.enm_run.get_best_clustering()
        k_ref = self.enm_run.get_best_k()

        # We organise the varying parameters in a matrix
        self.VoI_matrix = pd.DataFrame(columns = self.h_bond_stifness_values, index = self.cov_bond_stifness_values, dtype = float)
        self.best_k_matrix = pd.DataFrame(columns = self.h_bond_stifness_values, index = self.cov_bond_stifness_values, dtype = int)

        self.diff_k_matrix = pd.DataFrame(columns = self.h_bond_stifness_values, index = self.cov_bond_stifness_values, dtype = int)


        for run in self.dm_runs:
            # the map with the 3 stiffnesses
            stiffnesses = run.get_option("stiffness_const") # run.stiffness_const
            h_bond_stiffness = stiffnesses["HBOND"]
            cov_bond_stiffness = stiffnesses["COV"]

            clustering = run.get_best_clustering()
            k = run.get_best_k()

            # we compute for each run the Variation of informatiom (VoI)
            # between its best clustering and the reference run's best
            # clustering
            dist = VoI(ref_clustering,clustering)

            # we save k and the VoI in matrices for experiment-wide plots
            self.VoI_matrix[h_bond_stiffness][cov_bond_stiffness] = dist
            self.best_k_matrix[h_bond_stiffness][cov_bond_stiffness] = k
            self.diff_k_matrix[h_bond_stiffness][cov_bond_stiffness] = k-k_ref

    def write_output(self):
        # we first save experiment-wide plots and file
        self.save_VoI_matrix_plot()
        self.save_diff_k_plot()

        self.VoI_matrix.to_csv(path.join(self.options.exp_path, "VoI_matrix.csv"))
        self.best_k_matrix.to_csv(path.join(self.options.exp_path, "best_k_matrix.csv"))
        self.diff_k_matrix.to_csv(path.join(self.options.exp_path, "diff_k_matrix.csv"))

        # we then save run-wide plots
        self.enm_run.save_quality_score_plot()
        # for run in self.dm_runs:
        #     run.save_quality_score_plot()

    def save_VoI_matrix_plot(self):
        plt.clf()
        ax = sns.heatmap(self.VoI_matrix)

        def formx(x,pos):
            return f"{self.h_bond_stifness_values[int(x)]:.3g}"

        def formy(x,pos):
            return f"{self.cov_bond_stifness_values[int(x)]:.3g}"

        ax.yaxis.set_major_formatter(formx)
        ax.set_xticklabels(ax.get_xticklabels(), rotation=90, ha='right')

        ax.xaxis.set_major_formatter(formy)
        ax.set_yticklabels(ax.get_yticklabels(), rotation=0, ha='right')

        ax.set(xlabel = "H-bond stiffness",ylabel="covalent bond stiffness") # title="Variation of information between ENM and DM clusterings with varying stiffness constants",
        ax.figure.savefig(path.join(self.options.exp_path, "VoI_matrix.pdf"),bbox_inches='tight')

    def save_diff_k_plot(self):
        plt.clf()
        ax = sns.heatmap(self.diff_k_matrix)

        def formx(x,pos):
            return f"{self.h_bond_stifness_values[int(x)]:.3g}"

        def formy(x,pos):
            return f"{self.cov_bond_stifness_values[int(x)]:.3g}"

        ax.yaxis.set_major_formatter(formx)
        ax.set_xticklabels(ax.get_xticklabels(), rotation=90, ha='right')

        ax.xaxis.set_major_formatter(formy)
        ax.set_yticklabels(ax.get_yticklabels(), rotation=0, ha='right')

        ax.set(xlabel = "H-bond stiffness",ylabel="covalent bond stiffness")
        # title="Variation of information between ENM and DM clusterings with varying stiffness constants",
        ax.figure.savefig(path.join(self.options.exp_path, "diff_k_matrix.pdf"),bbox_inches='tight')





if __name__=="__main__":
    options = Spectrus_exp_stiffness_matrix_options().parse_args()

    spectrus_exp_stiffness_matrix = Spectrus_exp_stiffness_matrix(options)
    spectrus_exp_stiffness_matrix.run()
