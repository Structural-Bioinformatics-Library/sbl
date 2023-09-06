#! /usr/bin/python3

import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import seaborn as sns

from os import path



from Spectrus_experiment_T import Spectrus_Experiment_options_T, Spectrus_Experiment_T
from Spectrus_run import Spectrus_run
from Spectrus_stats_utils import VoI
import Spectrus_default_datasets  as c # used to be constants

class Spectrus_exp_stiffness_matrix_options(Spectrus_Experiment_options_T):
    def __init__(self):
        super().__init__()
        self.parser.add_argument("--dataset", dest="dataset_name", default="AcrB", help="Dataset name", choices = list(c.Datasets.keys()), nargs = '?')

        self.parser.add_argument("--h-bond-stiff-min", dest="hbond_stiff_min", type=float, default=0, help="Minimum H-bond stiffness constant to test")
        self.parser.add_argument("--h-bond-stiff-max", dest="hbond_stiff_max", type=float, default=100, help="Maximum H-bond stiffness constant to test")
        self.parser.add_argument("--nb-h-bond-stiff-step", dest="nb_hbond_stiff_step", type=int, default=11, help="Number of H-bond stiffness constant to test")

        self.parser.add_argument("--cov-stiff-min", dest="cov_stiff_min", type=float, default=0, help="Minimum covalent bond stiffness constant to test")
        self.parser.add_argument("--cov-stiff-max", dest="cov_stiff_max", type=float, default=100, help="Maximum covalent bond stiffness constant to test")
        self.parser.add_argument("--nb-cov-stiff-step", dest="nb_cov_stiff_step", type=int, default=11, help="Number of covalent bond stiffness constant to test")


class Spectrus_exp_stiffness_matrix(Spectrus_Experiment_T):
    def __init__(self,options):
        super().__init__(options)
        if self.options.exp_path == None:
            self.options.exp_path = "exp_stiffness_matrix"

    def setup_runs(self):
        # enm_run is a reference run to which the other run will be compared
        self.enm_run = Spectrus_run(
            exp_path = self.options.exp_path,
            dataset_name = self.options.dataset_name,
            mode = "ENM"
        )
        # add the command for the reference run
        self.commands.append(self.enm_run.get_command())

        self.h_bond_stiffness_range = list(np.linspace(self.options.hbond_stiff_min,self.options.hbond_stiff_max,self.options.nb_hbond_stiff_step))
        self.cov_bond_stiffness_range = list(np.linspace(self.options.cov_stiff_min,self.options.cov_stiff_max,self.options.nb_cov_stiff_step))

        # create runs with varying stiffness constants
        self.dm_runs = []
        for h_bond_stiffness in self.h_bond_stiffness_range:
            for cov_bond_stiffness in self.cov_bond_stiffness_range:
                self.dm_runs.append(
                    Spectrus_run(
                        exp_path = self.options.exp_path,
                        dataset_name = self.options.dataset_name,
                        mode = "DM",
                        use_dssp = True,
                        stiffness_const = {"NCOV" : 1, "COV" : cov_bond_stiffness, "HBOND" : h_bond_stiffness}
                ))
        # then, add the commands for all those runs
        for run in self.dm_runs:
            self.commands.append(run.get_command())

    def compute_stats(self):
        ref_clustering = self.enm_run.get_best_clustering()

        # We organise the varying parameters in a matrix
        self.VoI_matrix = pd.DataFrame(columns = self.h_bond_stiffness_range, index = self.cov_bond_stiffness_range, dtype = float)
        self.best_k_matrix = pd.DataFrame(columns = self.h_bond_stiffness_range, index = self.cov_bond_stiffness_range, dtype = int)
        for run in self.dm_runs:
            stiffnesses = run.stiffness_const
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

    def write_output(self):
        # we first save experiment-wide plots and file
        self.save_VoI_matrix_plot()
        self.save_VoI_matrix_file()

        self.save_k_matrix_file()

        # we then save run-wide plots
        self.enm_run.save_quality_score_plot()
        # for run in self.dm_runs:
        #     run.save_quality_score_plot()

    def save_VoI_matrix_plot(self):
        plt.clf()
        ax = sns.heatmap(self.VoI_matrix)

        def formx(x,pos):
            return f"{self.h_bond_stiffness_range[int(x)]:.3g}"

        def formy(x,pos):
            return f"{self.cov_bond_stiffness_range[int(x)]:.3g}"

        ax.yaxis.set_major_formatter(formx)
        ax.set_xticklabels(ax.get_xticklabels(), rotation=90, ha='right')

        ax.xaxis.set_major_formatter(formy)
        ax.set_yticklabels(ax.get_yticklabels(), rotation=0, ha='right')

        ax.set(xlabel = "H-bond stiffness",ylabel="covalent bond stiffness") # title="Variation of information between ENM and DM clusterings with varying stiffness constants",
        ax.figure.savefig(path.join(self.options.exp_path, "VoI_matrix.pdf"),bbox_inches='tight')

    def save_VoI_matrix_file(self):
        self.VoI_matrix.to_csv(path.join(self.options.exp_path,"VoI_matrix.csv"))

    def save_k_matrix_file(self):
        self.best_k_matrix.to_csv(path.join(self.options.exp_path,"best_k_matrix.csv"))


if __name__=="__main__":
    options = Spectrus_exp_stiffness_matrix_options().parse_args()

    spectrus_exp_stiffness_matrix = Spectrus_exp_stiffness_matrix(options)
    spectrus_exp_stiffness_matrix.run()
