#! /usr/bin/python3

import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import seaborn as sns

from os import path
import os
import sys


from Spectrus_experiment_T import Spectrus_Experiment_options_T, Spectrus_Experiment_T
from Spectrus_run import Spectrus_run
from Spectrus_stats_utils import VoI
import Spectrus_default_datasets  as c # used to be constants
from Spectrus_tex_report import Tex_report

graph_template = """
graph G {
	graph [layout=circo]
	ENM []
	DM []
	DSSP []
	ENM -- DM [label={enm_dm}]
	DM -- DSSP [label={dm_dssp}]
	DSSP -- ENM [label={dssp_enm}]
}
"""

class Spectrus_exp_compare_DM_ENM_DMDSSP_options(Spectrus_Experiment_options_T):
    def __init__(self):
        super().__init__()
        self.parser.add_argument("--datasets", dest="dataset_names", help="Dataset name", choices = [i for i in c.Datasets.keys()], nargs = '*')

class Spectrus_exp_compare_DM_ENM_DMDSSP(Spectrus_Experiment_T):
    def __init__(self,options):
        super().__init__(options)
        if self.options.exp_path == None:
            self.options.exp_path = "compare_DM_ENM_DMDSSP"

    def setup_runs(self):
        self.runs = {}
        # for each dataset, we create 3 runs : ENM, DM and DM-dssp
        for dataset_name in self.options.dataset_names :
            self.runs[dataset_name] = {}
            self.runs[dataset_name]["ENM"] = Spectrus_run(
                exp_path = path.join(self.options.exp_path,dataset_name),
                dataset_name = dataset_name,
                mode = "ENM",
                ncov_max_dist = 10
            )
            self.runs[dataset_name]["DM"] = Spectrus_run(
                exp_path = path.join(self.options.exp_path,dataset_name),
                dataset_name = dataset_name,
                mode = "DM",
                ncov_max_dist = 10
            )
            self.runs[dataset_name]["DMDSSP"] = Spectrus_run(
                exp_path = path.join(self.options.exp_path,dataset_name),
                dataset_name = dataset_name,
                mode = "DM",
                use_dssp = True,
                ncov_max_dist = 10
            )
        # then, add the commands for all those runs
        for d in self.runs.values():
            for run in d.values():
                sys.exit(run.get_command())
                self.commands.append(run.get_command())

    def compute_stats(self):
        self.dists_df = pd.DataFrame(columns = ["enm_dm","dm_dssp","dssp_enm"], index = list(self.runs.keys()),dtype = float)
        self.best_k_df = pd.DataFrame(columns = ["enm","dm","dssp"], index = list(self.runs.keys()),dtype = int)

        for dataset_name,d in self.runs.items():
            enm_run = d["ENM"]
            dm_run = d["DM"]
            dm_dssp_run = d["DMDSSP"]

            self.dists_df["enm_dm"][dataset_name] = VoI(enm_run.get_best_clustering(),dm_run.get_best_clustering())
            self.dists_df["dm_dssp"][dataset_name] = VoI(dm_run.get_best_clustering(),dm_dssp_run.get_best_clustering())
            self.dists_df["dssp_enm"][dataset_name] = VoI(dm_dssp_run.get_best_clustering(),enm_run.get_best_clustering())

            self.best_k_df["enm"][dataset_name] = enm_run.get_best_k()
            self.best_k_df["dm"][dataset_name] = dm_run.get_best_k()
            self.best_k_df["dssp"][dataset_name] = dm_dssp_run.get_best_k()


    def write_output(self):
        self.report = Tex_report(self.options.exp_path)

        # we first save experiment-wide plots and file
        self.dists_df.to_csv(path.join(self.options.exp_path,"VoI.csv"))
        self.best_k_df.to_csv(path.join(self.options.exp_path,"best_k.csv"), float_format="%.0f")

        for dataset_name, d in self.runs.items():
            self.report.new_section(c.Datasets[dataset_name].get_full_name().replace("_","\_"))
            self.report.append_dataframe(self.best_k_df[self.best_k_df.index == dataset_name],caption = "Best K")
            self.report.append_dataframe(self.dists_df[self.dists_df.index == dataset_name],caption = "VoI between the different modes")

            # Generate dot file
            with open(path.join(self.options.exp_path,dataset_name,"VoI.dot"),"w") as dot_file:
                dot_file.write("graph G {")
                dot_file.write("	graph [layout=circo]")
                dot_file.write("	ENM []")
                dot_file.write("	DM []")
                dot_file.write("	DSSP []")
                dot_file.write("	ENM -- DM [label={:.3f}]".format(self.dists_df["enm_dm"][dataset_name]))
                dot_file.write("	DM -- DSSP [label={:.3f}]".format(self.dists_df["dm_dssp"][dataset_name]))
                dot_file.write("	DSSP -- ENM [label={:.3f}]".format(self.dists_df["dssp_enm"][dataset_name]))
                dot_file.write("}")
            os.system("dot -Tpdf " +path.join(self.options.exp_path,dataset_name,"VoI.dot") + " > " +path.join(self.options.exp_path,dataset_name,"VoI.pdf") )
            self.report.append_image(path.join(self.options.exp_path,dataset_name,"VoI.pdf"))

            # we then save run-wide plots
            image_paths = []
            image_desc = []
            for mode,run in d.items():
                run.save_quality_score_plot()
                image_paths.append(run.get_quality_score_plot_path())
                image_desc.append(mode)
                run.generate_vmd_script_best_k()

            self.report.append_image_row(image_paths, image_desc)

        self.report.finalize()

if __name__=="__main__":
    options = Spectrus_exp_compare_DM_ENM_DMDSSP_options().parse_args()

    spectrus_exp_compare_DM_ENM_DMDSSP = Spectrus_exp_compare_DM_ENM_DMDSSP(options)
    spectrus_exp_compare_DM_ENM_DMDSSP.run()
