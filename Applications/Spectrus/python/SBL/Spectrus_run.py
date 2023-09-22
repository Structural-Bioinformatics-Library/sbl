import numpy as np
import pandas as pd
from os import path
import os
import sys

import seaborn as sns
import matplotlib.pyplot as plt
import argparse
import pdb

# import constants as c

class Spectrus_options_map:
    def __init__(self):
        self.om = dict()
        self.om["exp_path"] = None
        # self.om["dataset_name"] = None
        self.om["dataset"] = None

        self.om["mode"] = None
        self.om["dist_threshold"] = None
        self.om["ncov_max_dist"] = None
        self.om["use_dssp"] = False
        self.om["use_jacobi_svd"] = False
        self.om["replication"]= None
        self.om["stiffness_const"] = None

    def set(self, key, val):
        self.om[key] = val

    def get(self, key):
        if key == "dataset_name":
            return self.om["dataset"].get_name()

        if not key in self.om.keys():
            sys.exit( ("Key " + key + " not in options map") )
        return self.om[key]

class Spectrus_run :
    # A spectrus run correspond to runnimg the spectrus executable once with a set of parameters
    # A run object is then used inside a Spectrus_experiment, which isn't much more than a set of runs.
    #
    # This class gather all input parameters, creates a unique folder name for the output of the run
    # and create the command line needed to start the run
    # In case multiple run with the same set of parameters must be done, the replication member must
    # be used to identify specific runs
    #
    # This class is also responsible for keeping track of the results paths and for parsing the results

# todo: use options map
# add param which is a Spectrus_dataset


    def dump(self):
        print(str(self.om.om))

    def __init__(self, options_map):
        self.om = options_map
        # self.exp_path = exp_path
        # self.dataset_name = dataset_name
        # self.mode = mode
        # self.ncov_max_dist = ncov_max_dist
        # self.use_dssp = use_dssp
        # self.use_jacobi_svd = use_jacobi_svd
        # self.stiffness_const = stiffness_const
        # self.replication = replication
        # self.dist_threshold = dist_threshold
        lines =  os.popen('which sbl-spectrus.exe').readlines()
        if len(lines)!=1:
            sys.exit("Pb in retrieving the executable sbl-spectrus.exe. Make sure it is in your PATH")
        self.spectrus_exe = lines[0].strip()

        # Create a directory name that can identify a unique run
        self.odir_info = ["results", self.om.get("dataset_name"), self.om.get("mode")]
        if self.om.get("use_dssp"):
            self.odir_info.append("DSSP")

        if self.om.get("use_jacobi_svd"):
            self.odir_info.append("JacobiSVD")

        if self.om.get("replication") != None:
            self.odir_info.append(str(replication))

        if self.om.get("stiffness_const") != None:
            self.odir_info.append(str(self.om.get("stiffness_const")["COV"])+"_"+str(self.om.get("stiffness_const")["HBOND"])+"_"+str(self.om.get("stiffness_const")["NCOV"]))

        self.odir_name = "_".join(self.odir_info)
        self.odir_path = path.join(self.om.get("exp_path"), self.odir_name)
        self.setup_odir_path()

        # Create the command line to run
        self.command = [self.spectrus_exe]
        self.command += ["--result_dir", self.odir_path]

        if self.om.get("dist_threshold") != None:
            self.command += ["-t", str(self.om.get("dist_threshold"))]

        if self.om.get("mode") == "MSA":
            self.command += ["--mode", "MSA"]
            self.command += ["--msa_file", self.om.get("dataset").get_msa_file_path()]
            self.command += ["--pdb_path_file", self.om.get("dataset").get_pdb_path_file_path()]
            if self.om.get("dataset").has_pdb_file_path_prefix():
                self.command += ["--pdb_path_file_prefix", self.om.get("dataset").get_pdb_file_path_prefix()]

        if self.om.get("mode") == "ENM" or self.om.get("mode") == "DM":
            self.command += ["--filename", self.om.get("dataset").get_pdb_file_path()]
            self.command += ["--load-chains", self.om.get("dataset").get_chain()]

            if self.om.get("use_dssp") :
                self.command += ["--dssp_file", self.om.get("dataset").get_dssp_file_path()]

            if self.om.get("ncov_max_dist") != None:
                self.command += ["--ncov_max_dist",str(self.om.get("ncov_max_dist"))]

            if self.om.get("stiffness_const") != None:
                self.command += ["--covalent_stiffness",     str(self.om.get("stiffness_const")["COV"])]
                self.command += ["--non_covalent_stiffness", str(self.om.get("stiffness_const")["NCOV"])]
                if self.om.get("use_dssp") :
                    self.command += ["--h_bond_stiffness", str(self.om.get("stiffness_const")["HBOND"])]

            if self.om.get("mode") == "ENM":
                self.command += ["--mode", "ENM"]
                if self.om.get("use_jacobi_svd"):
                    self.command += ["--use_Jacobi_SVD"]
            if self.om.get("mode") == "DM":
                self.command += ["--mode", "DM"]
        # sys.exit(self.command)

    # get dataset information
    def get_option(self, key):
        return self.om.get(key)

    def get_odir_name(self):
        return self.odir_name

    def get_odir_path(self):
        return self.odir_path

    def get_command(self):
        self.dump_command_line()
        return self.command

    def get_all_scores_df(self):
        return pd.read_csv(path.join(self.odir_path,"scores_repeats.csv"))

    def get_best_scores_df(self):
        return pd.read_csv(path.join(self.odir_path,"scores_best.csv"))

    def get_best_k(self):
        best_scores_df = self.get_best_scores_df()
        return best_scores_df["k"][best_scores_df["norm_ave_ratio_distances_NN1_NN2"].idxmax()]

    def get_clustering(self,k,suffix=None):
        clusters_vec = []
        if suffix == None:
            cluster_path = path.join(self.odir_path,"cluster_"+str(k)+".txt")
        else :
            cluster_path = path.join(self.odir_path,"cluster_"+str(k)+suffix+".txt")

        with open(cluster_path,"r") as fh:
            for line in fh.readlines():
                if line.strip() == "-":
                    clusters_vec.append(-1)
                else :
                    clusters_vec.append(int(line.strip()))
        return clusters_vec

    def get_best_clustering(self):
        best_k = self.get_best_k()
        return self.get_clustering(best_k)

    def get_best_clustering_first_pdb_file(self):
        best_k = self.get_best_k()
        with open(self.om.get("dataset").get_pdb_path_file_path(),"r") as fp :
            [pdb_path,chain] = fp.readline().split()
        pdb_id = path.basename(pdb_path).split(".")[0]
        return self.get_clustering(best_k,"_"+pdb_id+"_"+chain)

    def get_quality_scores_all(self):
        return pd.read_csv(path.join(self.odir_path,"scores_repeats.csv"))

    def get_quality_scores_best(self):
        return pd.read_csv(path.join(self.odir_path,"scores_best.csv"))

    def get_quality_score_plot_path(self):
        return self.quality_score_box_plot_path

    def save_quality_score_plot(self):
        df = self.get_quality_scores_all()
        df_best = df.loc[df.groupby("k")["norm_ave_ratio_distances_NN1_NN2"].idxmax()].sort_values("k")
        df["k"] = df["k"].astype(str)
        df_best["k"] = df_best["k"].astype(str)
        plt.clf()
        ax = sns.boxplot(
            data = df,
            x = "k",
            y = "norm_ave_ratio_distances_NN1_NN2",
            whis = 0
        )
        sns.lineplot(
            data = df_best,
            x = "k",
            y = "norm_ave_ratio_distances_NN1_NN2",
            ax = ax
        )
        self.quality_score_box_plot_path = path.join(self.odir_path,"quality_score_box_plot.pdf")
        ax.figure.savefig(self.quality_score_box_plot_path)
        return self.quality_score_box_plot_path

    def dump_command_line(self):
        with open(path.join(self.odir_path, "command.txt"),"w") as fp :
            fp.write(" ".join(self.command))

    def get_first_pdb_file_path(self):
        with open(self.om.get("dataset").get_pdb_path_file_path(),"r") as fp :
            pdb_path = fp.readline().split()[0].strip()
        if self.om.get("dataset").has_pdb_file_path_prefix():
            pdb_path = path.join(self.om.get("dataset").get_pdb_file_path_prefix(),pdb_path)
        return pdb_path

    def generate_vmd_script_best_k(self) :
        resids = []
        if self.om.get("mode") == "MSA":
            pdb_path = self.get_first_pdb_file_path()
        else :
            pdb_path = self.om.get("dataset").get_pdb_file_path()
        with open(pdb_path ,"r") as pf:
            for line in pf:
                if line.startswith("ATOM") and line[13:15]=="CA" and line[21] == self.om.get("dataset").get_chain():
                    resid = line[22:26].strip()
                    if resid in resids:
                        print("WARNING: double CA", resid, file=sys.stderr)
                        continue
                    resids.append(resid)

        if self.om.get("mode") == "MSA":
            clusters = self.get_best_clustering_first_pdb_file()
        else :
            clusters = self.get_best_clustering()


        # make sure each resid has its cluster index
        if len(resids) != len(clusters):
            print("ERROR", len(resids), len(clusters), file=sys.stderr)

        # groups all resids of the same cluster
        cl_rid = {}
        for i in range(len(resids)):
            if clusters[i] not in cl_rid:
                cl_rid[clusters[i]] = set()
            cl_rid[clusters[i]].add(resids[i])

        # dump selection
        with open(path.join(self.odir_path, path.basename(self.om.get("dataset").get_pdb_file_path()).split(".")[0] + ".vmd"),"w") as fp :
            fp.write( "mol new {0}\n".format(path.abspath(self.om.get("dataset").get_pdb_file_path())) )
            fp.write( "mol delrep 0 0\n")
            for cl in cl_rid:
                fp.write("mol representation NewCartoon 0.300000 12.000000 12.000000\n")
                fp.write("mol color ColorID {0}\n".format(cl))
                fp.write("mol selection {{chain {0} and resid {1}}}\n".format(self.om.get("dataset").get_chain(), " ".join(sorted(list(cl_rid[cl])))))
                fp.write("mol material Opaque\n")
                fp.write("mol addrep top\n")

    def setup_odir_path(self):
        if not path.isdir(self.odir_path):
            os.makedirs(self.odir_path)
