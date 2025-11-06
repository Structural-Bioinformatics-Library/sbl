import numpy as np
import pandas as pd
from os import path
import os
import sys
import re

import seaborn as sns
import matplotlib.pyplot as plt
import argparse
import pdb

from SBL import SBL_pytools

from SBL.Spectraldom_dataset import Spectraldom_dataset

# import constants as c


class Spectraldom_run :
    # A spectrus run correspond to runnimg the spectrus executable once with a set of parameters
    # A run object is then used inside a Spectraldom_experiment, which isn't much more than a set of runs.
    #
    # This class gather all input parameters, creates a unique folder name for the output of the run
    # and create the command line needed to start the run
    # In case multiple run with the same set of parameters must be done, the replication member must
    # be used to identify specific runs
    #
    # This class is also responsible for keeping track of the results paths and for parsing the results

# todo: use options map
# add param which is a Spectraldom_dataset


    def dump(self):
        print(str(self.om))

    # om: options map with keys provided by the options parser
    def __init__(self, om):
        self.options = om

        # Specific name for the dataset processed
        spec_name = ""
        if self.options["msa_fpath"] != None:
            if os.path.exists(self.options["msa_fpath"]):
                entry = self.options["msa_fpath"]
                self.options["mode"] = "MSA"
            else:
                sys.exit( (self.options["msa_fpath"] + " does not exist") )
        elif self.options["pdb_fpath"] != None:
            if os.path.exists(self.options["pdb_fpath"]):
                entry = self.options["pdb_fpath"]
                if self.options["mode"] != "DM" and self.options["mode"] != "ENM":
                    sys.exit("Expecting DM or ENM mode here")
            else:
                sys.exit( (self.options["pdb_fpath"] + " does not exist") )
        # ff = os.path.basename(entry)
        spec_name = os.path.basename(os.path.basename(entry)) # /a/b/toto.txt : b
        spec_name = re.sub(r"\.\w{3}$", "", spec_name)

        # Dataset DS
        ds =   Spectraldom_dataset(
            short_name = spec_name,
            long_name = spec_name,
            pdb_fpath = self.options["pdb_fpath"],
            chain = self.options["chain"],
            msa_fpath = self.options["msa_fpath"],
            structures_fpath = self.options["structures_fpath"],
            dssp_fpath = "" # self.options["dssp_fpath"]
        )
        # to manipulate via options! todo: move as self.m_ds
        self.options["dataset"] = ds

        lines =  os.popen('which sbl-spectraldom.exe').readlines()
        if len(lines)!=1:
            sys.exit("Problem in retrieving the executable sbl-spectraldom.exe. Make sure it is in your PATH")
        self.spectrus_exe = lines[0].strip()

        # Command and info to create the output directory
        # These are fleshed when inspecting the individual options
        self.command = [self.spectrus_exe]
        self.odir_info = [self.options["dataset"].get_short_name(), self.options["mode"]]

        # Num clusters
        if self.options["kmin"] != None:
            self.command += ["--kmin", str(self.options["kmin"])]
        if self.options["kmax"] != None:
            self.command += ["--kmax", str(self.options["kmax"])]

        # Distance thresholds for similarities
        if self.options["dmax_contacts"] != None:
            self.command += ["--dmax-contacts", str(self.options["dmax_contacts"])]
        #if self.options["sim_max_dist"] != None:
        #    self.command += ["--sim-max-dist", str(self.options["sim_max_dist"])]

        # Single structure mode
        if self.options["mode"] == "ENM" or self.options["mode"] == "DM":
            self.command += ["--mode", self.options["mode"]]
            self.command += ["--filename", self.options["dataset"].get_pdb_fpath()]
            self.command += ["--load-chains", self.options["dataset"].get_chain()]

        # Stiffness mode
        if self.options["mode"] == "DM":
            # Values of stiffnesses: COV, NCOV, HBONDs
            if self.options["stiffness_cov"] != None:
                self.command += ["--stiffness-cov",  str(self.options["stiffness_cov"])]
                self.odir_info.append( ("COV%.2f" % self.options["stiffness_cov"]) )
            if self.options["stiffness_ncov"] != None:
                self.command += ["--stiffness-ncov",  str(self.options["stiffness_ncov"])]
                self.odir_info.append( ("NCOV%.2f" % self.options["stiffness_ncov"]) )

            if "dzero" in self.options and self.options["dzero"] != None:
                self.command += ["--dzero",  str(self.options["dzero"])]
                self.odir_info.append( ("dzero%.2f" % self.options["dzero"]) )

            # FIXED: Determine stiffness mode based on hbonds usage
            stiffness_mode = None
            
            # Check if hbonds are used
            if self.options["dssp_fpath"] or self.options["sse"]:
                self.odir_info.append("SSE")
                stiffness_mode = "sum"  # Force sum mode when using hbonds
                self.command += ["--stiffness-hbond",  str(self.options["stiffness_hbond"])]
                self.odir_info.append( ("HB%.2f" % self.options["stiffness_hbond"]) )

                if self.options["sse"]:
                    self.command += ["--sse"]
                if self.options["dssp_fpath"]:
                    self.command += ["--dssp-fpath", self.options["dssp_fpath"]]
            else:
                # Use user-specified stiffness mode or default
                if self.options["stiffness_mode"] != None and self.options["stiffness_mode"] != "max":
                    stiffness_mode = self.options["stiffness_mode"]
            
            # Add stiffness mode only once
            if stiffness_mode != None:
                self.command += ["--stiffness-mode", stiffness_mode]

        # MSA
        msa_fpath = self.options["dataset"].get_msa_fpath()
        if self.options["msa_fpath"] != None and os.path.exists(self.options["msa_fpath"]):
            self.options["mode"] =  "MSA"
        if self.options["mode"] == "MSA":
            self.command += ["--mode", "MSA"]
            self.command += ["--msa-fpath", self.options["dataset"].get_msa_fpath()]
            self.command += ["--structures-fpath", self.options["dataset"].get_structures_fpath()]


        if self.options["output_dir"]:
            self.odir_path = self.options["output_dir"]
        else:
            self.odir_name = "_".join(self.odir_info)
            self.odir_path = self.odir_name

        self.command += ["--output-dir", self.odir_path]
        self.create_odir_path()

        # if self.options["use-jacobi-svd"]:
        #         self.command += ["--use-jacobi-svd"]
        # Create the command line to run
        # sys.exit(self.command)

        print(self.command)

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
        # (suffix, odir)
        #ff = SBL_pytools::find_file_in_output_directory(suffix, self.odir_path)
        sys.exit()
        return pd.read_csv(path.join(self.odir_path,"scores-repeats.csv"))

    def get_best_k(self):
        best_scores_df = pd.read_csv(path.join(self.odir_path,"scores-best.csv"))
        # remove inf values which may be present if clustering failed
        best_scores_df.replace([np.inf, -np.inf], np.nan, inplace=True)
        best_scores_df.dropna(inplace=True)

        # was to select the best score: idxmax() returns the index of occurence of first max
        best_k = best_scores_df["k"] [best_scores_df["norm_ave_ratio_distances_NN1_NN2"].idxmax()]

        pairs_index_value = []
        values = best_scores_df["norm_ave_ratio_distances_NN1_NN2"].values.tolist()
        # first value is often of interest
        if values[0]>values[1]:
            pairs_index_value.append( (0, values[0]) )
        # remaining points:
        for i in range(1, len(values)-1):
            if values[i]>values[i-1] and values[i]>values[i+1]:
                pairs_index_value.append( (i, values[i]) )
        # maxima = [ best_scores_df["k"][i] for i in indices]
        # sort the indices by decreasing associated score
        res = sorted(pairs_index_value, key=lambda x: x[1], reverse=True)
        # recover the k values of the indices
        return [best_scores_df["k"][i[0]] for i in res]


    # In case of MSA mode: 1 cluster per structure
    def get_clusterings_for_k_values(self, k_values):
        fnames = []
        for k in k_values:
            cmd = "ls %s/spectraldom-clustering*-k%s.txt" % (self.odir_path, k)
            lines = os.popen(cmd).readlines()
            if len(lines)!=1 and len(lines) != 2:
                print(lines)
                #sys.exit("Expecting a single cluster file\n")
            fnames.append(lines[0].rstrip())
        return fnames

    def get_quality_scores_all(self):
        return pd.read_csv(path.join(self.odir_path,"scores-repeats.csv"))

    def get_quality_scores_best(self):
        return pd.read_csv(path.join(self.odir_path,"scores-best.csv"))

    def get_quality_score_plot_path(self):
        return self.quality_score_box_plot_path

    def save_quality_score_plot(self, k_shading=None):
        df = self.get_quality_scores_all()
        df_best = df.loc[df.groupby("k")["norm_ave_ratio_distances_NN1_NN2"].idxmax()].sort_values("k")
        df_best_allowed = df_best[df_best["k"]<=k_shading] 
        df["k"] = df["k"].astype(str)
        df_best["k"] = df_best["k"].astype(str)
        df_best_allowed["k"] = df_best_allowed["k"].astype(str)
        plt.clf()
        ax = sns.boxplot(
            data = df,
            x = "k",
            y = "norm_ave_ratio_distances_NN1_NN2",
            whis = 0,
            hue = "k"
#            hue = "norm_ave_ratio_distances_NN1_NN2",
#            palette = "Blues"
        )
        sns.lineplot(
            data = df_best,
            x = "k",
            y = "norm_ave_ratio_distances_NN1_NN2",
            ax = ax
#            hue = "norm_ave_ratio_distances_NN1_NN2",
#            palette = "Blues"
        )
        if k_shading is not None:
            ax.axvspan(k_shading-self.options["kmin"], self.options["kmax"]-self.options["kmin"], color='grey', alpha=0.5, lw=0)

        tmp = [x for x in self.odir_path.split('/') if x][-1]
        print("ODIR", self.odir_path)
        self.quality_score_box_plot_path = path.join(self.odir_path, f"{tmp}-quality-score-plot.pdf")
        ax.figure.savefig(self.quality_score_box_plot_path)
       
        quality_score_box_plot_text_path = path.join(self.odir_path, f"{tmp}-quality-score-plot.txt")
        with open(quality_score_box_plot_text_path, "w") as f:
            f.write(df_best_allowed.to_string(index=False))

        return self.quality_score_box_plot_path

    def dump_command_line(self):
        cmd = " ".join(self.command)
        with open(path.join(self.odir_path, "command.txt"),"w") as fp :
            fp.write(cmd)
        return cmd



    def get_resids(self):
        resids = []
        if self.options["mode"] == "MSA":
            (pdb_path, chain) = self.options["dataset"].get_first_pair_pdbfpath_chain()
        else :
            pdb_path = self.options["dataset"].get_pdb_fpath()
            chain = self.options["dataset"].get_chain()

        with open(pdb_path ,"r") as pf:
            for line in pf:
                if line.startswith("ATOM") and line[13:15]=="CA" and line[21] == chain:
                    resid = line[22:26].strip()
                    if resid in resids:
                        print("WARNING: double CA", resid, file=sys.stderr)
                        continue
                    resids.append(resid)

        return resids


    def generate_vmd_script_best_k(self):
        resids = self.get_resids()

        if self.options["mode"] == "MSA":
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
        with open(path.join(self.odir_path, path.basename(self.options["dataset"].get_pdb_fpath()).split(".")[0] + ".vmd"),"w") as fp :
            fp.write( "mol new {0}\n".format(path.abspath(self.options["dataset"].get_pdb_fpath())) )
            fp.write( "mol delrep 0 0\n")
            for cl in cl_rid:
                fp.write("mol representation NewCartoon 0.300000 12.000000 12.000000\n")
                fp.write("mol color ColorID {0}\n".format(cl))
                fp.write("mol selection {{chain {0} and resid {1}}}\n".format(self.options["dataset"].get_chain(), " ".join(sorted(list(cl_rid[cl])))))
                fp.write("mol material Opaque\n")
                fp.write("mol addrep top\n")

    def create_odir_path(self):
        if not path.isdir(self.odir_path):
            os.makedirs(self.odir_path)
