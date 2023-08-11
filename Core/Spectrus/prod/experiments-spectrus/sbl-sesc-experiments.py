#! /usr/bin/python
import numpy as np


import sys
import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse
import math

import matplotlib.pyplot as plt

from SESC_clustering import SESC_clustering
from SESC_clustering_spec import SESC_clustering_spec
from SESC import SESC
from SESC_tex_report import SESC_tex_report


class One_run_stats:
    #Number of points and dimension : 100 4
    #Number of clusters : 2
    #Mode : bfgs
    #Residual sum of squares : 16.647907872276466
    #Signature : [(3, 74, 9.162048557622342), (4, 76, 7.4858593146541255)]
    def __init__(self, ofile):
        self.num_points = 0
        self.dim = 0
        self.num_clusters = 0
        self.optim_mode = ""
        self.rss = 0.
        self.cluster_signatures = []
        self.bic = 0

        self.rss_in_bic = -1 # sum n_i log RSS_i/n_i
        self.parse(ofile)

    # returns the list of cluster signatures
    def get_cluster_signatures(self):
        return self.cluster_signatures

    def print(self):
        print("One run results:", self.num_points, self.dim,
              self.num_clusters, self.optim_mode, self.rss, self.cluster_signatures)

    def parse(self, ofile):
        re_np = re.compile("Number of points : (\d+)")
        re_nd = re.compile("Number of dimensions : (\d+)")
        re_numc = re.compile("Number of clusters : (\d+)")
        re_mode = re.compile("Mode : (\w+)")
        re_rss = re.compile("Residual sum of squares : ([0-9]*\.?[0-9]+)")
        re_sig = re.compile("\w+, \w+, [0-9]*\.?[0-9]+")
        re_bic = re.compile("BIC : (-?[0-9]*\.?[0-9]+)")

        lines = open(ofile).readlines()
        for line in lines:
            line = line.rstrip()

            rem_np = re_np.search(line)
            if rem_np:
                self.num_points = int(rem_np.group(1))

            rem_nd  = re_nd.search(line)
            if rem_nd:
                self.dim =  int(rem_nd.group(1))

            rem_numc = re_numc.search(line)
            if rem_numc:
                self.num_clusters = int(rem_numc.group(1))

            rem_mode = re_mode.search(line)
            if rem_mode:
                self.optim_mode = rem_mode.group(1)

            rem_rss = re_rss.search(line)
            if rem_rss:
                self.rss = float(rem_rss.group(1))

            # Signature : [(4, 39, 2.38427715201422), ...]
            # Triple for each cluster: dim_i, n_i, RSS_i
            if re.search("Signature", line):
                sigs = re.findall(re_sig, line)
                for sig in sigs:
                    triple = re.split(",", sig)
                    self.cluster_signatures.append( triple )
                    n_i = int(triple[1]); rss_i = float(triple[2])
                    self.rss_in_bic += n_i*math.log10(rss_i/n_i)

            rem_bic = re_bic.search(line)
            if rem_bic:
                self.bic = float(rem_bic.group(1))




class Clustering_experiments(object):

    # choose the solver to be used throughout the simulation
    def __init__(self, options):
        self.options = options

    # collect a list of all results
    # dump results into self.options.odir
    def stats(self, odir_stats):
        cmd = "ls %s/*repeat*.txt" % odir_stats

        ofiles = os.popen(cmd).readlines()

        rss_all = []
        bic_all = []
        cluster_signatures_all = []
        num_points = 0

        for ofile in ofiles:
            res = One_run_stats(ofile.rstrip())
            num_points = res.num_points
            # print(f"num_points : {num_points}")
            # res.print()
            rss_all.append(res.rss)
            bic_all.append(res.bic)
            cluster_signatures_all.append( res.get_cluster_signatures() )
        # print(f"bic_all = {bic_all}")

        # sig is a list of signatures
        plt.hist(rss_all)
        plt.xlabel("RSS")
        plt.ylabel("Frequency")
        plt.title(f"Histogram for RSS Values \n over {self.options.num_repeats} repetitions for k = {self.options.k_values} each")
        dfname_rss = "%s/rss_distribution.png" % odir_stats
        plt.savefig(dfname_rss)
        plt.clf()
        print("display " + dfname_rss)


        # count number of signature over the r runs
        model_to_rss = {}

        for signature in cluster_signatures_all:
            model = []
            rss = 0
            for i in signature:
                model.append(int(i[0]))
                rss += float(i[2])
            model.sort()
            model = tuple(model)
            if not model in model_to_rss.keys():
                model_to_rss[model] = []
            model_to_rss[model].append(rss)

        rss_list = []
        x_list = []
        for mo in model_to_rss.keys():
            rss_list.append(model_to_rss[mo])
            # x_list.append(i)
            m = {}
            for i in mo:
                if not i in m.keys():
                    m[i] = 0
                m[i] += 1
            l = []
            for i in m.keys():
                l.append((i,m[i]))
            x_list.append(l)

        # 1. boxplot for RSS
        plt.boxplot(rss_list)
        plt.xticks(fontsize=10)
        plt.xticks([i for i in range(1,len(rss_list)+1)], x_list, rotation='vertical')
        plt.xlabel("Model (Dimension : No. of Clusters)")
        plt.ylabel("RSS Values")
        plt.title(f"Boxplot for relation between model and RSS \n over {self.options.num_repeats} repetitions for k = {self.options.k_values} each")
        dfname_boxplot =  "%s/rss_boxplot.png" %  odir_stats
        # https://stackoverflow.com/questions/6774086/how-to-adjust-padding-with-cutoff-or-overlapping-labels
        plt.tight_layout()
        plt.savefig(dfname_boxplot)
        plt.clf()
        print("display " + dfname_boxplot)


        # 2. boxplot BIC
        model_to_bic = {}
        for j in range (len(cluster_signatures_all)):
            signature = cluster_signatures_all[j]
            model = []
            for i in signature:
                model.append(int(i[0]))
            model.sort()
            model = tuple(model)
            bic = bic_all[j]
            if not model in model_to_bic.keys():
                model_to_bic[model] = []
            model_to_bic[model].append(bic)

        bic_list = []
        x_list = []
        for mo in model_to_bic.keys():
            bic_list.append(model_to_bic[mo])
            # x_list.append(i)
            m = {}
            for i in mo:
                if not i in m.keys():
                    m[i] = 0
                m[i] += 1
            l = []
            for i in m.keys():
                l.append((i,m[i]))
            x_list.append(l)

        plt.boxplot(bic_list)
        plt.xticks(fontsize=10)
        plt.xticks([i for i in range(1,len(bic_list)+1)], x_list, rotation='vertical')
        plt.xlabel("Model (Dimension : No. of Clusters)")
        plt.ylabel("BIC Values")
        plt.title(f"Boxplot for relation between model and BIC \n over {self.options.num_repeats} repetitions for k = {self.options.k_values} each")
        dfname_boxplot =  "%s/bic_boxplot.png" %  odir_stats
        # https://stackoverflow.com/questions/6774086/how-to-adjust-padding-with-cutoff-or-overlapping-labels
        plt.tight_layout()

        plt.savefig(dfname_boxplot)
        print("display " + dfname_boxplot)
        plt.clf()




        # 3. combined plot
        model_to_bic = {}
        for j in range (len(cluster_signatures_all)):
            signature = cluster_signatures_all[j]
            model = []
            for i in signature:
                model.append(int(i[0]))
            model.sort()
            model = tuple(model)
            bic = bic_all[j]
            if not model in model_to_bic.keys():
                model_to_bic[model] = []
            model_to_bic[model].append(bic)
        bic_list = []
        x_list = []
        for mo in model_to_bic.keys():
            bic_list.append(model_to_bic[mo])
            # x_list.append(i)
            m = {}
            for i in mo:
                if not i in m.keys():
                    m[i] = 0
                m[i] += 1
            l = []
            for i in m.keys():
                l.append((i,m[i]))
            x_list.append(l)
        plt.boxplot(bic_list)

        model_to_contrib = {}
        for signature in cluster_signatures_all:
            model = []
            rss = 0
            contrib = 0
            for i in signature:
                model.append(int(i[0]))
                rss += float(i[2])
                contrib += float(i[1]) * math.log(float(i[2]) / float(i[1])) # contribution to bic due to rss of one cluster
            model.sort()
            model = tuple(model)
            if not model in model_to_contrib.keys():
                model_to_contrib[model] = []
            model_to_contrib[model].append(contrib) # total contribution to bic due to rss
        contrib_list = []
        x_list = []
        for mo in model_to_contrib.keys():
            contrib_list.append(model_to_contrib[mo])
            # x_list.append(i)
            m = {}
            for i in mo:
                if not i in m.keys():
                    m[i] = 0
                m[i] += 1
            l = []
            for i in m.keys():
                l.append((i,m[i]))
            x_list.append(l)
        plt.boxplot(contrib_list)
        # todo xfc: change the color of the two different kinds of boxes in the plot
        plt.xticks(fontsize=10)
        plt.xticks([i for i in range(1,len(contrib_list)+1)], x_list, rotation='vertical')
        plt.xlabel("Model (Dimension : No. of Clusters)")
        plt.ylabel("BIC / Contribution from RSS")
        plt.title(f"Boxplot for relation between model and BIC \n and the contribution to BIC from RSS \n over {self.options.num_repeats} repetitions for k = {self.options.k_values} each")
        dfname_boxplot =  "%s/boxplot_combined.png" %  odir_stats
        # https://stackoverflow.com/questions/6774086/how-to-adjust-padding-with-cutoff-or-overlapping-labels
        plt.tight_layout()
        plt.savefig(dfname_boxplot)
        plt.clf()
        print("display " + dfname_boxplot)


    def run_execute(self):
        # prepare commands to be executed
        commands = []
        odirs = set()
        # todo: set ifname
        for ifname in self.options.ifnames:
            spec = SESC_clustering_spec(self.options)
            spec.set_dataset(ifname)

            for k in self.options.k_values:
                spec.set_k(k)

                for r in range(0, self.options.num_repeats):
                    spec.set_repeat_index(r)
                    run = ["./sbl-sesc-clustering.py", "-f",  ifname, "-k", str(k), "--odname", spec.get_odname(), "--ofname", spec.get_ofname_prefix(), "--repeat-index", str(r), "--tex-no-header"]
                    odirs.add(spec.get_odname())
                    if self.options.force_plot_indices:
                        run.append("--force-plot-indices")

                    commands.append(run)

        print(commands)
        print(odirs)

        # run them in parallel
        processes = set(); n = 0
        for run in commands:
            if self.options.run_mode == "dry" or self.options.run_mode == "shell" :
                print("About to execute ",run)
                continue

            elif self.options.run_mode == "par":
                print("running process " + str(n)); n+=1
                # execute in parallel using self.options.max_processes processes

                processes.add(subprocess.Popen(run))
                if len(processes) >= self.options.max_processes:
                    # in theory:wait for the completion of a child process
                    os.wait()
                    # A <- A\B
                    # poll() returns None if the process has not completed
                    # that is, remove from the set processes those which terminated
                    processes.difference_update([p for p in processes if p.poll()is not None])
        # wait for the remaining processes to terminate
        exit_codes = [p.wait() for p in processes]

        # individual boxplots
        for odir in odirs:
            report = SESC_tex_report(odir, "global")
            report.include_4_boxplots_for_repeats()
            report.include_pca_and_cluster_geom_plots_for_repeats()
            report.include_per_repeat_reports(odir)
            report.finalize()

            self.stats(odir)

    def run(self):
        if self.options.moves:
            cmd = "zip send.zip -r %s" % re.sub("[',\[\]]", "", str(self.options.moves))
            os.system(cmd)
            cmd = "rcp send.zip queyras23:/tmp"
            os.system(cmd)

        elif self.options.odir_stats:
            for odir in self.options.odir_stats:
                self.stats(odir)
        else:
            self.run_execute()

# options for using from the command line
################################################################################
parser = argparse.ArgumentParser(description='My parser')
# input filename ifname
parser.add_argument("--ifname", dest="ifname", help="Dataset or scikit-learn  keyword")
parser.add_argument("-f", "--fnames", dest="ifnames", nargs='+', help="Datasets or scikit-learn  keywords")
parser.add_argument("-k", "--k-values", type=int, nargs='+', dest="k_values", help='an integer for the accumulator')
parser.add_argument("--opt-mode", dest="opt_mode", default="bfgs", help="Optim mode: bfgs or robust")
parser.add_argument("--run-mode", dest="run_mode", default="par", help="Run  mode: par (parallel:default) shell dry stats")

parser.add_argument("--processes", dest="max_processes", type=int, default=2, help="Max num of processes run in parallel")

# repeats: run the algorithm multiple times
parser.add_argument('-r', "--repeats", dest="num_repeats", type=int,  default=1, help="Number of iterations")

parser.add_argument("--force-plot-indices", dest="force_plot_indices", action="store_true", default=False, help="Force the addition of plot indices")
parser.add_argument("-P", "--plot-indices", dest="plot_indices", nargs='+', help="Indices used to plot clusters in projection")
parser.add_argument('-p', "--plotting-dimension", dest="plotting_dimension", type=int, default=2, help="Dimension of the target space to see the colored clusters in projection if the input dimensoin is > 3")

parser.add_argument("--stats", dest="odir_stats", nargs='+', help="Statistics from output files in odir")

parser.add_argument("--moves", dest="moves", nargs='+', help="Directories to zip and move")

options = parser.parse_args()
proj   = Clustering_experiments(options)
proj.run()
