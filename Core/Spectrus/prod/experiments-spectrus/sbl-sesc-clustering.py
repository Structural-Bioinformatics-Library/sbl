#! /usr/bin/python
import numpy as np

import sys
import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse
import sklearn.datasets
from SESC_BIC_analysis import BIC_analysis
from matplotlib import pyplot as plt

from SESC_clustering_spec import SESC_clustering_spec
from SESC_clustering import SESC_clustering
from SESC import SESC
from SESC_tex_report import SESC_tex_report

# Clustering
#i################################################################################
class Clustering_single(object):

    # choose the solver to be used throughout the simulation
    def __init__(self, options):
        self.options = options

        self.m_spec = SESC_clustering_spec(options)
        self.m_spec.set_repeat_index(options.repeat_index)
        self.cluster_plots_pca = []
        self.cluster_plots_bic = []
        self.gen_plots = []

    # todo: move into class Clustering
    def cluster_k(self, k):
        self.m_spec.set_k(k)
        sesc_clustering = SESC_clustering(self.m_spec.m_data, None, None, k, self.m_spec.m_opt_mode)
        sesc_clustering.fit()

        # Clustering: main statistics and clusters themselves
        dfname = self.m_spec.get_odfname_prefix() + ".txt"
        f = open(dfname, 'w')
        f.write(f"Number of points : {sesc_clustering.get_nb_points()} \n")
        f.write(f"Number of dimensions : {sesc_clustering.get_dim()} \n")
        f.write(f"Number of clusters : {k} \n")
        f.write(f"Mode : {self.m_spec.m_opt_mode} \n")
        f.write(f"Residual sum of squares : {sesc_clustering.RSS()} \n")
        f.write(f"Signature : {sesc_clustering.mixture_signature()} \n")
        f.write(f"BIC : {sesc_clustering.BIC()} \n")
        f.write("\n")

        # data reordered to account for clusters
        # for datapoint in sesc_clustering._self.m_spec.m_data:
        for datapoint in self.m_spec.m_data:
            for coordinate in datapoint:
                f.write(f"{coordinate} ")
            f.write("\n")

        # per cluster: plot BIC value as a function of the dimenion
        # NB: in SESC_BIC_analysis:  newdim testes start at 1. whence range(1,len(bic_list[i]))
        bic_list = BIC_analysis(sesc_clustering).BIC_analysis()
        for i in range(len(bic_list)):
            plt.plot([k for k in range(1,len(bic_list[i]) + 1)], bic_list[i])
            figname = self.m_spec.get_odfname_individual_cluster_BIC(i+1)
            self.cluster_plots_bic.append(figname)

            plt.title(f"BIC Analysis for cluster {i+1}")
            plt.xlabel("Dimension of cluster")
            plt.ylabel("Bayesian Information")
            plt.savefig(figname)
            plt.clf()

        # plot individual clusters, one per file
        for i in range(sesc_clustering.get_nb_clusters()):
            # display the cluster after performing a pca
            start, stop = sesc_clustering._get_interval(i)
            single_cluster = SESC_clustering(self.m_spec.m_data[start: stop], None, [sesc_clustering.get_cluster(i).get_dim()], None, sesc_clustering._mode, sesc_clustering._mu, sesc_clustering._eta)
            single_cluster.fit(force_model = True)
            figname = self.m_spec.get_odfname_individual_cluster_pca_plot(i+1)
            self.cluster_plots_pca.append(figname)

            single_cluster.plot_points_and_clusters(figname) # NB: 1 cluster in this clustering!


        # if the user wants to project using specific indices
        sesc_clustering.set_plot_indices(self.m_spec.m_plot_indices)

        # inspection of clusters: interactive, or picture dump
        if not self.options.interactive:
            #odfname_pca  = "%s-pca.png" % self.m_spec.get_odfname_prefix()
            #odfname_gen = "%s-cluster-geom.png" % self.m_spec.get_odfname_prefix()
            odfname_all = "%s-points-and-clusters.png" % self.m_spec.get_odfname_prefix()
            sesc_clustering.plot_points_and_clusters(odfname_all)
            #sesc_clustering.plot_old(odfname_gen)
            #self.gen_plots.append(odfname_pca)
            #self.gen_plots.append(odfname_gen)
            self.gen_plots.append(odfname_all)

        else:
            #sesc_clustering.plot_old()
            sesc_clustering.plot_points_and_clusters()



    # run with the proper num of iterations
    def run(self):
        report = SESC_tex_report(self.m_spec.get_odname(), self.m_spec.get_ofname_prefix(),
                                 self.options.tex_with_header)
        for k in self.options.k_values:
            self.cluster_k(k)

            report.process_tex_for_num_clusters_k(self.gen_plots, self.cluster_plots_pca, self.cluster_plots_bic, k)
            # reset for the next value of k
            self.cluster_plots_pca = []
            self.cluster_plots_bic = []
            self.gen_plots = []
        report.finalize()


# options for using from the command line
################################################################################
parser = argparse.ArgumentParser(description='My parser')
# input filename ifname
parser.add_argument("-f", "--fname", dest="ifname", help="Dataset in text format  or keyword from scikitlearn")

parser.add_argument("--odname", dest="odname", help="Output directory filename")
parser.add_argument("--ofname", dest="ofname", help="Output directory filename")

# k values in a list
parser.add_argument("-k", "--k-values", type=int, nargs='+', dest="k_values", help='an integer for the accumulator')
# modes robust and bfgs are supported for the optimization of the cluster parameters
parser.add_argument('-m', "--mode", dest="opt_mode", default="bfgs", help="Optimization mode: bfgs or robust")

parser.add_argument("--force-plot-indices", dest="force_plot_indices", action="store_true", default=False, help="Force the addition of plot indices")
parser.add_argument("-P", "--plot-indices", dest="plot_indices", type=int, nargs='+', help="Indices used to plot clusters in projection")

parser.add_argument('-p', "--plotting-dimension", dest="plotting_dimension", type=int, default=2, help="Dimension of the target space to see the colored clusters in projection if the input dimensoin is > 3")

parser.add_argument("-i", "--interactive",  dest="interactive",    action="store_true", default=False, help="Interactive inspection of clusters -- do file dump")

parser.add_argument("-d", "--dname", dest="odfname", help="Output directory name")

parser.add_argument("--repeat-index", dest="repeat_index", type=int, default=0, help="Repeat index")
parser.add_argument("--tex-no-header", dest="tex_with_header", default=True, action="store_false", help="Tex report with preamble or not")

options = parser.parse_args()
proj   = Clustering_single(options)
proj.run()
