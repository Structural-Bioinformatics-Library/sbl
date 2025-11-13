#! /usr/bin/python
import numpy as np

import sys
import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse
import glob

import  pandas as  pd
import sklearn.datasets
import math


import multiprocessing

from SBL.Cluster_analysis import *
from SBL.Params_cmdl_handler import *
from SBL.Params_cmdl_parser import *

def dec_str(a):
    return re.sub(r"\.", "dot", str(a))

def run_one_calculation(params):
    return SESC_model.analysis_sesc(params, params.get_params_interaction())

# Statistics collected for a cluster
#i################################################################################
class Cluster_analyzer:
    def __init__(self, options):
        self.m_options = options
        self.clusters_stats = []
        self.dico_ofpaths = None

    def plot_scatter(self, xx, yy, labels, xlabel, ylabel, title, ofname):
        plt.xlabel(xlabel); plt.ylabel(ylabel)
        plt.scatter(xx, yy)
        plt.title(title)
        for i, label in enumerate(labels):
            plt.text(xx[i], yy[i], label, fontsize=12, ha='right')
        plt.savefig(ofname)
        plt.clf()

    def tex_report(self, params_run):
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        texfname_main = "%s/report.tex" % params_run.get_odpath()

        # xfc texfname_fig = "%s/figures.tex" % self.m_options.iodpath
        texfname_fig = "%s/figures.tex" % params_run.get_odpath()
        fp = open(texfname_main, "w")
        fp.write( SBL_pytools_latex.latex_begin() )
        fp.write( SBL_pytools_latex.latex_input("figures.tex") )
        fp.write( SBL_pytools_latex.latex_end() )
        fp.close()
        cs_sorted = sorted(self.clusters_stats, key=lambda cs: cs.cid)   # sort by clusterid
        #if len(cs_sorted)>0:
        #    print("Sorted cluster ids are ", [c.cid for c in cs_sorted])

        texfname_incl = "%s/figures.tex" %  params_run.get_odpath()
        fp = open(texfname_incl, "w")

        # Table
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        fp.write(cs_sorted[0].tex_tabular_begin())
        for c in cs_sorted:
            fp.write(c.tex_string())
        fp.write(cs_sorted[0].tex_tabular_end())

        # Correlation plot: dtm_med vs sesc-r
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        xx = []; yy = []; zz = [];  # xx: DTM yy: SESC radius; zz: dist to projection median
        labels = []
        for c in cs_sorted:
            t = c.get_stats_SESC_R2()
            xx.append(c.get_stats_DTM().get_DTM_med()); yy.append(math.sqrt(c.get_stats_SESC_R2())); zz.append(c.get_stats_PM().get_projection_median_sum_dists())
            labels.append(c.cid)

        # plot DTM vs SESC
        (pea, pea_p) = scipy.stats.spearmanr(xx, yy)
        (spe, spe_p) = scipy.stats.spearmanr(xx, yy)
        title = "Pearson %.2f Spearman %.2f" % (pea,spe)
        if self.m_options.verbose_level:
            print(title)

        tmp = params_run.get_odpath()
        ofname = "%s/dtm-vs-sesc-radius-var%s-mu%s-eta%s.png" % \
            (params_run.get_odpath(), dec_str(self.m_options.pca_explained_var), dec_str(self.m_options.sesc_mu), dec_str(self.m_options.sesc_eta))

        self.plot_scatter(xx, yy, labels, "median DTM", "SESC radius", title, ofname)
        caption = "DTM-med x SESC-radius, eta=%.2f" % self.m_options.sesc_eta
        fp.write( SBL_pytools_latex.tex_figure(ofname, caption, self.m_options.inclfig) )

        # plot SESC vs dist to projected median
        (pea, pea_p) = scipy.stats.spearmanr(yy,zz)
        (spe, spe_p) = scipy.stats.spearmanr(yy,zz)
        title = "Pearson %.2f Spearman %.2f" % (pea,spe)
        ofname = "%s/dtm-vs-projection-median.png" % (params_run.get_odpath())
        self.plot_scatter(yy, zz, labels, "SESC radius", "Dist. to proj. median", title, ofname)
        caption = "SESC-radius vs , eta=%.2f" % self.m_options.sesc_eta
        fp.write( SBL_pytools_latex.tex_figure(ofname, caption, self.m_options.inclfig) )

        # 1 Fig per cluster
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        for c in cs_sorted:
            fp.write(c.tex_figure_cluster())

        # 1 Fig per cluster for eac principal angle plot
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        incl = r"\clearpage" + "\n" + r"\section*{Principal angles and hierarchical clustering}" + "\n"
        fp.write(incl)
        # todo: fix
        # for pa_plot in self.principal_angles_plots:
        #     tex = SBL_pytools_latex.tex_figure(fpath=pa_plot, caption=os.path.split(pa_plot)[1])
        #     fp.write(tex)

        # self.dico_ofpaths is set in Cluster_analysis.cluster_clusters(): >1 clusters needed
        if len(self.clusters_stats)>1:
            tex = SBL_pytools_latex.tex_figures_two(self.dico_ofpaths["ofpath_premetric"], self.dico_ofpaths["ofpath_grassmann"], "Clustering for the Grassmann premetric/distance", self.m_options.inclfig)
            fp.write(tex)

            tex = SBL_pytools_latex.tex_figures_two(self.dico_ofpaths["ofpath_haus_infty"], self.dico_ofpaths["ofpath_haus_Lp"], "Clustering for the Haussdorff affine infty/Lp distances", self.m_options.inclfig)
            fp.write(tex)

        # close tex file
        fp.close()

        msg = "\n=== Dumped final report %s for %d clusters" % (texfname_main, len(cs_sorted))
        print(msg)

    def prepare_params(self):
        ifpaths = []
        if len(self.m_options.ifpaths)>0:
            ifpaths = [f for f in self.m_options.ifpaths if os.path.exists(f)]
        elif self.m_options.idpath:
            ifpaths = glob.glob( ("%s/*.txt" % self.m_options.idpath) )

        params_run_list = []
        for fpath in ifpaths:
            params_int = Params_interaction(fpath, self.m_options.odpath, \
                                            self.m_options.verbose_level, self.m_options.view, self.m_options.log)
            params_run = Params_run_cluster_analysis(fpath, self.m_options.odpath, self.m_options.analysis)
            params_run.set_params_interaction(params_int)

            # PCA
            params_pca = Params_PCA(fpath, self.m_options.odpath)
            params_pca.set_params_PCA(self.m_options.nng_k, self.m_options.pca_explained_var)
            params_pca.set_params_interaction(params_int)

            params_run.set_params_PCA(params_pca)

            # DTM
            params_dtm = Params_DTM(fpath, self.m_options.odpath)
            params_dtm.set_params_DTM(self.m_options.nng_k, dtm_rel_threshold=0.5) # xfc: fix dtm_rel_threshold
            params_dtm.set_params_interaction(params_int)

            params_run.set_params_DTM(params_dtm)

            # SESC
            params_sesc = Params_run_SESC(fpath, self.m_options.odpath, scan_cells=False)
            params_sesc.set_params_SESC(self.m_options.sesc_mu, self.m_options.sesc_eta)
            #params_sesc.set_params_grid(self.m_options.grid_num_pts)# xfc: passed to Solver_approx_linspace ?
            params_sesc.set_params_interaction(params_int)
            params_run.set_params_SESC(params_sesc)

            # Projection median
            params_pm = Params_projection_median(fpath, self.m_options.odpath)
            params_pm.set_params_projection_median(self.m_options.pm_eps)
            params_pm.set_params_interaction(params_int)
            params_run.set_params_PM(params_pm)

            # SVM
            params_svm = Params_SVM(fpath, self.m_options.odpath)
            params_svm.set_params_SVM(C=1000)
            params_svm.set_params_interaction(params_int)
            params_run.set_params_SVM(params_svm)

            params_run_list.append(params_run)
        return params_run_list

    def run(self):

        params_run_list = self.prepare_params()
        if self.m_options.no_parallelism is False:
            pool = multiprocessing.Pool()  # Create a multiprocessing Pool
            # clusters_stats = pool.starmap(run_one_calculation, params_run_list) # an entry must be a tuple
            self.clusters_stats = pool.map(Cluster_analysis.stats_on_cluster, params_run_list)

            pool.close()  # Close the pool
            pool.join()  # Wait for all processes to finish
            print("Num results", len(self.clusters_stats))
        else:
            for p in params_run_list:
                print(p.get_odpath(), p.get_ifpath())
                self.clusters_stats.append( Cluster_analysis.stats_on_cluster(p) )

        # compile tex report
        if len(self.clusters_stats)>1:
            (self.principal_angle_plots, self.dico_ofpaths) = Cluster_analysis.cluster_clusters(self.clusters_stats, self.m_options.p_Lp, params_run_list[-1])

        self.tex_report(params_run_list[-1])


# options for using from the command line
################################################################################
# parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter)
# parser.add_argument("-f", "--ifpaths", dest="ifpaths", nargs='+', default=[], help="File path for the cluster to be analyzed -- matrix n x d format")
# parser.add_argument("--idpath", dest="idpath", default=".",  help="Input directory path")
# parser.add_argument("--odpath", dest="odpath", default=None, help="Output directory path --relative or absolute")
# parser.add_argument("--inclfig", dest="inclfig", default=None, help="Include figure prefix--e.g. fig")
# parser.add_argument("--view", dest="view", action="store_true", default=False, help="View plots")
# parser.add_argument("--verbose", dest="verbose_level", type=int, default=1, help="Verbose level")
# parser.add_argument("--log", dest="log", action="store_true", default=False, help="Log file")
# parser.add_argument("--no-par", dest="no_parallelism", action="store_true", default=False, help="Turn parallel calculation off")
base_parser = SBL_base_parser.get_base_parser()
parser = argparse.ArgumentParser(description="My specific parser", parents=[base_parser], formatter_class=argparse.ArgumentDefaultsHelpFormatter)

parser.add_argument("--ftag", dest="ftag", default=None, help="File tag to identify the files processed, e.g. MyCluster ")
parser.add_argument("--analysis", nargs='+', dest="analysis", default=["all"], help="Analysis: dtm pca sesc spli pm all")

parser.add_argument("-p", "--p-Lp", dest="p_Lp", type=int, default=2, help="Exponent for Lp norm in Hausdorff-affine distance")

parser.add_argument("-C", dest="SVM_C", type=float, default=1000, help="SVM: regularization parameter C")

parser.add_argument("--pca-nng-k", dest="nng_k", type=int, default=20, help="Number of nearest neighbors to perform a local analysis (PCA, DTM)")
parser.add_argument("--pca-exp-var", dest="pca_explained_var", type=float, default=0.9, help="PCA screeplots: fraction of the explained variance")

parser.add_argument("--sesc-mu",  dest="sesc_mu", type=float, default=0.3, help="SESC mu")
parser.add_argument("--sesc-eta", dest="sesc_eta", type=float, default=0.9, help="SESC eta--fraction of variance")
parser.add_argument("--sesc-bic", dest="sesc_bic", action="store_true", default=False, help="Run the BIC analysis on each cluster")

parser.add_argument("--grid-np", dest="grid_num_pts",  type=int, default=10,  help="Grid approx: num points along each axix")

parser.add_argument("--pm-eps",  dest="pm_eps", type=float, default=0.01, help="Projection median: epsilon")
parser.add_argument("--cid",  dest="cid_pattern", default=r"cid\d+", help=r"Cluster id pattern/regex used to identify cluster ids --cid\d+")

options = parser.parse_args()
proj   = Cluster_analyzer(options)
proj.run()
