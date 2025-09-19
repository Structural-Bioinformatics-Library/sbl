#! /usr/bin/python
import numpy as np

import sys
import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse

import  pandas as  pd
import sklearn.datasets
import math


import multiprocessing

from SBL import Cluster_analysis
from Cluster_analysis  import *

def dec_str(a):
    return re.sub(r"\.", "dot", str(a))

# Statistics collected for a cluster
#i################################################################################
class Cluster_analyzer:
    def __init__(self, options):
        self.options = options
        self.clusters_stats = []
        self.principal_angles_plots = None

        self.dico_ofpaths = None

        self.odname = None

    def plot_scatter(self, xx, yy, labels, xlabel, ylabel, title, ofname):
        plt.xlabel(xlabel); plt.ylabel(ylabel)
        plt.scatter(xx, yy)
        plt.title(title)
        for i, label in enumerate(labels):
            plt.text(xx[i], yy[i], label, fontsize=12, ha='right')
        plt.savefig(ofname)
        plt.clf()

    def tex_report(self):
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        texfname_main = "%s/report.tex" % self.odname

        texfname_fig = "%s/figures.tex" % self.odname
        fp = open(texfname_main, "w")
        fp.write( SBL_pytools_latex.latex_begin() )
        fp.write( SBL_pytools_latex.latex_input("figures.tex") )
        fp.write( SBL_pytools_latex.latex_end() )
        fp.close()

        cs_sorted = sorted(self.clusters_stats, key=lambda cs: cs.cid)   # sort by clusterid
        #if len(cs_sorted)>0:
        #    print("Sorted cluster ids are ", [c.cid for c in cs_sorted])

        texfname_incl = "%s/figures.tex" % self.odname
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
            xx.append(c.dtm_med); yy.append(math.sqrt(c.sesc_r2)); zz.append(c.projection_median_sum_dists)
            labels.append(c.cid)

        # plot DTM vs SESC
        (pea, pea_p) = scipy.stats.spearmanr(xx, yy)
        (spe, spe_p) = scipy.stats.spearmanr(xx, yy)
        title = "Pearson %.2f Spearman %.2f" % (pea,spe)
        if self.options.verbose_level:
            print(title)

        ofname = "%s/dtm-vs-sesc-radius-var%s-mu%s-eta%s.png" % \
            (self.odname, dec_str(self.options.pca_explained_var), dec_str(self.options.sesc_mu), dec_str(self.options.sesc_eta))

        self.plot_scatter(xx, yy, labels, "median DTM", "SESC radius", title, ofname)
        caption = "DTM-med x SESC-radius, eta=%.2f" % self.options.sesc_eta
        fp.write( SBL_pytools_latex.tex_figure(ofname, caption, remove_dpath=True) )

        # plot SESC vs dist to projected median
        (pea, pea_p) = scipy.stats.spearmanr(yy,zz)
        (spe, spe_p) = scipy.stats.spearmanr(yy,zz)
        title = "Pearson %.2f Spearman %.2f" % (pea,spe)
        ofname = "%s/dtm-vs-projection-median.png" % (self.odname)
        self.plot_scatter(yy, zz, labels, "SESC radius", "Dist. to proj. median", title, ofname)
        caption = "SESC-radius vs , eta=%.2f" % self.options.sesc_eta
        fp.write( SBL_pytools_latex.tex_figure(ofname, caption, remove_dpath = True) )

        # 1 Fig per cluster
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        for c in cs_sorted:
            fp.write(c.tex_figure_cluster())

        # 1 Fig per cluster for eac principal angle plot
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        incl = "\\clearpage\n\\section*{Principal angles and hierarchical clustering}\n"
        fp.write(incl)
        # for pa_plot in self.principal_angles_plots:
        #     tex = SBL_pytools_latex.tex_figure(fpath=pa_plot, caption=os.path.split(pa_plot)[1])
        #     fp.write(tex)

        # self.dico_ofpaths is set in Cluster_analysis.cluster_clusters(): >1 clusters needed
        if len(self.clusters_stats)>1:
            tex = SBL_pytools_latex.tex_figures_two(self.dico_ofpaths["ofpath_premetric"], self.dico_ofpaths["ofpath_grassmann"], "Clustering for the Grassmann premetric/distance", remove_dpath=True)
            fp.write(tex)

            tex = SBL_pytools_latex.tex_figures_two(self.dico_ofpaths["ofpath_haus_infty"], self.dico_ofpaths["ofpath_haus_Lp"], "Clustering for the Haussdorff affine infty/Lp distances", remove_dpath=True)
            fp.write(tex)

        # close tex file
        fp.close()

        msg = "\n=== Dumped final report %s for %d clusters" % (texfname_main, len(cs_sorted))
        print(msg)


    def prep_input(self, dname, fname):
        fpath = os.path.join(dname, fname)
        data = np.loadtxt(fpath); (n,d) = data.shape
        print(fpath, data.shape)

        # cluster id: used in filenames
        m = re.search(r'cid\d+', fname)
        cid = 0
        reg = re.compile(self.options.cid_pattern)
        m = reg.search(fname)
        if not m:
            print(r"String  cid\d+ not found; using default cluster id 0")
        #else:
        #    print("Found:", m.group(0))   # full match

        cs = Cluster_stats(cid, fname, dname, data)
        return cs

    def prepare_odname(self, clusters_tmp):
        # prepare output directory: absolute, or relative to the dir containing the input clusters
        self.options.odname += "--var%s-mu%s-eta%s" % (dec_str(self.options.pca_explained_var), dec_str(self.options.sesc_mu), dec_str(self.options.sesc_eta))
        if self.options.odname.startswith(r"/"):
            self.odname = self.options.odname
        else:
            self.odname = clusters_tmp[0].dname + "/" + self.options.odname
        print(self.odname)
        if not os.path.exists(self.odname):
            os.system(("mkdir %s" % self.odname))

    def run(self):
        clusters_tmp = [] # prepare the info on clusters: to be passed to the // execution
        # process one file
        if self.options.fpath:
            if os.path.exists(self.options.fpath):
                tmp = os.path.split(self.options.fpath); mydir = tmp[0]
                if mydir == "":
                    mydir = "./"
                clusters_tmp.append(self.prep_input(mydir, tmp[1]))

        # process several files in a directory
        elif self.options.idname:
            files = os.listdir(self.options.idname)
            files_txt = [f for f in files if f.endswith(".txt")]
            print(files_txt)
            for f in files_txt:
                if self.options.ftag is not None:
                    if not re.search(self.options.ftag, f):
                        continue
                # still here : process cluster file
                clusters_tmp.append( self.prep_input(self.options.idname, f) )
            pdb.set_trace()
        self.prepare_odname(clusters_tmp)

        # todo: update with options
        params = Cluster_analysis_params(self.options.analysis, self.odname,  self.options.verbose_level, self.options.view)
        params.set_params_pca(self.options.nng_k, self.options.pca_explained_var)
        params.set_params_sesc(self.options.sesc_mu, self.options.sesc_eta, self.options.sesc_bic)
        params.set_params_projection_median(self.options.pm_eps)

        # process clusters: prepare arguments for the multiprocessing pool
        cluster_params_pairs = []
        for c in clusters_tmp:
            cluster_params_pairs.append( (c,params) )
            # old: process one cluster at a time
            if self.options.no_parallelism:
                self.clusters_stats.append( Cluster_analysis.stats_on_cluster(c, params) )

        if self.options.no_parallelism is False:
            pool = multiprocessing.Pool()  # Create a multiprocessing Pool
            # Use starmap for functions with multiple arguments
            self.clusters_stats = pool.starmap(Cluster_analysis.stats_on_cluster, cluster_params_pairs)
            pool.close()  # Close the pool
            pool.join()  # Wait for all processes to finish

        # compile tex report

        if len(self.clusters_stats)>1:
            (self.principal_angle_plots, self.dico_ofpaths) = Cluster_analysis.cluster_clusters(self.clusters_stats, self.options.p_Lp, self.odname)

        self.tex_report()


# options for using from the command line
################################################################################
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter)
# input filename ifpath
parser.add_argument("-f", "--fpath", dest="fpath", default=None, help="File path for the cluster to be analyzed -- matrix n x d format")
parser.add_argument("-d", "--idname", dest="idname", default=None, help="Input directory name, containing the clusters files -- matrix n x d format")
parser.add_argument("--ftag", dest="ftag", default=None, help="File tag to identify the files processed, e.g. MyCluster ")

parser.add_argument("-o", "--odname", dest="odname", default="results", help="Output directory name --relative or absolute")

parser.add_argument("--view", dest="view", action="store_true", default=False, help="View plots")
parser.add_argument("--verbose", dest="verbose_level", type=int, default=0, help="Verbose level")

parser.add_argument("--no-par", dest="no_parallelism", action="store_true", default=False, help="Turn parallel calculation off")

parser.add_argument("-m", "--analysis", nargs='+', dest="analysis", default=["all"], help="Analysis: dtm pca sesc spli pm all")

parser.add_argument("-p", "--p-Lp", dest="p_Lp", type=int, default=2, help="Exponent for Lp norm in Hausdorff-affine distance")
parser.add_argument("-C", dest="SVM_C", type=float, default=1000, help="SVM: regularization parameter C")

parser.add_argument("--pca-nng-k", dest="nng_k", type=int, default=20, help="Number of nearest neighbors to perform a local analysis (PCA, DTM)")
parser.add_argument("--pca-exp-var", dest="pca_explained_var", type=float, default=0.9, help="PCA screeplots: fraction of the explained variance")

parser.add_argument("--sesc-mu",  dest="sesc_mu", type=float, default=0.3, help="SESC mu")
parser.add_argument("--sesc-eta", dest="sesc_eta", type=float, default=0.9, help="SESC eta--fraction of variance")
parser.add_argument("--sesc-bic", dest="sesc_bic", action="store_true", default=False, help="Run the BIC analysis on each cluster")

parser.add_argument("--pm-eps",  dest="pm_eps", type=float, default=0.01, help="Projection median: epsilon")
parser.add_argument("--cid",  dest="cid_pattern", default=r"cid\d+", help=r"Cluster id pattern/regex used to identify cluster ids --cid\d+")

options = parser.parse_args()
proj   = Cluster_analyzer(options)
proj.run()
