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

import scipy
import scipy.stats
from scipy.spatial.distance import pdist, squareform

import multiprocessing

from SBL import Cluster_analysis
from Cluster_analysis  import *

from SBL import Principal_angles
from Principal_angles import *

from SBL import Hausdorff_affine
from Hausdorff_affine import *

def dec_str(a):
    return re.sub(r"\.", "dot", str(a))

# Statistics collected for a cluster
#i################################################################################
class Cluster_analyzer:
    def __init__(self, options):
        self.options = options
        self.clusters_stats = []
        self.principal_angles_plots = []

        self.ofpath_grassmann = None
        self.ofpath_premetric = None
        self.ofpath_haus_infty = None
        self.ofpath_haus_Lp = None

        self.odname = None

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
        print("Sorted cluster ids are ", [c.cid for c in cs_sorted])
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
        ofname = "%s/dtm-vs-sesc-radius-var%s-mu%s-eta%s.png" % \
            (self.odname, dec_str(self.options.explained_var), dec_str(self.options.sesc_mu), dec_str(self.options.sesc_eta))

        xx = []; yy = []; labels = []
        for c in cs_sorted:
            xx.append(c.dtm_med); yy.append(math.sqrt(c.sesc_r2)); labels.append(c.cid)
        (pea, pea_p) = scipy.stats.spearmanr(xx, yy)
        (spe, spe_p) = scipy.stats.spearmanr(xx, yy)
        title = "Pearson %.2f Spearman %.2f" % (pea,spe)
        if self.options.verbose_level:
            print(title)

        plt.xlabel("median DTM"); plt.ylabel("SESC radius")
        plt.scatter(xx, yy)
        plt.title(title)
        for i, label in enumerate(labels):
            plt.text(xx[i], yy[i], label, fontsize=12, ha='right')
        plt.savefig(ofname)
        caption = "DTM-med x SESC-radius, eta=%.2f" % self.options.sesc_eta
        fp.write( SBL_pytools_latex.tex_fig_incl(ofname, caption, with_dir=False) )

        # 1 Fig per cluster
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        for c in cs_sorted:
            fp.write(c.tex_fig_cluster())

        # 1 Fig per cluster for eac principal angle plot
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        incl = "\\clearpage\n\\section*{Principal angles and hierarchical clustering}\n"
        fp.write(incl)
        # for pa_plot in self.principal_angles_plots:
        #     tex = SBL_pytools_latex.tex_fig_incl(fpath=pa_plot, caption=os.path.split(pa_plot)[1])
        #     fp.write(tex)

        tex = SBL_pytools_latex.tex_figs_two_incl(self.ofpath_premetric, self.ofpath_grassmann, "Clustering for the Grassmann premetric/distance",with_dir=False)
        fp.write(tex)

        tex = SBL_pytools_latex.tex_figs_two_incl(self.ofpath_haus_infty, self.ofpath_haus_Lp, "Clustering for the Haussdorff affine infty/Lp distances",with_dir=False)
        fp.write(tex)

        # close tex file
        fp.write(ofname)
        fp.close()

    # Pairwise cmp of clusters and dendogram based on the grassmann distance
    def cluster_cmp(self):
        print("=== Comparing clusters with Grassmann distances on PCA subspaces")
        # collect cluster ids and PCA
        cids =  [c.cid  for c in self.clusters_stats]
        cpcas  = [c.pca for c in self.clusters_stats]
        cdatas =  [c.data for c in self.clusters_stats]

        n = len(cids)
        grassmann_premetric = np.zeros( (n,n) )
        grassmann_distances = np.zeros( (n,n) )
        haus_infty = np.zeros( (n,n) )
        haus_Lp = np.zeros( (n,n) )

        aliases = [("C-%s" % i) for i in cids]
        for i in range(0, n-1):
            for j in range(i+1, n):
                # for each cluster: pass the cluster id and the PCA of that cluster
                pa = Principal_angles(cids[i], cpcas[i], cids[j], cpcas[j], self.odname)
                grassmann_distances[i,j] = pa.get_grassmann_distance()
                grassmann_distances[j,i] = grassmann_distances[i,j]
                grassmann_premetric[i,j] = pa.get_grassmann_premetric()
                grassmann_premetric[j,i] = grassmann_premetric[i,j]
                self.principal_angles_plots.append( pa.get_plot() )

                # as above: cluster id and the PCA of that cluster
                ha_aff = Hausdorff_affine(cids[i], cdatas[i], cpcas[i], cids[j], cdatas[j], cpcas[j], p=self.options.p_Lp, mode="affine")
                haus_infty[i,j] = ha_aff.get_distance_Hausdorff_affine()
                haus_infty[j,i] = haus_infty[i,j]

                haus_Lp[i,j] = ha_aff.get_distance_mean_Hausdorff_affine()
                haus_Lp[j,i] = haus_Lp[i,j]



        clust_method = "ward"
        ofprefix = "grassmann-clustering"
        mat_grassmann = scipy.spatial.distance.squareform(grassmann_distances)
        mat_premetric = scipy.spatial.distance.squareform(grassmann_premetric)
        mat_haus_infty = scipy.spatial.distance.squareform(haus_infty)
        mat_haus_Lp = scipy.spatial.distance.squareform(haus_Lp)

        self.ofpath_grassmann = Dendograms.plot_dendogram(aliases, "Clusters", "Grassmann dist.", "Grassmann-distance", mat_grassmann, clust_method, self.odname, ofprefix, None, False)
        self.ofpath_premetric = Dendograms.plot_dendogram(aliases, "Clusters", "Grassmann premetric", "Grassmann-premetric", mat_premetric, clust_method, self.odname, ofprefix, None, False)

        self.ofpath_haus_infty = Dendograms.plot_dendogram(aliases, "Clusters", "Hausdorff affine infty", "Hausdorff-affine-infty", mat_haus_infty, clust_method, self.odname, ofprefix, None, False)
        self.ofpath_haus_Lp    = Dendograms.plot_dendogram(aliases, "Clusters", ("Hausdorff affine L%d"%self.options.p_Lp),    ("Hausdorff-affine-L%d" % self.options.p_Lp),    mat_haus_Lp,    clust_method, self.odname, ofprefix, None, False)

        ofpath = "%s/grassmann-distances.csv" % self.odname
        np.savetxt(ofpath, grassmann_distances, delimiter=' ', fmt='%.3f')

        ofpath = "%s/grassmann-premetrics.csv" % self.odname
        np.savetxt(ofpath, grassmann_premetric, delimiter=' ', fmt='%.3f')

        ofpath = "%s/hausdorff-infty.csv" % self.odname
        np.savetxt(ofpath, haus_infty, delimiter=' ', fmt='%.3f')

        ofpath = "%s/hausdorff-L%d.csv" % (self.odname, self.options.p_Lp)
        np.savetxt(ofpath, haus_Lp, delimiter=' ', fmt='%.3f')


    def prep_input(self, dname, fname):
        fpath = os.path.join(dname, fname)
        data = np.loadtxt(fpath); (n,d) = data.shape
        print(fpath, data.shape)

        # cluster id: used in filenames
        cid = 0
        m = re.search(r'\d+', fname)
        if m:
            cid = int(m.group())
        else:
            sys.exit("cid needed in filename, exiting")

        cs = Cluster_stats(cid, fname, dname, data)
        return cs


    def run(self):
        clusters_tmp = [] # prepare the info on clusters

        # process one file
        if self.options.fpath:
            if os.path.exists(self.options.fpath):
                tmp = os.path.split(self.options.fpath); mydir = tmp[0]
                if mydir == "":
                    mydir = "./"
                clusters_tmp.append(self.prep_input(mydir, tmp[1]))

        # process several files in a directory
        if self.options.idname:
            files = os.listdir(self.options.idname)
            files_txt = [f for f in files if f.endswith(".txt")]
            print(files_txt)
            for f in files_txt:
                if self.options.ftag is not None:
                    if not re.search(self.options.ftag, f):
                        continue
                # still here : process cluster file
                clusters_tmp.append( self.prep_input(self.options.idname, f) )

        # prepare output directory: absolute, or relative to the dir containing the input clusters
        self.options.odname += "--var%s-mu%s-eta%s" % (dec_str(self.options.explained_var), dec_str(self.options.sesc_mu), dec_str(self.options.sesc_eta))
        #self.options.odname = re.sub(r"\.", "dot", self.options.odname)

        if self.options.odname.startswith(r"/"):
            self.odname = self.options.odname
        else:
            self.odname = clusters_tmp[0].dname + "/" + self.options.odname
        print(self.odname)
        if not os.path.exists(self.odname):
            os.system(("mkdir %s" % self.odname))

        # todo: update with options
        params = Cluster_analysis_params(self.odname, self.options.explained_var, self.options.sesc_mu, self.options.sesc_eta, self.options.sesc_bic, self.options.verbose_level)
        # process clusters: prepare arguments for the multiprocessing pool
        pairs = []
        for c in clusters_tmp:
            pairs.append( (c,params) )
            # old: process one cluster at a time
            if self.options.no_parallelism:
                self.clusters_stats.append( Cluster_analysis.stats_on_cluster(c, params) )

        if self.options.no_parallelism is False:
            pool = multiprocessing.Pool()  # Create a multiprocessing Pool
            # Use starmap for functions with multiple arguments
            self.clusters_stats = pool.starmap(Cluster_analysis.stats_on_cluster, pairs)
            pool.close()  # Close the pool
            pool.join()  # Wait for all processes to finish

        # compile tex report
        if len(self.clusters_stats)>1:
            self.cluster_cmp()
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

parser.add_argument("-m", "--mode", nargs='+', dest="modes", default=["all"], help="Modes: dtm pca sesc spli all")

parser.add_argument("-p", "--p-Lp", dest="p_Lp", type=int, default=2, help="Exponent for Lp norm in Hausdorff-affine distance")
parser.add_argument("-C", dest="SVM_C", type=float, default=None, help="SVM: regularization parameter C")

parser.add_argument("--exp-var", dest="explained_var", type=float, default=0.9, help="PCA screeplots: fraction of the explained variance")
parser.add_argument("--sesc-mu",  dest="sesc_mu", type=float, default=0.3, help="SESC mu")
parser.add_argument("--sesc-eta", dest="sesc_eta", type=float, default=0.9, help="SESC eta--fraction of variance")
parser.add_argument("--sesc-bic", dest="sesc_bic", action="store_true", default=False, help="Run the BIC analysis on each cluster")


options = parser.parse_args()
proj   = Cluster_analyzer(options)
proj.run()
