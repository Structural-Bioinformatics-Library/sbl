import pdb
import math
import re
import numpy as np


from matplotlib import pyplot as plt
from sklearn.datasets import make_blobs

import scipy
import scipy.stats
from scipy.spatial.distance import pdist, squareform

from SBL.SBL_pytools import *

from SBL.DTM_analysis import *
from SBL.SBL_matplotlib import *
from SBL.SVM_cluster_challenger import *

from SBL.PCA_scree import *
from SBL.Principal_angles import *
from SBL.Projection_median import *
from SBL.Hausdorff_affine import *
from SBL.Projection_median import *
from SBL.SESC_model import *

# Statistics collected for a cluster
#i################################################################################
class Params_run_cluster_analysis(Params_base, Params_zero):
    def __init__(self, ioi_tuple: IOI_tuple, options):
        Params_base.__init__(self, ioi_tuple)

        needed = ["m_analysis_list", "m_cid_pattern"]
        defaults = [ ["all"],  r"_(\d+)\.txt"]
        params_defaults = dict(zip(needed, defaults))
        Params_zero.configure(self, params_defaults, **vars(options))

        self.m_analysis_list  = [action.lower() for action in self.m_analysis_list] # todolist: dtm pca sesc spli pm all

        self.m_params_pca = None
        self.m_params_pm = None  # see class Projection_median_params
        self.m_params_dtm = None # see class DTM_params
        self.m_params_svm = None # see class SVM_split_params
        self.m_params_sesc = None # see class SESC_params
        self.params_int = None # interaction params

    def get_cid_pattern(self):
        return self.m_cid_pattern

    def set_params_PCA(self, params):
        self.m_params_pca = params
    def get_params_PCA(self):
        return self.m_params_pca

    def set_params_PM(self, params):
        self.m_params_pm = params
    def get_params_PM(self):
        return self.m_params_pm

    def set_params_DTM(self, params):
        self.m_params_dtm = params
    def get_params_DTM(self):
        return self.m_params_dtm

    def set_params_SVM(self, params):
        self.m_params_svm = params
    def get_params_SVM(self):
        return self.m_params_svm

    def set_params_SESC(self, params):
        self.m_params_sesc = params
    def get_params_SESC(self):
        return self.m_params_sesc

    def set_params_interaction(self, params_int):
        self.params_int = params_int
    def get_params_int(self):
        return self.params_int

    def get_analysis_list(self):
        return self.m_analysis_list

class Stats_cluster_analysis:
    def __init__(self, ifpath, cid_pattern): # cid, fname, dname, data):
        self.cid = -1         # cluster id / name
        match = re.search(cid_pattern, ifpath)
        if match:
            self.cid = int(match.group(1))

        self.m_data = np.loadtxt(ifpath)
        (self.n, self.d) = self.m_data.shape

        # Individual statistics
        self.m_stats_PCA = None  # see class PCA_scree
        self.m_stats_DTM = None # see class DTM_stats
        self.m_stats_SVM = None # see class SVM_split_stats
        self.m_stats_PM = None  # see class Projection_median_stats
        self.m_stats_SESC = None # see class SESC_stats

        self.pca_com = None
        self.pca = None
        self.pca_fpath= None

        self.m_stats_DTM = None # see class DTM_stats
        self.m_stats_SVM = None # see class SVM_split_stats
        self.m_stats_SESC = None # see class SESC_stats

    def set_stats_PCA(self, stats):
        self.m_stats_PCA = stats

    def set_stats_DTM(self, stats):
        self.m_stats_DTM = stats
    def get_stats_DTM(self):
        return self.m_stats_DTM

    def set_stats_SVM(self, stats):
        self.m_stats_SVM = stats
    def get_stats_SVM(self):
        return self.m_stats_SVM

    def set_stats_PM(self, stats):
        self.m_stats_PM = stats
    def get_stats_PM(self):
        return self.m_stats_PM

    def set_stats_SESC(self, stats):
        self.m_stats_SESC = stats
    def get_stats_SESC(self):
        return self.m_stats_SESC
    def get_stats_SESC_R2(self):
        return self.m_stats_SESC.get_SESC_R2()

    def  tex_tabular_begin(self):
        tex = "\\begin{center}\n\\resizebox{\\columnwidth}{!}{\n\\begin{tabular}{|ccc| c| cccc | cc |c|}\n"
        tex += "\\hline\n"
        tex += "cid & $n$ & $d$ & PCA:covar. dim & DTM:min & DTM:median & DTM:max & DTM:mean & SESV:opt & SESC:r & gap/span ratio\\\\\n"
        return tex

    def tex_tabular_end(self):
        return "\\hline\n\\end{tabular}}\n\\end{center}\n\n"

    def tex_string(self):
        n = self.m_stats_SESC.get_n(); d = self.m_stats_SESC.get_d()
        tex = "%d & %d & %d &   %d &   %.2f & %.2f & %.2f & %.2f &   %.2f & %.2f  & %.2f\\\\\n" % \
             (self.cid, n, d,
              self.m_stats_PCA.get_PCA_dim(),
              self.m_stats_DTM.get_DTM_min(), self.m_stats_DTM.get_DTM_med(), self.m_stats_DTM.get_DTM_max(), self.m_stats_DTM.get_DTM_mean(),
              self.m_stats_SESC.get_value_exact(), math.sqrt(self.m_stats_SESC.get_SESC_R2()),
              self.m_stats_SVM.get_gap_span_ratio())
        return tex



    def get_fname(self, fpath, dname=None):
        if dname is not None:
            return "%s/%s" % (dname, os.path.split(fpath)[1])
        else:
            return os.path.split(fpath)[1]

    def tex_figure_cluster(self, dname=None):
        pairs = []

        dtm = self.m_stats_DTM.get_DTM_fpath()
        pairs.append( (dtm, "DTM") )

        pca = self.m_stats_PCA.get_PCA_fpath()
        pairs.append( (pca, "PCA") );

        # bic = None
        # if self.bic_fpath is not None:
        #     bic = self.get_fname(self.fic_fpath)
        #     pairs.append( (bic, "BIC") ); n += 1
        # todo fix: plug back  Cluster_tools.projection_plot(data, pts, pts_names, pts_colors, ofpath, params_int, tag, labels_exact)
        # pairs.append( ( self.get_projection_plot_ofname(), ("Cluster %d" % self.cid)) )

        caption = "Cluster %d" % self.cid
        tex_label = "fig:cluster-cid%d" % self.cid

        incl_prefix = None
        num_cols = 2
        return SBL_pytools_latex.figs_in_tabular(caption, tex_label, pairs, num_cols) # incl_prefix=None,  with_ABCD=False)



# Main
#i################################################################################
class Cluster_analysis:


    # Main function
    #i################################################################################
    @staticmethod
    def stats_on_cluster(params_run):
        stats_ca = Stats_cluster_analysis(params_run.get_ifpath(), params_run.get_cid_pattern())

        params_int = params_run.get_params_int()

        analysis = params_run.get_analysis_list()
        pts = []
        pts_names = []
        pts_colors = []
        for ana in analysis:
            if ana == "all" or ana == "sesc":
                stats_sesc = SESC_model.analysis_SESC( params_run.get_params_SESC() )
                stats_ca.set_stats_SESC(stats_sesc)

            if ana == "all" or ana == "pca":
                stats_pca = PCA_scree.analysis_PCA_scree_plot(params_run.get_params_PCA())
                stats_ca.set_stats_PCA(stats_pca)
                pts.append( stats_pca.get_PCA_COM() ); pts_names.append("COM"); pts_colors.append("red")

            if ana == "all" or ana == "dtm":
                stats_dtm = DTM_analysis.analysis_DTM(params_run.get_params_DTM())
                stats_ca.set_stats_DTM(stats_dtm)


            if ana == "all" or ana == "pm":
                stats_pm = Projection_median.analysis_projection_median(params_run.get_params_PM())
                stats_ca.set_stats_PM(stats_pm)
                pts.append( stats_pm.get_projection_median() ); pts_names.append("proj. median"); pts_colors.append("green")

            if ana == "all" or ana == "svm":
                stats_svm = Cluster_challenger_two.analysis_split_challenge(params_run.get_params_SVM())
                stats_ca.set_stats_SVM(stats_svm)

        return stats_ca


    # Main function
    # Pairwise cmp of clusters and dendogram based on the grassmann distance
    #i################################################################################
    @staticmethod
    def cluster_clusters(clusters_stats, p_Lp, params_run):
        odpath = params_run.get_odpath()

        data =   np.loadtxt(params_run.get_ifpath())
        (n,d) = data.shape

        principal_angles_plots = []
        dico_names = {}

        params_run.write("\n=== Comparing clusters with Grassmann distances on PCA subspaces")
        # collect cluster ids and PCA

        cids =  [c.cid  for c in clusters_stats]
        cpcas  = [c.m_stats_PCA for c in clusters_stats]
        cdatas =  [c.m_data for c in clusters_stats]

        n = len(cids)
        grassmann_premetric = np.zeros( (n,n) )
        grassmann_distances = np.zeros( (n,n) )
        haus_infty = np.zeros( (n,n) )
        haus_Lp = np.zeros( (n,n) )

        aliases = [("C-%s" % i) for i in cids]
        for i in range(0, n-1):
            for j in range(i+1, n):
                # for each cluster: pass the cluster id and the PCA of that cluster
                pa = Principal_angles(cids[i], cpcas[i].pca, cids[j], cpcas[j].pca, odpath)
                grassmann_distances[i,j] = pa.get_grassmann_distance()
                grassmann_distances[j,i] = grassmann_distances[i,j]
                grassmann_premetric[i,j] = pa.get_grassmann_premetric()
                grassmann_premetric[j,i] = grassmann_premetric[i,j]
                principal_angles_plots.append( pa.get_plot() )

                # as above: cluster id and the PCA of that cluster
                ha_aff = Hausdorff_affine(cids[i], cdatas[i], cpcas[i].pca, cids[j], cdatas[j], cpcas[j].pca, p=p_Lp, mode="affine")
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



        dico_names["ofpath_grassmann"] = Dendograms.plot_dendogram(aliases, "Clusters", "Grassmann dist.", "Grassmann-distance", mat_grassmann, clust_method, odpath, ofprefix, None, False)
        dico_names["ofpath_premetric"] = Dendograms.plot_dendogram(aliases, "Clusters", "Grassmann premetric", "Grassmann-premetric", mat_premetric, clust_method, odpath, ofprefix, None, False)

        dico_names["ofpath_haus_infty"] = Dendograms.plot_dendogram(aliases, "Clusters", "Hausdorff affine infty", "Hausdorff-affine-infty", mat_haus_infty, clust_method, odpath, ofprefix, None, False)
        dico_names["ofpath_haus_Lp"]    = Dendograms.plot_dendogram(aliases, "Clusters", ("Hausdorff affine L%d"% p_Lp),    ("Hausdorff-affine-L%d" % p_Lp),    mat_haus_Lp,    clust_method, odpath, ofprefix, None, False)

        ofpath = "%s/grassmann-distances.csv" % odpath
        np.savetxt(ofpath, grassmann_distances, delimiter=' ', fmt='%.3f')

        ofpath = "%s/grassmann-premetrics.csv" % odpath
        np.savetxt(ofpath, grassmann_premetric, delimiter=' ', fmt='%.3f')

        ofpath = "%s/hausdorff-infty.csv" % odpath
        np.savetxt(ofpath, haus_infty, delimiter=' ', fmt='%.3f')

        ofpath = "%s/hausdorff-L%d.csv" % (odpath, p_Lp)
        np.savetxt(ofpath, haus_Lp, delimiter=' ', fmt='%.3f')

        return (principal_angles_plots, dico_names)
