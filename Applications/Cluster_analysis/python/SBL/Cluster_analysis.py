import numpy as np
import math
import re

from sklearn.decomposition import PCA

from matplotlib import pyplot as plt
from sklearn.datasets import make_blobs

import scipy
import scipy.stats
from scipy.spatial.distance import pdist, squareform

from SBL.SBL_pytools import *
from SBL.Point_cloud_DTM_filtering import *
from SBL.SBL_matplotlib import *
from SBL.SVM_cluster_challenger import *
from SBL.SESC import *
from SBL.SESC_tools import *
from SBL.SESC_BIC_analysis import *
from SBL.Principal_angles import *
from SBL.Projection_median import *
from SBL.Hausdorff_affine import *
from SBL.Projection_median import *


# Statistics collected for a cluster
#i################################################################################
class Cluster_stats:
    def __init__(self, cid, fname, dname, data):
        self.cid = cid          # cluster id / name
        self.data = data
        (self.n, self.d) = data.shape

        self.dname = dname
        self.fname = fname

        self.projection_median = None
        self.projection_median_sum_dists = None

        self.dtm_min = -1; self.dtm_med = -1; self.dtm_max = -1
        self.dtm_fpath = None

        self.pca_com = None
        self.pca = None
        self.pca_fpath= None

        self.pm_eps = None

        self.sesc_dim = None
        self.sesc_center = None
        self.sesc_r2 = None
        self.bic_fpath = None

        self.sesc_center_exact = None

        self.gap_span_ratio = None

        self.projection_plot_ofpath = None

    def get_cid(self):
        return self.cid


    def set_projection_plot_ofpath(self, fpath):
        self.projection_plot_ofpath = fpath

    def get_projection_plot_ofpath(self):
        return self.projection_plot_ofpath
    def get_projection_plot_ofname(self):
        return os.path.split(self.projection_plot_ofpath)[1]


    def  tex_tabular_begin(self):
        tex = "\\begin{center}\n\\resizebox{\\columnwidth}{!}{\n\\begin{tabular}{|ccc| c| ccc | cc|c|}\n"
        tex += "\\hline\n"
        tex += "cid & $n$ & $d$ & PCA:covar. dim & DTM:min & DTM:median  & DTM:max & SESC:dim & SESC:r & gap/span ratio\\\\\n"
        return tex

    def tex_tabular_end(self):
        return "\\hline\n\\end{tabular}}\n\\end{center}\n\n"

    def tex_string(self):
        tex = "%d & %d & %d & %d & %.2f & %.2f & %.2f & %d & %.2f  & %.2f\\\\\n" % \
             (self.cid, self.n, self.d,  self.pca_dim, self.dtm_min, self.dtm_med, self.dtm_max, self.sesc_dim, math.sqrt(self.sesc_r2), self.gap_span_ratio)
        return tex

    def set_projection_median(self, median, sum_dists):
        self.projection_median = median
        self.projection_median_sum_dists = sum_dists

    def set_dtm(self, dtm_min, dtm_med, dtm_max, dtm_fpath):
        self.dtm_min = dtm_min; self.dtm_med = dtm_med; self.dtm_max = dtm_max
        self.dtm_fpath = dtm_fpath

    def set_pca(self, pca_com, pca_dim, pca, pca_fpath):
        self.pca_com = pca_com
        self.pca_dim = pca_dim
        self.pca = pca
        self.pca_fpath= pca_fpath

    def set_sesc(self, dim, center, r2, bic_fpath):
        self.sesc_dim = dim
        self.sesc_center = center
        self.sesc_r2 = r2
        self.bic_fpath = bic_fpath
    def get_sesc_center(self):
        return self.sesc_center

    def set_sesc_exact(self, center):
        self.sesc_center_exact = center
    def get_sesc_center_exact(self):
        return self.sesc_center_exact


    def set_gap_span_ratio(self, ratio):
        self.gap_span_ratio = ratio

    def get_fname(self, fpath, dname=None):
        if dname is not None:
            return "%s/%s" % (dname, os.path.split(fpath)[1])
        else:
            return os.path.split(fpath)[1]


    def tex_figure_cluster(self, dname=None):
        pairs = []

        dtm = self.get_fname(self.dtm_fpath)
        pairs.append( (dtm, "DTM") )

        pca = self.get_fname(self.pca_fpath)
        pairs.append( (pca, "PCA") );

        bic = None
        if self.bic_fpath is not None:
            bic = self.get_fname(self.fic_fpath)
            pairs.append( (bic, "BIC") ); n += 1

        pairs.append( ( self.get_projection_plot_ofname(), ("Cluster %d" % self.cid)) )

        caption = "Cluster %d" % self.cid
        tex_label = "fig:cluster-cid%d" % self.cid

        incl_prefix = "."
        num_cols = 2
        return SBL_pytools_latex.figs_in_tabular(caption, tex_label, pairs, incl_prefix, num_cols, with_ABCD=False)


class Cluster_analysis_utils:
    @staticmethod
    def projection_plot(X, q_points, q_names, q_colors, ofpath, view=False):
        # Step 2: Perform PCA using Singular Value Decomposition (SVD)
        # Center the data
        X_mean = np.mean(X, axis=0)
        X_centered = X - X_mean

        # SVD to get principal components
        U, S, Vt = np.linalg.svd(X_centered)

       # The first two principal components
        PC1 = Vt[0]
        PC2 = Vt[1]

        # Step 3: Project the data onto the first two principal components
        X_projected = np.dot(X_centered, np.array([PC1, PC2]).T)

        # Step 4: Project point q onto the same principal components
        q_projected = []
        for q in q_points:
            q_centered = q - X_mean  # Center q in the same way as X
            q_projected.append( np.dot(q_centered, np.array([PC1, PC2]).T) )


        # Step 5: Plot the projected points and the projection of q
        plt.scatter(X_projected[:, 0], X_projected[:, 1], label="Projected data points")

        # https://matplotlib.org/stable/api/markers_api.html
        # nb:markerfacecolor='none' => empty shapes
        markers = [".", "o", "s", "^", "v", "+", "x"]

        for i in range(0, len(q_projected)):
            qp = q_projected[i]
            marker = markers[ i % len(markers) ]
            plt.scatter(qp[0], qp[1], color=q_colors[i], label=q_names[i],  marker=marker, facecolor='none', s=100)

        plt.xlabel("PC1")
        plt.ylabel("PC2")
        plt.title("Projection onto the first two principal components")
        plt.legend()
        plt.grid(True)
        # plt.show()
        plt.savefig(ofpath)
        print("* Dumped projection plot: view with\n")
        print("\tdisplay " + ofpath)
        if view:
            plt.show()
        plt.clf()
        return ofpath

# Statistics collected for a cluster
#i################################################################################
class Cluster_analysis_params:
    def __init__(self, analysis, odname,  verbose_level=0, view=False):
        self.odname = odname

        self.analysis  = [action.lower() for action in analysis] # todolist: dtm pca sesc spli pm all

        # PCA
        self.nng_k = None
        self.pca_explained_var = None

        # projection median
        self.pm_eps = None

        # SESC
        self.sesc_mu = None
        self.sesc_eta = None
        self.sesc_bic = None

        # SVM
        self.SVM_C = None

        self.verbose_level = verbose_level
        self.view = view

        self.set_params_projection_median()
        self.set_params_pca()
        self.set_params_sesc()
        self.set_params_SVM()

    def get_analysis(self):
        return self.analysis

    def set_params_projection_median(self, pm_eps=0.01):
        self.pm_eps = pm_eps

    def set_params_pca(self, pca_nng_k = 20, pca_explained_var=-1):
        self.nng_k = pca_nng_k
        self.pca_explained_var = pca_explained_var

    def set_params_sesc(self, sesc_mu=0.3, sesc_sigma=0.9, sesc_bic=False):
        self.sesc_mu = sesc_mu
        self.sesc_eta = sesc_sigma
        self.sesc_bic = sesc_bic

    def set_params_SVM(self, C=1000):
        self.SVM_C = C

# Main
#i################################################################################
class Cluster_analysis:

    # DTM transform
    #i################################################################################
    @staticmethod
    def analysis_dtm(cstats, params):
        (n,d) = cstats.data.shape

        k = min(params.nng_k, int(math.sqrt(n)))
        dtm = DistanceToMeasure(k, implementation="ckdtree", normalize=True)
        distances = dtm.fit_transform(cstats.data)

        dtm_min = min(distances)
        dtm_max = max(distances)
        dtm_med = statistics. median(distances)

        plt.hist(distances, bins='auto')
        msg = "DTM transform, cluster %s, n=%d, k=%d" % (cstats.fname, n, params.nng_k);   plt.title(msg)
        ofpath  = "%s/%s" % (params.odname, re.sub(r"\.txt", "-dtm.png", cstats.fname)); plt.savefig(ofpath)
        if params.view:
            plt.show()
        plt.close()

        cstats.set_dtm(dtm_min, dtm_med, dtm_max, ofpath)


    # PCA and scree plot
    # https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.PCA.html
    #i################################################################################
    @staticmethod
    def analysis_pca_scree_plot(cstats, params):
        (n,d) = cstats.data.shape
        pca_com = np.mean(cstats.data, axis=0)
        X_centered = cstats.data - pca_com
        if params.pca_explained_var>0 and params.pca_explained_var<1:
            pca = PCA(n_components=params.pca_explained_var, svd_solver='full') # 'mle')
        else:
            pca = PCA(svd_solver='full') # 'mle')
        pca.fit(X_centered)
        explained_variance_ratio = pca.explained_variance_ratio_
        pca_dim = explained_variance_ratio.shape[0] # num directions needed to explain the variance

        plt.figure(figsize=(10, 6))
        plt.plot(np.arange(1, len(explained_variance_ratio) + 1), explained_variance_ratio, 'o-', linewidth=2, color='b')
        plt.xlabel('Principal Component')
        plt.ylabel('Explained Variance Ratio')
        msg = "PCA scree plot, cluster %s: n=%d,  explained var=%.2f" % \
            (cstats.fname, n, params.pca_explained_var); plt.title(msg)

        plt.xticks(np.arange(1, len(explained_variance_ratio) + 1))
        plt.grid()

        if params.view:
            plt.show()
        ofpath  = "%s/%s" % (params.odname, re.sub(r"\.txt", "-pca-screeplot.png", cstats.fname));
        plt.savefig(ofpath)
        print("\n=== PCA scree plot")
        print("* Dumped ",ofpath)
        plt.close()

        cstats.set_pca(pca_com, pca_dim, pca, ofpath)

    # Projection median
    #i################################################################################
    @staticmethod
    def analysis_projection_median(cstats, params):
        if params.verbose_level:
            msg = "Computing the projection median..."
            print(msg)
        pm = Projection_median(cstats.data, params.pm_eps)
        pm.run(False)
        cstats.set_projection_median( pm.get_projection_median(), pm.get_sum_of_distances() )

    # SESC
    #i################################################################################
    @staticmethod
    def analysis_sesc(cstats, params):
        msg = "\n=== SESC with params params are: explained variance: %.2f mu:%.2f eta:%.2f" % (params.pca_explained_var, params.sesc_mu, params.sesc_eta)
        print(msg)

        (n,d) = cstats.data.shape
        center = np.mean(cstats.data, axis = 0)

        #pca = PCA(n_components=params.pca_explained_var, svd_solver='full') # 'mle')
        if params.pca_explained_var>0 and params.pca_explained_var<1:
            pca = PCA(n_components=params.pca_explained_var, svd_solver='full') # 'mle')
        else:
            pca = PCA(svd_solver='full') # 'mle')

        pca.fit(cstats.data)
        directions = pca.components_
        sqradius = np.sum(pca.explained_variance_) # was pca.explained_variance_[0]

        # with BFGS
        sesc_bfgs = SESC(center, directions, sqradius, "bfgs", params.sesc_mu, params.sesc_eta)
        sesc_bfgs.fit_simple(cstats.data)

        # with Clarke
        sesc_clarke = Solver_via_clarke(params.sesc_eta)
        sesc_clarke(cstats.data) # __call__()
        opt = sesc_clarke.get_opt()
        cstats.set_sesc_exact(opt)

        # todo
        if params.sesc_bic:
            bic_ana = BIC_analysis(odir=params.odname, verbose_level=params.verbose_level)
            bic_ofpath = bic_ana.analyse_cluster(cstats.cid, sesc, cstats.data)
        else:
            bic_ofpath = None
        cstats.set_sesc(sesc_bfgs.get_dim(), sesc_bfgs.get_center(), sesc_bfgs.get_sqradius(), bic_ofpath)

    # Split challenge
    #i################################################################################
    @staticmethod
    def analysis_split_challenge(cstats, params):
        (n,d) = cstats.data.shape
        cha = Cluster_challenger(cstats.data, params.SVM_C)
        cstats.set_gap_span_ratio( cha.get_gap_span_ratio() )
        #print("Is valid:", cha.is_valid())
        #print("Msg:", cha.get_msg())
        if params.view:
            cha.plot_svm_separator()


    # Main function
    #i################################################################################
    @staticmethod
    def stats_on_cluster(cstats, params):

        analysis = params.get_analysis()

        pts = []
        pts_names = []
        pts_colors = []
        for ana in analysis:
            if ana == "all" or ana == "dtm":
                Cluster_analysis.analysis_dtm(cstats, params)

            if ana == "all" or ana == "pca":
                Cluster_analysis.analysis_pca_scree_plot(cstats, params)
                pts.append( cstats.pca_com ); pts_names.append("COM"); pts_colors.append("red")

            if ana == "all" or ana == "pm":
                Cluster_analysis.analysis_projection_median(cstats, params)
                pts.append( cstats.projection_median ); pts_names.append("proj. median"); pts_colors.append("green")

            if ana == "all" or ana == "sesc":
                Cluster_analysis.analysis_sesc(cstats, params)
                pts.append( cstats.sesc_center ); pts_names.append("SESC center"); pts_colors.append("cyan")
                pts.append( cstats.sesc_center_exact ); pts_names.append("SESC center exact"); pts_colors.append("blue")

            if ana == "all" or ana == "svm":
                Cluster_analysis.analysis_split_challenge(cstats, params)

        msg = ""
        for i in range(0, len(pts)-1):
            for j in range(i+1, len(pts)):
                d = np.linalg.norm(pts[i] - pts[j])
                msg +=  "d(%s,%s) = %.2f\n" % (pts_names[i], pts_names[j], d)
        print("\n=== Stats on clusters...")
        print(msg)

        ofname = re.sub(".txt", "", cstats.fname)
        ofname += "-sescmu%.2f-sesceta%.2f" % (params.sesc_mu, params.sesc_eta)
        ofname = re.sub(r"\.", "dot", ofname)
        ofpath = "%s/%s-projection-plot.png" % (params.odname, ofname)
        title = "Proj. plot for cid %d" % cstats.get_cid()
        ofpath = Cluster_analysis_utils.projection_plot(cstats.data, pts, pts_names, pts_colors, ofpath, params.view)

        cstats.set_projection_plot_ofpath(ofpath)
        return cstats


    # Main function
    # Pairwise cmp of clusters and dendogram based on the grassmann distance
    #i################################################################################
    @staticmethod
    def cluster_clusters(clusters_stats, p_Lp, odname):
        principal_angles_plots = []
        dico_names = {}

        print("\n=== Comparing clusters with Grassmann distances on PCA subspaces")
        # collect cluster ids and PCA
        cids =  [c.cid  for c in clusters_stats]
        cpcas  = [c.pca for c in clusters_stats]
        cdatas =  [c.data for c in clusters_stats]

        n = len(cids)
        grassmann_premetric = np.zeros( (n,n) )
        grassmann_distances = np.zeros( (n,n) )
        haus_infty = np.zeros( (n,n) )
        haus_Lp = np.zeros( (n,n) )

        aliases = [("C-%s" % i) for i in cids]
        for i in range(0, n-1):
            for j in range(i+1, n):
                # for each cluster: pass the cluster id and the PCA of that cluster
                pa = Principal_angles(cids[i], cpcas[i], cids[j], cpcas[j], odname)
                grassmann_distances[i,j] = pa.get_grassmann_distance()
                grassmann_distances[j,i] = grassmann_distances[i,j]
                grassmann_premetric[i,j] = pa.get_grassmann_premetric()
                grassmann_premetric[j,i] = grassmann_premetric[i,j]
                principal_angles_plots.append( pa.get_plot() )

                # as above: cluster id and the PCA of that cluster
                ha_aff = Hausdorff_affine(cids[i], cdatas[i], cpcas[i], cids[j], cdatas[j], cpcas[j], p=p_Lp, mode="affine")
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



        dico_names["ofpath_grassmann"] = Dendograms.plot_dendogram(aliases, "Clusters", "Grassmann dist.", "Grassmann-distance", mat_grassmann, clust_method, odname, ofprefix, None, False)
        dico_names["ofpath_premetric"] = Dendograms.plot_dendogram(aliases, "Clusters", "Grassmann premetric", "Grassmann-premetric", mat_premetric, clust_method, odname, ofprefix, None, False)

        dico_names["ofpath_haus_infty"] = Dendograms.plot_dendogram(aliases, "Clusters", "Hausdorff affine infty", "Hausdorff-affine-infty", mat_haus_infty, clust_method, odname, ofprefix, None, False)
        dico_names["ofpath_haus_Lp"]    = Dendograms.plot_dendogram(aliases, "Clusters", ("Hausdorff affine L%d"% p_Lp),    ("Hausdorff-affine-L%d" % p_Lp),    mat_haus_Lp,    clust_method, odname, ofprefix, None, False)

        ofpath = "%s/grassmann-distances.csv" % odname
        np.savetxt(ofpath, grassmann_distances, delimiter=' ', fmt='%.3f')

        ofpath = "%s/grassmann-premetrics.csv" % odname
        np.savetxt(ofpath, grassmann_premetric, delimiter=' ', fmt='%.3f')

        ofpath = "%s/hausdorff-infty.csv" % odname
        np.savetxt(ofpath, haus_infty, delimiter=' ', fmt='%.3f')

        ofpath = "%s/hausdorff-L%d.csv" % (odname, p_Lp)
        np.savetxt(ofpath, haus_Lp, delimiter=' ', fmt='%.3f')

        return (principal_angles_plots, dico_names)
