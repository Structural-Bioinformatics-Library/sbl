import numpy as np
import math
import re

from sklearn.decomposition import PCA

from matplotlib import pyplot as plt
from sklearn.datasets import make_blobs

from SBL import SBL_pytools
from SBL_pytools import *

from SBL import Point_cloud_DTM_filtering
from Point_cloud_DTM_filtering import *



from SBL import SBL_matplotlib
from SBL_matplotlib import *

from SBL import SVM_cluster_challenger
from SVM_cluster_challenger import *

from SBL import SESC
from SESC import *

from SBL import SESC_tools
from SESC_tools import *

from SBL import SESC_BIC_analysis
from SESC_BIC_analysis import *


# Statistics collected for a cluster
#i################################################################################
class Cluster_stats:
    def __init__(self, cid, fname, dname, data):
        self.cid = cid          # cluster id / name
        self.data = data
        (self.n, self.d) = data.shape

        self.dname = dname
        self.fname = fname


        self.dtm_min = -1; self.dtm_med = -1; self.dtm_max = -1
        self.dtm_fpath = None

        self.pca_com = None
        self.pca = None
        self.pca_fpath= None

        self.sesc_dim = None; self.sesc_r2 = None
        self.bic_fpath = None

        self.gap_span_ratio = None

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

    def set_dtm(self, dtm_min, dtm_med, dtm_max, dtm_fpath):
        self.dtm_min = dtm_min; self.dtm_med = dtm_med; self.dtm_max = dtm_max
        self.dtm_fpath = dtm_fpath

    def set_pca(self, pca_com, pca_dim, pca, pca_fpath):
        self.pca_com = pca_com
        self.pca_dim = pca_dim
        self.pca = pca
        self.pca_fpath= pca_fpath

    def set_sesc(self, dim, r2, bic_fpath):
        self.sesc_dim = dim
        self.sesc_r2 = r2
        self.bic_fpath = bic_fpath

    def set_gap_span_ratio(self, ratio):
        self.gap_span_ratio = ratio

    def get_fname(self, fpath, dname=None):
        if dname is not None:
            return "%s/%s" % (dname, os.path.split(fpath)[1])
        else:
            return os.path.split(fpath)[1]


    def tex_fig_cluster(self, dname=None):
        dtm = self.get_fname(self.dtm_fpath)
        pca = self.get_fname(self.pca_fpath)
        bic = None
        if self.bic_fpath is not None:
            bic = self.get_fname(self.fic_fpath)

        tex = SBL_pytools_latex.tex_fig_begin()
        tex +=  "\\begin{center}\n"
        tex +=  "\\begin{tabular}{cc}\n"
        tex += "\\includegraphics[width=0.4\\textwidth]{%s} & \\includegraphics[width=0.4\\textwidth]{%s}\n" % (dtm,pca)
        if bic is not None:
            tex += "\\\\"
            tex += "\\includegraphics[width=0.4\\textwidth]{%s}\\\\\n" % bic
        tex += "\\end{tabular}\n"
        tex += "\\end{center}\n"
        caption = "Cluster %d" % self.cid
        tex += SBL_pytools_latex.tex_fig_end(caption)
        return tex


# Statistics collected for a cluster
#i################################################################################
class Cluster_analysis_params:
    def __init__(self, odname, pca_explained_var=-1, sesc_mu=0.3, sesc_sigma=0.9, sesc_bic=False, verbose_level=0):
        self.odname = odname

        # PCA
        self.nng_k = 40
        self.pca_explained_var = pca_explained_var

        # SESC
        self.sesc_mu = sesc_mu
        self.sesc_eta = sesc_sigma
        self.sesc_bic = sesc_bic

        # SVM
        self.SVM_C = 1000

        self.verbose_level = verbose_level
        self.view = False
# Main
#i################################################################################
class Cluster_analysis:

    # DTM transform
    #i################################################################################
    @staticmethod
    def ana_dtm(cstats, params):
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
    def ana_pca_scree_plot(cstats, params):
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
        plt.close()

        cstats.set_pca(pca_com, pca_dim, pca, ofpath)

    # SESC
    #i################################################################################
    @staticmethod
    def ana_sesc(cstats, params):
        if params.verbose_level:
            msg = "+++ SESC params are: explained variance: %.2f mu:%.2f eta:%.2f" % (params.pca_explained_var, params.sesc_mu, params.sesc_eta)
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

        sesc = SESC(center, directions, sqradius, "bfgs", params.sesc_mu, params.sesc_eta)
        sesc.fit_simple(cstats.data)
        dim = sesc.get_dim()
        r2 = sesc.get_sqradius()

        # todo
        if params.sesc_bic:
            bic_ana = BIC_analysis(odir=params.odname, verbose_level=params.verbose_level)
            bic_ofpath = bic_ana.analyse_cluster(cstats.cid, sesc, cstats.data)
        else:
            bic_ofpath = None
        cstats.set_sesc(dim, r2, bic_ofpath)

    # Split challenge
    #i################################################################################
    @staticmethod
    def ana_split_challenge(cstats, params):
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
        Cluster_analysis.ana_dtm(cstats, params)
        Cluster_analysis.ana_pca_scree_plot(cstats, params)
        Cluster_analysis.ana_sesc(cstats, params)
        Cluster_analysis.ana_split_challenge(cstats, params)
        return cstats

        # if "dtm" in self.options.modes or "all" in self.options.modes:
        #     self.ana_dtm(data)
        # if "pca" in self.options.modes  or "all" in self.options.modes:
        #     self.ana_pca_scree_plot(data)
        # if "sesc" in self.options.modes  or "all" in self.options.modes:
        #     self.ana_sesc(data)
        # if "cha" in self.options.modes  or "all" in self.options.modes:
        #     self.ana_split_challenge(data)
