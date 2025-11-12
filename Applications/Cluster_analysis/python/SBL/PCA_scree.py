import pdb
import numpy as np
import math
import re

import matplotlib.pyplot as plt

from sklearn.decomposition import PCA as SklearnPCA

from SBL.Params_cmdl_handler import *

class Params_PCA(Params_IO):
    def __init__(self, fpath, odpath):
        super().__init__(fpath, odpath)

        # PCA
        self.nng_k = None
        self.pca_explained_var = None
        self.m_params_int = None

    def set_params_PCA(self, pca_nng_k = 20, pca_explained_var=-1):
        self.nng_k = pca_nng_k
        self.pca_explained_var = pca_explained_var
    def set_params_interaction(self, params_int):
        self.m_params_int = params_int
    def get_params_interaction(self):
        return self.m_params_int

class Stats_PCA:
    def __init__(self):
        self.PCA_com = None
        self.PCA_dim = None
        self.pca = None
        self.PCA_fpath = None

    def set_pca(self, n, d, pca_com, pca_dim, pca, pca_fpath):
        self.n = n
        self.d = d
        self.PCA_com = pca_com
        self.PCA_dim = pca_dim
        self.pca = pca
        self.PCA_fpath= pca_fpath

    def get_n(self):
        return self.n
    def get_d(self):
        return self.d
    def get_PCA_dim(self):
        return self.PCA_dim
    def get_PCA_fpath(self):
        return self.PCA_fpath
    def get_PCA_COM(self):
        return self.PCA_com
class PCA_scree:

    # PCA and scree plot
    # https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.PCA.html
    #i################################################################################
    @staticmethod
    def analysis_PCA_scree_plot(params_run):
        params_int = params_run.get_params_interaction()
        data =   np.loadtxt(params_run.get_ifpath())
        (n,d) = data.shape
        pca_com = np.mean(data, axis=0)
        X_centered = data - pca_com
        if params_run.pca_explained_var>0 and params_run.pca_explained_var<1:
            pca = SklearnPCA(n_components=params_run.pca_explained_var, svd_solver='full') # 'mle')
        else:
            pca = SklearnPCA(svd_solver='full') # 'mle')
        pca.fit(X_centered)
        explained_variance_ratio = pca.explained_variance_ratio_
        pca_dim = explained_variance_ratio.shape[0] # num directions needed to explain the variance
        plt.figure(figsize=(10, 6))
        plt.plot(np.arange(1, len(explained_variance_ratio) + 1), explained_variance_ratio, 'o-', linewidth=2, color='b')
        plt.xlabel('Principal Component')
        plt.ylabel('Explained Variance Ratio')
        msg = "PCA scree plot, cluster %s: n=%d,  explained var=%.2f" % \
            (params_run.get_ifname(), n, params_run.pca_explained_var); plt.title(msg)

        plt.xticks(np.arange(1, len(explained_variance_ratio) + 1))
        plt.grid()

        if params_int.get_viewflag():
            plt.show()
        if re.match(r".txt$", params_run.get_ifname()):
            ofpath  = "%s/%s" % (params_run.get_odpath(), re.sub(r"\.txt", "-pca-screeplot.png", params_run.get_ifname()))
        else:
             ofpath  = "%s/%s-pca-screeplot.png" % (params_run.get_odpath(), params_run.get_ifname())
        plt.savefig(ofpath)

        msg = "\n=== PCA scree plot"; params_int.write(msg)
        msg = "* Dumped " + ofpath;   params_int.write(msg)

        plt.close()

        stats = Stats_PCA()
        stats.set_pca(n, d, pca_com, pca_dim, pca, ofpath)
        return stats
