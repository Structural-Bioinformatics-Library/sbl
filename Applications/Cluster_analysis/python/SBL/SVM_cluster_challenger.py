import math
import numpy as np
import random
import pdb
import os
from datetime import datetime

import statistics
import matplotlib.pyplot as plt

from sklearn import svm
from sklearn.cluster import KMeans
from sklearn.inspection import DecisionBoundaryDisplay

from SBL.Params_cmdl_handler import *

# SVM
# https://scikit-learn.org/stable/auto_examples/svm/plot_separating_hyperplane.html
# X: points: y: labels
#i################################################################################
class Params_SVM(Params_IO):
    def __init__(self, fpath, iodir):
        super().__init__(fpath, iodir)

        self.SVM_C = None
        self.m_params_int = None

    def set_params_SVM(self, C=1000):
        self.SVM_C = C
    def set_params_interaction(self, params_int):
        self.m_params_int = params_int
    def get_params_interaction(self):
        return self.m_params_int

class SVM_split_stats:
    def __init__(self):
        self.gap_span_ratio = None

    def set_gap_span_ratio(self, ratio):
        self.gap_span_ratio = ratio
    def get_gap_span_ratio(self):
        return self.gap_span_ratio

class SVM_cluster_challenger:

    def __init__(self, X, y, C=None, verbose_level=0):
        self._X = X
        self._y = y
        self._clf = None
        self._diam = None
        self._diam_sum = None
        self._gap_width = None
        self.in_class0 = None
        self.in_class1 = None
        self._verbose_level = verbose_level

        # regularization param: C=1000:none; C small (<1): outliers allowed, larger margin
        if C is None:
            self.C = 1000
        else:
            self.C = C
        self.separation_gap_via_svm()

    def get_in_class0(self):
        return  self.in_class0
    def get_in_class1(self):
        return  self.in_class1

    def get_gap_diam(self):
        return (self._diam, self._diam_sum, self._gap_width)

    def get_svm_model(self):
        return self._clf

    def get_unit_normal_vector(self):
        norm =  np.linalg.norm(self._clf.coef_[0])
        return self._clf.coef_[0]/norm

    def get_normalized_bias(self):
        norm =  np.linalg.norm(self._clf.coef_[0])
        return self._clf.intercept_[0]/norm

    def project_data_points_onto_hyperplane(self):
        return SESC_tools.project_points_onto_hyperplane(self._X, self.get_unit_normal_vector(), self.get_normalized_bias())

    # Fit an SVM model and estimate the separation gap
    def separation_gap_via_svm(self):
        # fit the model, don't regularize for illustration purposes
        # NB: small value would be C=0.01
        self._clf = svm.SVC(kernel="linear", C=self.C)
        if self._verbose_level >= 2:
            print("Running SVM calculation with regularization C ", self.C)

        self._clf.fit(self._X, self._y)

        # support vectors
        sv0 = self._clf.support_vectors_[:, 0],
        sv1 = self._clf.support_vectors_[:, 1],

        # Extract normal vector and intercept/bias
        normal_vector = self.get_unit_normal_vector() # self._clf.coef_[0]   # shape is (d,)
        intercept     = self.get_normalized_bias()    # self._clf.intercept_[0] # float

        # Print normal_vector and intercept
        #print("Normal_Vector and its norm:", normal_vector, np.linalg.norm(normal_vector))
        #print("Intercept:", intercept)

        # Equation of the separating hyperplane
        #print("Equation of the separating hyperplane:")
        #print(" ".join(f"{normal_vector[i]}*x{i+1}" for i in range(len(normal_vector))), "+", intercept, "= 0")

        # Compute signed distances from hyperplane
        distances = self._clf.decision_function(self._X)
        # Get absolute distances for each class
        self.in_class0 = self._y == 0 # flat array of True/False
        self.in_class1 = self._y == 1 # ditto
        self.class_0_distances = distances[ self.in_class0 ]
        self.class_1_distances = distances[ self.in_class1 ]

        # Intervals of distances  for the 2 classes
        if self.class_0_distances[0] >= 0:
            dplus = self.class_0_distances; dminus = self.class_1_distances
        else:
            dplus = self.class_1_distances; dminus = self.class_0_distances
        self._diam = max(dplus)-min(dminus)

        #diam = SESC_tools.estimate_diameter(X)
        #print("Diam estim ",diam)

        # Span/extent of projections along the normal vector
        span0  =  max(self.class_0_distances ) - min(self.class_0_distances)
        span1  =  max(self.class_1_distances ) - min(self.class_1_distances)
        self._diam_sum = span0+span1

        # Compute width of separation
        self._gap_width = 2 * min( abs(self.class_0_distances).min(), abs(self.class_1_distances).min() )
        #print("Span_ave gap:", self._diam_sum, self._gap_width)

    def plot_svm_separator(self):
        # concatenate data points and data points projected onto the hyperplane
        #Xp = SESC_tools.project_points_onto_hyperplane(self._X, self.get_unit_normal_vector(), self.get_normalized_bias())
        #XXp = np.concatenate( (self._X,Xp), axis=0)
        #yyp =  np.concatenate( (self._y, self._y), axis=0)
        n0 = self.class_0_distances.shape[0]; n1 = self.class_1_distances.shape[0]
        pts =       [(self.class_0_distances[i], 0) for i in range(n0)]
        pts.extend( [(self.class_1_distances[i], 0) for i in range(n1)] )
        XXp = np.array(pts)
        yyp = np.array( np.concatenate((np.zeros(n0), np.ones(n1))) )

        # collect the first 2 coordinates
        # todo: pass them
        #plt.scatter(X[:, 0], X[:, 1], c=y, s=30, cmap=plt.cm.Paired)
        plt.scatter(XXp[:, 0], XXp[:, 1], c=yyp, s=30, cmap=plt.cm.Paired)

        # plot the decision function
        ax = plt.gca()

        if self._X.shape[1] == 2:
            DecisionBoundaryDisplay.from_estimator(
                self._clf,
                self._X,
                plot_method="contour",
                colors="k",
                levels=[-1, 0, 1],
                alpha=0.5,
                linestyles=["--", "-", "--"],
                ax=ax,
            )

        # plot support vectors
        ax.scatter(
            self._clf.support_vectors_[:, 0],
            self._clf.support_vectors_[:, 1],
            s=100,
            linewidth=1,
            facecolors="none",
            edgecolors="k",
        )
        plt.show(); plt.clf(); plt.close()







## 1 cluster challenge
#i################################################################################
class Cluster_challenger:
    def __init__(self, X, C=None, verbose_level=0):
        n = X.shape[0]
        if n == 0:
            raise RuntimeError("KMeans on dataset of 0 size attempted")
        self._X = X # data
        self._verbose_level = verbose_level

        # SVM regularization parameter
        if C is None:
            self.C = 1000
        else:
            self.C = C
        if self._verbose_level >= 2:
            print("Running SVM calculation with regularization C ", self.C)

        kmeans = KMeans(n_clusters=2, random_state=0, n_init="auto").fit(X)
        self._y = kmeans.labels_
        self._ilabels0 = np.where(self._y == 0)[0] # first cluster: indices in flat array
        self._ilabels1 = np.where(self._y == 1)[0] # second cluster: indices in flat array

        self._svm = SVM_cluster_challenger(X, self._y, self.C)
        (self._diam, self._diam_sum, self._gap) = self._svm.get_gap_diam()

        # cluster
        self._coeff = 0.1
        #well_separated = width> (span/5)
        self._msg = "gap %.2f / diam12 %.2f / diam1+diam2 %.2f / is_valid %s" % \
            (self._gap, self._diam, self._diam_sum, self.is_valid())
        #self._valid = not well_separated

    def get_clusters_indices_small_large(self):
        if self._ilabels0.shape[0] <= self._ilabels1.shape[0]:
            return (self._ilabels0, self._ilabels1)
        return (self._ilabels1, self._ilabels0)

    def get_label01_indices(self, label01):
        assert(label01 == 0 or label01 == 1)
        if label01 == 0:
            return self._ilabels0
        if label01 == 1:
            return self._ilabels1

    def get_gap_span_ratio(self):
        return  self._gap / self._diam

    def get_msg(self):
        return self._msg

    def is_valid(self, coeff=None):
        if coeff is None:
            return self._gap / self._diam <  self._coeff
        else:
            return self._gap / self._diam <  coeff

    def is_splitable(self, coeff=None):
        return not self.is_valid(coeff)

    def plot_separator(self):
        self._svm.plot_svm_separator()
    def plot_svm_separator(self):
        self._svm.plot_svm_separator()


## 2 clusters challenge
#i################################################################################
class Cluster_challenger_two:
    def __init__(self, X, Y):
        n = X.shape[0]; m = Y.shape[0]
        if n == 0 or m == 0:
            raise RuntimeError("Empty cluster(s)")

        self._X = np.concatenate( (X, Y), axis=0)
        self._y = np.array( [0]*n + [1]*m )

        self._ilabels0 = np.where(self._y == 0)[0] # first cluster
        self._ilabels1 = np.where(self._y == 1)[0] # second cluster

        self._svm = SVM_cluster_challenger(self._X, self._y)
        (self._diam, self._diam_sum, self._gap) = self._svm.get_gap_diam()

        # cluster
        self._coeff = 0.1
        #well_separated = width> (span/5)
        self._msg = "gap diam12 diam1+diam2 gap: %.2f %.2f %.2f %s" % \
            (self._gap, self._diam, self._diam_sum, self.is_valid())
        #self._valid = not well_separated

    def get_clusters_indices_small_large(self):
        if self._ilabels0.shape[0] <= self._ilabels1.shape[0]:
            return (self._ilabels0, self._ilabels1)
        return (self._ilabels1, self._ilabels0)

    def get_msg(self):
        return self._msg

    def is_valid(self, coeff=None):
        if coeff is None:
            return self._gap / self._diam <  self._coeff
        else:
            return self._gap / self._diam <  coeff

    def is_mergeable(self, coeff=None):
        return self.is_valid(coeff)

    def plot_separator(self):
        self._svm.plot_svm_separator()
    def plot_svm_separator(self):
        self._svm.plot_svm_separator()


    # Split challenge
    #i################################################################################
    @staticmethod
    def analysis_split_challenge(params_run):
        params_int = params_run.get_params_interaction()

        data =   np.loadtxt(params_run.get_ifpath())

        (n,d) = data.shape
        cha = Cluster_challenger(data, params_run.SVM_C)

        stats = SVM_split_stats()
        stats.set_gap_span_ratio( cha.get_gap_span_ratio() )

        #params_int.write("Is valid:", cha.is_valid())
        #params_int.write("Msg:", cha.get_msg())
        if params_int.get_viewflag():
            cha.plot_svm_separator()

        return stats
