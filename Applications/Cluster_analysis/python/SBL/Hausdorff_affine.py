
import math
import sys
import numpy as np
import matplotlib.pyplot as plt
import pdb
from sklearn.decomposition import PCA as SklearnPCA

class Hausdorff_affine:
    def __init__(self, cid1, X1, pca1: SklearnPCA, cid2, X2, pca2: SklearnPCA, p=2, mode="vector"):
        assert(isinstance(pca1, SklearnPCA)); assert(isinstance(pca2, SklearnPCA))

        assert(mode == "vector" or mode == "affine")
        self.mode = mode
        self.p_Lp = p # for Lp
        print("Computing Hausdorf affine with p=", self.p_Lp)
        if self.mode == "affine":
            X1_com = np.mean(X1, axis=0)
            X2_com = np.mean(X2, axis=0)
        else:
            X1_com = None
            X2_com = None

        self.dist_infty = 0
        self.dist_Lp = 0

        self.compute_distances(X1, X1_com, pca1.components_.T, X2, X2_com, pca2.components_.T)

    # obasis: orthonormal_basis of the vector space: shape is (d,d1) with d1 the num of orthogonal vector
    def compute_distance_one_sided(self, X, Y_com, Y_obasis):
        (n,d) = X.shape

        dist_infty = 0
        dist_Lp = 0

        for i in range(0, n):
            point = X[i,:] # flat array (d,)
            if Y_com is None: # vector mode
                vec = point
            else:             # affine mode
                vec = point - Y_com

            # Project the vector onto the affine space. with d1 the dim of the vector space
            # (d,d1)x(d1,d)x(d,1) yields a (d,) flat array: pt in the ambient space
            v_proj = Y_obasis @ (Y_obasis.T @ vec.T) # flat array (d,)
            v_ortho = vec-v_proj
            # Compute the distance
            d = np.linalg.norm(v_ortho)
            if d > dist_infty:
                dist_infty = d
            dist_Lp += pow(d, self.p_Lp)
        return (dist_infty, pow(dist_Lp/n, 1/self.p_Lp))

    def compute_distances(self, X1, X1_com, X1_obasis, X2, X2_com, X2_obasis):
        # project X1 onto the basis of X2
        (dist_12_infty, dist_12_Lp) = self.compute_distance_one_sided(X1, X2_com, X2_obasis)
        # project X2 onto the basis of X1
        (dist_21_infty, dist_21_Lp) = self.compute_distance_one_sided(X2, X1_com, X1_obasis)

        self.dist_infty = max(dist_12_infty, dist_21_infty)
        self.dist_Lp    = max(dist_12_Lp,    dist_21_Lp)

    def get_distance_Hausdorff_affine(self):
        return self.dist_infty
    def get_distance_mean_Hausdorff_affine(self):
        return self.dist_Lp
