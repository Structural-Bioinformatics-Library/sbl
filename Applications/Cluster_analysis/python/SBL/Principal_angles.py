import math
import sys
import numpy as np
import matplotlib.pyplot as plt
import pdb
from sklearn.decomposition import PCA as SklearnPCA

class Principal_angles:
    def __init__(self, cid1, pca1: SklearnPCA, cid2, pca2: SklearnPCA, dname, view=False):
        assert(isinstance(pca1, SklearnPCA)); assert(isinstance(pca2, SklearnPCA))

        self.grassmann_distance = -1
        self.plot = self.compute_principal_angles(cid1, cid2, pca1, pca2, dname, view)

    # NB: the transpose of the PCA matrices are supposed to define orthonormal bases. See Golub's book
    def compute_principal_angles(self, cid1, cid2, pca1, pca2, dname, view):
        assert(isinstance(pca1, SklearnPCA)); assert(isinstance(pca2, SklearnPCA))

        (n1,d1) = pca1.components_.shape # ppal directions as rows
        (n2,d2) = pca2.components_.shape # ppal directions as rows
        assert(d1==d2)
        min_kl = min(n1, n2)
        # print("Computing principal angles for ", pca1.components_.shape, pca2.components_.shape)

        # formt he n1 x n2 matrix and compute SVD
        p = np.matmul(pca1.components_ , np.transpose(pca2.components_))
        p = np.clip(p, -1, 1) # handle numerical errors: enries is -1..1
        U, S, Vh = np.linalg.svd(p)
        # make sure values are in descending  order
        assert( np.all(S[:-1] >= S[1:]) )# S[:-1]: all values but last; S[1:] : all but first

        s = len(S);  assert(s == min(n1, n2))
        max_min = max(n1, n2) - min(n1, n2)
        # print(cid1, cid2, s, min(n1,n2), max(n1, n2), max_min);

        # print("singular values ", S)
        angles = np.array([np.arccos(s) for s in S])
        self.grassmann_premetric = math.sqrt( np.sum(np.square(angles)) )
        assert(not math.isnan(self.grassmann_premetric))

        self.grassmann_distance = self.grassmann_premetric + max_min*math.pi/2.
        assert(not math.isnan(self.grassmann_distance))

        ofname = "%s/ppal-angles-%s-%s.png" % (dname, cid1, cid2)
        tit = "Clusters %d and %d: principal angles" % (cid1, cid2)
        plt.title(tit)
        plt.hist(angles, bins=10)
        plt.savefig(ofname)
        if view:
            plt.show()
        plt.close()
        return ofname

    def get_plot(self):
        return self.plot

    def get_grassmann_distance(self):
        return self.grassmann_distance

    def get_grassmann_premetric(self):
        return self.grassmann_premetric
