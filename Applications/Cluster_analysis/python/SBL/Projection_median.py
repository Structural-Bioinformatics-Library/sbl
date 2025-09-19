import numpy as np
import pdb
from multiprocess import Pool
import multiprocessing

from SBL import Parallel_execute as PE
#from Parallel_execute import *

# Utils
#i################################################################################
class PM_utils:
    # generate a random vector from a normal distribution and normalize it
    @staticmethod
    def random_unit_vector(d):
        vec = np.random.randn(d)
        unit_vec = vec / np.linalg.norm(vec)
        return unit_vec

    # NB: pair \eqdef (projection of a point along a random direction, index of the projected point)
    @staticmethod
    def median_of_pairs(pairs):
        # sort the list of pairs based on the 'value' component
        sorted_pairs = sorted(pairs, key=lambda x: x[0])

        # compute the median
        n = len(sorted_pairs)
        if n % 2 == 1:
            # idd num of elements: middle one
            return sorted_pairs[n // 2]
        else:
            # even num of elements: lower middle one
            # NB: for the value, the average would do too
            return sorted_pairs[n // 2 - 1]

    @staticmethod
    def one_projection(X):
        (n,d) = X.shape
        u = PM_utils.random_unit_vector(d)
        # project all point along the random direction u
        proj =  X @ u # or np.dot(matrix, vector) # or matrix @ vector
        pairs = [(proj[i], i) for i in range(0,n)]
        return PM_utils.median_of_pairs(pairs)

# The projection median class: implementation of the randomized algos from
# Durocher, S., Leblanc, A., & Skala, M. (2017).
# The projection median as a weighted average.
# Journal of Computational Geometry, 8(1), 78-104.
#i################################################################################
class Projection_median:

    def __init__(self, X, eps):
        self.m_data = X
        self.m_eps = eps
        self.m_m = 0

        # info computed
        self._m_proj_median = None
        self.m_sum_of_distances = None

    def get_projection_median(self):
        return self.m_proj_median

    def get_sum_of_distances(self):
        return self.m_sum_of_distances

    def run(self, parallel=True):
        self.weighted_sum__algo2(parallel)


    # Computes the projection median as a weighted sum of the data point themselves
    def weighted_sum__algo2(self, parallel=True):
        (n,d) = self.m_data.shape
        self.m_m = int(min(d+np.log(n)/(self.m_eps**2), n/self.m_eps**2))

        msg = "\n=== Projection median with eps=%.2f for data of shape %d,%d requires %.2e directions" % \
            (self.m_eps, n,d, self.m_m)
        print(msg)

        counts = np.zeros(n) # number of times a sample point is the median

        # an individual calculation returns a pair corresponding to a projection median
        # that is (projection along the random direction, index of the projected point defining the median for that direction)
        if parallel:
            data_copies = [self.m_data for i in range(0, self.m_m)]
            pool = multiprocessing.Pool()  # Create a multiprocessing Pool
            pms  = pool.map(PM_utils.one_projection, data_copies)
            for pm in pms:
                counts[ pm[1] ] += 1
        else:
            for i in range(0, self.m_m):
                pm = PM_utils.one_projection(self.m_data)
                counts[ pm[1] ] += 1 # increase the count of the point defining the median

        # normalize the counts
        counts = counts * 1/self.m_m

        # compute the weighted sum
        # Multiply each row of the matrix by the corresponding entry in C
        # NB:  C[:, np.newaxis] reshapes the vector into a matrix n x 1
        result = self.m_data * counts[:, np.newaxis]  # Broadcasting the C vector over rows

        # add up weighted points
        self.m_proj_median = np.sum(result, axis = 0)
        #print("Projection median is ", self.m_proj_median)

        # finally, compute the sum of distances to the data points
        sq_distances = np.sum(np.square(self.m_data - self.m_proj_median), axis=1)
        distances = np.sqrt(sq_distances)
        self.m_sum_of_distances = np.sum(distances)
        #print(sq_distances, self.m_sum_of_distances)
        msg = "* Sum of distances to the median/Weber point computed with %.2e directions is %.2f" % (self.m_m, self.m_sum_of_distances)
        print(msg)
    # the median should be the center point in the cube
    def test(self):
       self.m_data = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0], [0, 1, 1],
                             [1, 0, 0], [1, 0, 1], [1, 1, 0], [1, 1, 1],
                               [0.5, 0.5, 0.5]])
       self.weighted_sum__algo2()
