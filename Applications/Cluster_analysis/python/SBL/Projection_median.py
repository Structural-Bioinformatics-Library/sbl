import sys
import numpy as np
import pdb
from multiprocess import Pool
import multiprocessing

from SBL.Params_cmdl_handler import *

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
# class Projection_median_params(Cluster_id):
class Params_projection_median(Params_IO):

    def __init__(self, fpath, iodir):
        super().__init__(fpath, iodir)
        self.m_params_int = None

    def set_params_projection_median(self, pm_eps=0.01):
        self.pm_eps = pm_eps

    def set_params_interaction(self, params_int):
        self.m_params_int = params_int
    def get_params_interaction(self):
        return self.m_params_int

#class Projection_median_stats(Cluster_id):
class Stats_projection_median:

    def __init__(self):
        self.projection_median = None
        self.projection_median_sum_dists = None

    def get_projection_median(self):
        return self.projection_median
    def set_projection_median(self, median, sum_dists):
        self.projection_median = median
        self.projection_median_sum_dists = sum_dists
    def get_projection_median_sum_dists(self):
        return self.projection_median_sum_dists

#
#i################################################################################
class Projection_median:
    def __init__(self, X, eps, out=sys.stdout):
        self.m_out = out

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
        msg = msg if self.m_out is sys.stdout else msg+"\n"
        self.m_out.write(msg)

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
        #self.m_out.write("Projection median is ", self.m_proj_median)

        # finally, compute the sum of distances to the data points
        sq_distances = np.sum(np.square(self.m_data - self.m_proj_median), axis=1)
        distances = np.sqrt(sq_distances)
        self.m_sum_of_distances = np.sum(distances)
        #self.m_out.write(sq_distances, self.m_sum_of_distances)
        msg = "* Sum of distances to the median/Weber point computed with %.2e directions is %.2f" % (self.m_m, self.m_sum_of_distances)
        msg = msg if self.m_out is sys.stdout else msg+"\n"
        self.m_out.write(msg)
    # the median should be the center point in the cube
    def test(self):
       self.m_data = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0], [0, 1, 1],
                             [1, 0, 0], [1, 0, 1], [1, 1, 0], [1, 1, 1],
                               [0.5, 0.5, 0.5]])
       self.weighted_sum__algo2()


    # Projection median
    #i################################################################################
    @staticmethod
    def analysis_projection_median(params_run):
        params_int = params_run.get_params_interaction()
        if params_int.get_vb():
            msg = "Computing the projection median..."
            params_int.write(msg)

        params_int = params_run.get_params_interaction()
        data =   np.loadtxt(params_run.get_ifpath())

        pm = Projection_median(data, params_run.pm_eps, params_int)
        pm.run(False)

        stats = Stats_projection_median()
        stats.set_projection_median( pm.get_projection_median(), pm.get_sum_of_distances() )
        return stats
