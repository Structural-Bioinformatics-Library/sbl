import sys
import pdb
import numpy as np
import itertools
import time

from tqdm import tqdm
from scipy.optimize import minimize

from SBL.Params_base import *

#i################################################################################
##\sbl_add_package_main_class{Cluster_spherical, SBL::SESC_solver_approx_linspace::Stats_SESC_approx,
##  Long: this class bla bla, and also bla bla
##  Short: this class bla bla, and also bla bla
## }
#i################################################################################
class Stats_SESC_approx:
    def __init__(self):

        self.m_squared_radius = None
        self.m_opt = None # the optimum found
        self.m_opt_value = None
        self.m_time = None

    def get_center(self):
        return self.m_opt
    def get_R2(self):
        return self.m_squared_radius
    def get_value(self):
        return self.m_opt_value
    def get_time(self):
        return self.m_time

#i################################################################################
##\sbl_add_package_main_class{Cluster_spherical, SBL::SESC_solver_approx_linspace::Solver_approx_linspace,
##  Long: this class bla bla, and also bla bla
##  Short: this class bla bla, and also bla bla
## }
#i################################################################################
class Solver_approx_linspace:
    def __init__(self, eta,  params_interaction, num_points):
        self.m_params_int = params_interaction
        self._eta = eta
        self.m_num_points = num_points if num_points is not None else 5
        self.m_sc_stats = Stats_SESC_approx()

    def get_stats(self):
        return self.m_sc_stats


    def __call__   (self,  projected_data):
        """Grid based sampler for the global min
        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
        RETURNS :
            None
        """
        (n, d) = np.shape(projected_data)

        barycenter = np.mean(projected_data, axis = 0)

        # objective function to minimize
        def objective_function(new_center):
            sigma2 = 0
            for i in range(n):
                sigma2 += np.linalg.norm(projected_data[i]-new_center)**2
            sigma2 = sigma2 / (n - 1)

            # while here: set squared radius
            self.m_squared_radius = self._eta * sigma2

            res=0
            for i in range(n):
                res += max(0, np.linalg.norm(projected_data[i]-new_center)**2 - self._eta*sigma2)
            return res

        num_points_total = self.m_num_points**d
        msg = "* Solver via grid approx on grid of size %d and num pts %d" % (self.m_num_points, num_points_total)
        self.m_params_int.write(msg)

        # Compute bounding box
        mins = projected_data.min(axis=0)
        maxs = projected_data.max(axis=0)
        diam = np.linalg.norm(mins-maxs)

        msg = "Mins:"+str(mins); self.m_params_int.write(msg)
        msg = "Maxs:"+str(maxs); self.m_params_int.write(msg)
        msg = "Diameter:"+str(diam); self.m_params_int.write(msg)

        # Build grid for each dimension
        axes = [np.linspace(mins[i], maxs[i], self.m_num_points) for i in range(d)]
        # mesh = np.meshgrid(*axes, indexing='ij')
        # points = np.stack([m.ravel() for m in mesh], axis=-1)  # shape: (num_points**d, d)
        # values = np.array([objective_function(x) for x in points])
        # min_idx = np.argmin(values)
        # self.m_sc_stats.m_opt = points[min_idx]
        # self.m_sc_stats.opt_value = values[min_idx]

        min_val = np.inf
        min_x = None
        #for coords in itertools.product(*axes):
        start = time.perf_counter()
        for coords in tqdm(itertools.product(*axes), total=num_points_total, desc="Evaluating grid"):
            val = objective_function(np.array(coords))
            if val < min_val:
                min_val = val
                min_x = np.array(coords)
        stop = time.perf_counter()

        self.m_sc_stats.m_opt = min_x
        self.m_sc_stats.opt_value = min_val
        self.m_sc_stats.m_time = stop-start
        return self.m_sc_stats.m_opt
