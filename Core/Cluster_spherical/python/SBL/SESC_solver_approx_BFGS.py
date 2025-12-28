import pdb
import numpy as np
import time
from scipy.optimize import minimize

from SBL.Params_base import *

#i################################################################################
##\sbl_add_package_main_class{Cluster_spherical, SBL::SESC_solver_approx_BFGS::SESC_stats_BFGS,
##  Long: this class bla bla, and also bla bla
##  Short: this class bla bla, and also bla bla
##
## }
#i################################################################################
class SESC_stats_BFGS:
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
##\sbl_add_package_main_class{Cluster_spherical, SBL::SESC_solver_approx_BFGS::SESC_solver_BFGS,
##  Long: this class bla bla, and also bla bla
##  Short: this class bla bla, and also bla bla
##
## }
#i################################################################################
class SESC_solver_BFGS:
    def __init__(self, eta, method):
        self._eta = eta
        self.m_bfgs = method
        # imposed by scipy
        if self.m_bfgs == "lbfgs" or self.m_bfgs == "LBFGS":
            self.m_bfgs = "L-BFGS-B"

        self.m_sc_stats = Stats_SESC_BFGS()

    def get_stats(self):
        return self.m_sc_stats

    def get_R2(self):
        assert(self.m_sc_stats.m_squared_radius is not None)
        return self.m_sc_stats.m_squared_radius
    def get_center(self):
        assert(self.m_sc_stats.m_opt is not None)
        return self.m_sc_stats.m_opt
    def get_value(self):
        assert(self.m_sc_stats.m_opt_value is not None)
        return self.m_sc_stats.m_opt_value

    def __call__   (self,  projected_data):
        """BFGS minmization technique is used to optimize the cluster parameters

        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space

        RETURNS :
            None
        """
        (n, d) = np.shape(projected_data)



        # objective function to minimize
        def objective_function(new_center):
            sigma2 = 0
            for i in range(n):
                sigma2 += np.linalg.norm(projected_data[i]-new_center)**2
            sigma2 = sigma2 / (n - 1)

            # while here: set squared radius
            self.m_sc_stats.m_squared_radius = self._eta * sigma2

            res=0
            for i in range(n):
                res += max(0, np.linalg.norm(projected_data[i]-new_center)**2 - self._eta*sigma2)
            return res



        # minimization
        # default method is BFGS # cannot be improve with gradient / Hessian expression since it is not differentiable on the boudaries of the sink regions
        barycenter = np.mean(projected_data, axis = 0)

        start = time.perf_counter()
        opt = minimize(objective_function, barycenter, method = self.m_bfgs) # 'bfgs')
        stop = time.perf_counter()

        self.m_sc_stats.m_opt = opt.x
        self.m_sc_stats.m_opt_value = objective_function(opt.x)
        self.m_sc_stats.m_time = stop-start
        return opt.x
