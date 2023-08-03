import numpy as np
from scipy.optimize import minimize

# the former fit_center function
class Solver_robust:
    def __init__(self, eta):
        self._eta = eta

    def __call__   (self,  projected_data, istart, istop):
        """Robust minimization using the gray box technique based on algorithmic differentiation

        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
            istart (int) : first index to consider
            istop (int) : last index to consider (excluded)

        RETURNS :
            None
        center: np.array
        """

        # work with coordinates in the orthonormal basis self._dir
        # n = len(projected_data)
        (n, d) = np.shape(projected_data)

        barycenter = np.mean(projected_data, axis = 0)
        q = 1

        # algorithmic derivative of the objective function
        def objective_function_der(step):
            der = 0
            sigma2 = 0
            dsigma2 = 0
            for i in range(n):
                sigma2 += np.linalg.norm(projected_data[i]-barycenter)**2
                dsigma2 += 2*np.dot(barycenter - projected_data[i],step)
            sigma2 = sigma2 / (n - 1)
            dsigma2 = dsigma2 / (n - 1)
            for i in range (n):
                v = np.linalg.norm(projected_data[i]-barycenter)**2 - self._eta*sigma2
                dv = 2*np.dot(barycenter - projected_data[i],step) - self._eta*dsigma2
                der += (dv + abs(v+dv) - abs(v))
            der = der / 2
            return der + q*(np.linalg.norm(step)**2)/2

        # the objective function
        def objective_function(new_center):
            sigma2 = 0
            for i in range(n):
                sigma2 += np.linalg.norm(projected_data[i]-new_center)**2
            sigma2 = sigma2 / (n - 1)
            res=0
            for i in range(n):
                res += max(0, np.linalg.norm(projected_data[i]-new_center)**2 - self._eta*sigma2)
            return res

        # the algorithmic differentiation approach
        iterations = 100
        for i in range (iterations):
            opt = minimize(objective_function_der,np.zeros(barycenter.shape)) # minimise local linear estimate with quadratic error
            dx = opt.x
            if np.linalg.norm(dx) == 0:
                break # already attained the minima
            if objective_function(barycenter + dx) < objective_function(barycenter):
                barycenter += dx # update if the new point is better
            # update the quadratic error coefficient
            q = max(q,2*(objective_function(barycenter + dx) - objective_function(barycenter) - objective_function_der(dx))/np.linalg.norm(dx)**2)

        ## formerly in sesc.py
        ## xfc self.set_center(self._lifted_point(barycenter))
        ## xfc self._update_radius(data,istart,istop)
        return  barycenter
