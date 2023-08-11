import numpy as np 
from scipy.optimize import minimize

# the former fit_center function
class Solver_bfgs:
    def __init__(self, eta):
        self._eta = eta

    def __call__   (self,  projected_data, istart, istop):
        """BFGS minmization technique is used to optimize the cluster parameters

        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
            istart (int) : first index to consider
            istop (int) : last index to consider (excluded)

        RETURNS :
            None
        center: np.array
        """
        (n, d) = np.shape(projected_data)

        barycenter = np.mean(projected_data, axis = 0)

        # objective function to minimize
        def objective_function(new_center):
            sigma2 = 0
            for i in range(n):
                sigma2 += np.linalg.norm(projected_data[i]-new_center)**2
            sigma2 = sigma2 / (n - 1)
            res=0
            for i in range(n):
                res += max(0, np.linalg.norm(projected_data[i]-new_center)**2 - self._eta*sigma2)
            return res

        # minimization
        opt = minimize(objective_function, barycenter, method = 'bfgs') # default method is BFGS # cannot be improve with gradient / Hessian expression since it is not differentiable on the boudaries of the sink regions
        return opt.x