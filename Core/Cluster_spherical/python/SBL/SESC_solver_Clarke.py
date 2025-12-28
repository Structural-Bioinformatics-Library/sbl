import sys
import pdb
import numpy as np
from scipy.optimize import minimize
import numpy as np
import matplotlib.pyplot as plt
import cvxpy as cp
from matplotlib import cm
from enum import Enum
from collections import Counter
import time

from SBL.Params_base import *
from SESC_tools import *

#Enum class for trajectory types
class Traj_type(Enum):
    TELEPORTATION = 1 # Is the min inside the current full dimensional cell
    LINEDESCENT = 2   # Traj along a segment
    SPHEREDESCENT = 3 # Traj in a cell of codim >= 1

class Indices:
    def __init__(self):
        self.m_I_plus = []
        self.m_I_zero = []
        self.m_I_minus = []
        self.m_I_plus_new = []
        self.m_I_zero_new = []
        self.m_I_minus_new = []

    def get_plus(self):
        return len(self.m_I_plus)
    def get_zero(self):
        return len(self.m_I_zero)
    def get_minus(self):
        return len(self.m_I_minus)

    def lengths(self):
        print(len(self.m_I_plus), len(self.m_I_zero), len(self.m_I_minus), "new", len(self.m_I_plus_new), len(self.m_I_zero_new), len(self.m_I_minus_new))

#i################################################################################
##\sbl_add_package_main_class{Cluster_spherical, SBL::SESC_solver_Clarke::SESC_stats_Clarke,
##  Long: this class bla bla, and also bla bla
##  Short: this class bla bla, and also bla bla
##
## }
#i################################################################################
class SESC_stats_Clarke: ## Stats_SESC_exact:
    def __init__(self):

        self.m_traj = [] #List of the points in the gradient descent.
        self.m_dim = [] #List of the dimension of the cell containing the point m_traj[i]
        self.m_traj_type = [] # One Traj_type tag per segment m_traj[i] and m_traj[i+1]
        self.m_F_traj = [] #List of the value of F at point m_traj[i]
        self.m_Izero_traj = [] #List of index I_zero at point m_traj[i]
        self.m_multiset_zerominus = Counter()  #Multiset containing the Izero, Iminus set at point m_traj[i], except the SphereDescent teleport one in case it happens.

        self.m_stepsize_traj=[]

        self.m_squared_radius = None
        self.m_opt = None # the optimum found
        self.m_opt_value = None
        self.m_num_outliers = None

        self.m_sanity = True
        self.m_converged = None
        self.m_traj_counts = None
        self.m_time = None

        self.m_cells_multiplicity_counts = None
        self.m_traj_ofpath = None

    def get_time(self):
        return self.m_time
    def is_sane(self):
        return self.m_sanity
    def has_converged(self):
        return self.m_converged
    def get_traj_counts(self):
        return self.m_traj_counts
    def get_cells_multiplicity_counts(self):
        return self.m_cells_multiplicity_counts

    def get_R2(self):
        return self.m_squared_radius
    def get_center(self):
        assert(len(self.m_traj)>0)
        return self.m_opt
    def get_value(self):
        return self.m_opt_value

    def set_traj_ofpath(self, ofname):
        self.m_traj_ofpath = ofname

    def get_num_outliers(self):
        return self.m_num_outliers
    def get_ave_outlier_cost(self):
        return self.m_opt_value/self.m_num_outliers

#i################################################################################
##\sbl_add_package_main_class{Cluster_spherical, SBL::SESC_solver_Clarke::SESC_solver_Clarke,
##  Long: this class bla bla, and also bla bla
##  Short: this class bla bla, and also bla bla
##
## }
#i################################################################################
class SESC_solver_Clarke:
    #def __init__(self, eta, scan_cells, params_interaction):
    def __init__(self, params_run):

        #self.m_params_int = params_interaction
        # self.m_scan_cells = scan_cells
        # self.m_eta = eta
        self.m_params_run = params_run
        self.m_eta        = params_run.get_eta()
        self.m_scan_cells = params_run.get_scan_cells()

        self.m_data = None # set in __call()__
        self.m_bar_points = None #set in __call()__

        self.m_C = None #set in __call()__
        self.m_R = None  #set in __call()__
        self.m_tol = 1e-11
        self.m_sanity_tol = 1e-4
        self.m_num_iters = 0
        self.m_nmax = 1000
        self.m_indices = Indices()
        self.m_sc_stats = Stats_SESC_exact()

        self.m_zerominus_prev = None

    def label_point(self, p):
        val = np.linalg.norm(p-self.m_sc_stats.m_opt)**2 - self.m_sc_stats.m_squared_radius
        if val>0:
            return +1
        else:
            return 0

    def get_stats(self):
        return self.m_sc_stats

    def traj_summary(self):
        self.m_sc_stats.m_converged = True if self.m_num_iters <  self.m_nmax and self.m_sc_stats.m_sanity else False
        self.m_sc_stats.m_traj_counts = Counter(self.m_sc_stats.m_traj_type)

        text = ""
        num_steps = 0
        msg = "* Trajectory status " + str(self.m_sc_stats.m_converged); self.m_params_run.write(msg)

        msg ="* Trajectory summary: "
        for traj_type in Traj_type:
            msg += "%s:%s " % (traj_type.name, self.m_sc_stats.m_traj_counts[traj_type])
            num_steps += self.m_sc_stats.m_traj_counts[traj_type]
        self.m_params_run.write(msg)

        if num_steps==0:
            msg = "Algo was initialized at the COM which is a trivial minimum\n"
            self.m_params_run.write(msg)

        if self.m_scan_cells:
            self.m_sc_stats.m_cells_multiplicity_counts = Counter(self.m_sc_stats.m_multiset_zerominus.values())
            output = "* Cell multiplicity x num cells: "
            output += ", ".join(f"{mult}: {count}" for mult, count in sorted(self.m_sc_stats.m_cells_multiplicity_counts.items())) + "\n"
            self.m_params_run.write(output)

    def __call__   (self,  projected_data):
        """BFGS minmization technique is used to optimize the cluster parameters

        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space

        RETURNS :
            None
        center: np.array
        """
        self.m_data = projected_data
        (n, d) = np.shape(projected_data)
        self.m_bar_points = np.mean(self.m_data, axis = 0)
        if self.m_params_run.get_vbl() >= 1:
            self.m_params_run.write("Computing C and R...")
        self.m_C,self.m_R = SESC_tools.transform_points(X = self.m_data, eta = self.m_eta)
        if self.m_params_run.get_vbl() >= 1:
            msg = "\n* Solver via Clarke: running the exact method..."
            self.m_params_run.write(msg)

        self.stratified_descent()
        self.traj_summary()
        return self.m_sc_stats.m_traj[-1]

    def compute_squared_radius(self, center):
        """
        Compute the squared radius of our model. Modifies the corresponding attribute.
        """
        sigma2 = 0
        (n,d) = self.m_data.shape
        for i in range(n):
            sigma2 += np.linalg.norm(self.m_data[i]-center)**2
        #sigma2 = sigma2 / (n - 1)
        #self.m_sc_stats.m_squared_radius = self.m_eta * sigma2
        self.m_sc_stats.m_squared_radius = self.m_eta * sigma2 / (n-1)

    def objective_function(self, center):
        """
        Compute the value of the objective function and counts the number of outliers.
        """
        (n,d) = self.m_data.shape
        self.compute_squared_radius(center)
        res=0
        self.m_sc_stats.m_num_outliers = 0
        for i in range(n):
            cost_i = np.linalg.norm(self.m_data[i]-center)**2 - self.m_sc_stats.m_squared_radius
            self.m_sc_stats.m_num_outliers += 1 if cost_i>0 else 0
            res += max(0, cost_i)
        return res

    def sanity_check(self):
        """
        Check the function value is stricly decreasing among the trajectory. Returns nothing but modifies the attribute self.m_sanity.
        """
        if len(self.m_sc_stats.m_F_traj)==1:
            return True
        self.m_sc_stats.m_sanity = self.m_sc_stats.m_F_traj[-1] < self.m_sc_stats.m_F_traj[-2] + self.m_sanity_tol
        if not(self.m_sc_stats.m_sanity):
            print("Error : F increased along the trajectory with eta =", self.m_eta, ". Last step was: ", self.m_sc_stats.m_traj_type[-1])
            pdb.set_trace()
        return self.m_sc_stats.m_sanity

    def verification_line_descent(self, i):
        """
        Debug-function computing and returning the list of f_i(x) where x ranges among the already computed trajectory.

        Parameter
        ----------
        i : int

        Returns
        -------
        List of f_i(x) where x ranges among the already computed trajectory.
        """
        l = []
        for x in self.m_sc_stats.m_traj:
            l.append(np.linalg.norm(x - self.m_C[i]) - self.m_R[i])
        return l

    def signs(self,x):
        """
        Classify indices based on ||x - C[i]||^2 - R[i]^2.

        Parameters
        ----------
        x : (d,) array
        tol : tolerance for zero check

        Returns
        -------
        I_plus, I_zero, I_minus : lists of indices
        """
        # compare with radii squared
        n,d = self.m_C.shape
        I_plus = []
        I_zero = []
        I_minus = []
        for i in range(n):
            a = np.linalg.norm(self.m_C[i] - x) - self.m_R[i]
            if a > self.m_tol:
                I_plus.append(i)
            if a < -self.m_tol:
                I_minus.append(i)
            if a < self.m_tol and a > -self.m_tol:
                I_zero.append(i)
        return I_plus, I_zero, I_minus

    def equal_signs(self,x, y):
        """
        Check if x and y share the same sign pattern for
        f_i(z) = ||z - C[i]||^2 - R[i]^2.
        """
        def sign_pattern(z):
            sq_dists = np.sum((self.m_C - z)**2, axis=1)
            values = sq_dists - self.m_R**2
            signs = np.zeros_like(values, dtype=int)
            signs[values > self.m_tol] = 1
            signs[values < -self.m_tol] = -1
            return signs

        return np.array_equal(sign_pattern(x), sign_pattern(y))


    def equal_signs_list(self, x, InSphere = False, new = False):
        """
        Check if vector x induces the same sign partition as (I_plus, I_zero, I_minus).

        Parameters
        ----------
        x : (d,) array
        InSphere: boolean
        Determines whether we check the indices in I_zero.
        new: boolean
        Determines wheter we compare the cell of x to the cell determined by I_plus, I_zero, I_minus, or I_plus_new, I_zero_new, I_minus_new.

        Class attributes used
        ----------
        m_indices.I_plus, m_indice.I_zero, m_indice.I_minus : lists of indices
        m_indices.I_plus_new, m_indice.I_zero_new, m_indice.I_minus_new

        Returns
        -------
        bool
        """
        if new:
            for i in self.m_indices.m_I_plus_new:
                valeur = np.linalg.norm(self.m_C[i] - x) - self.m_R[i]
                if valeur < -self.m_tol :
                    return False
            for i in self.m_indices.m_I_minus_new:
                valeur = np.linalg.norm(self.m_C[i] - x) - self.m_R[i]
                if valeur > self.m_tol :
                    return False
            if not(InSphere):
                for i in self.m_indices.m_I_zero_new:
                    if np.linalg.norm(self.m_C[i] - x) !=  self.m_R[i]:
                        return False
            return True
        else:
            for i in self.m_indices.m_I_plus:
                valeur = np.linalg.norm(self.m_C[i] - x) - self.m_R[i]
                if valeur <  -self.m_tol:
                    return False
            for i in self.m_indices.m_I_minus:
                valeur = np.linalg.norm(self.m_C[i] - x) - self.m_R[i]
                if valeur > self.m_tol:
                    return False
            if not(InSphere):
                for i in self.m_indices.m_I_zero:
                    if np.linalg.norm(self.m_C[i] - x) !=  self.m_R[i]:
                        return False
            return True

    def affine_projection(self,u,points):
        """
        Project point u onto the affine space spanned by `points`.

        Parameters
        ----------
        u : (d,) ndarray
        Point to project.
        points : (n, d) ndarray
        Points spanning the affine space.

        Returns
        -------
        p : (d,) ndarray
        Projection of u onto the affine hull of points.
        """
        points = np.asarray(points)
        u = np.asarray(u)
        n,d = points.shape
        # Choose reference point
        x0 = points[0]

        # Build basis of directions (columns are vectors spanning W)
        A = np.zeros((d, n - 1), dtype=float)
        for col in range(1, n):
            for row in range(d):
                A[row, col - 1] = points[col, row] - x0[row]

        # Project (u - x0) onto span(directions)
        # Formula: proj = A (A^+ (u - x0)), where A^+ is pseudoinverse
        v = u - x0
        coeffs = np.linalg.pinv(A) @ v
        proj = A @ coeffs
        coeffs = np.matmul(np.linalg.pinv(A),v)
        proj = np.matmul(A, coeffs)
        return x0 + proj

    def LineDescent(self,x,u, new = False):
        """
        Given a point x, a direction u, determine the first positive t such that x + tu is in a different cell than those determined indices I_plus, I_zero, I_minus. Modifies I_plus, I_zero, I_minus accordingly.
        assuming that for s positive small enough x+su has signs I_plus, I_zero, I_minus.
        Return x+tu as well as the stepsize t.

        Parameters
        ----------
        x : (d,) vector
        u : (d,) vector
        new : boolean.
        Used to differentiate between between taking into account the I_plusnew, I_zeronew, I_minusnew lists (computed by QP Clarke procedures) or the simple I_plus, I_zero, I_minus.

        Class attributes modified.
        ----------
        m_indices.m_I_plus: list
        Set of indices i with f_i(z) > 0
        m_indices.m_I_zero : list
        Set of indices i with f_i(z) = 0
        m_indices.m_I_minus : list
        Set of indices i with f_i(z) < 0

        Returns
        ---------
        z : (d,) vector
        Return x + tu such that t is the first positive number with x + tu in a different cell than those determined indices I_plus, I_zero, I_minus given.

        """
        ChangingIndices = [] #Sets of indices in I_plus U I_minus to which the final z belongs - usually a singleton.
        u = u/np.linalg.norm(u) #Renormalization to diminish numerical errors.
        t = np.inf
        if new: #When
            I_plusminus_new = list(set(self.m_indices.m_I_plus_new).union(self.m_indices.m_I_minus_new)) #Union of I_plus and I_minus
            #Compute the first change of index among the line
            for i in I_plusminus_new:
                scal = 2*np.dot(u,x-self.m_C[i])
                norme_xi = np.linalg.norm(x - self.m_C[i])**2
                roots = np.roots([1, scal, norme_xi - self.m_R[i]**2])
                # Keep only real, positive roots
                positive_real_roots = []
                for r in roots:
                    if np.isreal(r):
                        real_part = r.real
                        if real_part > self.m_tol:
                            positive_real_roots.append(real_part)
                if positive_real_roots:
                    t_temp = min(positive_real_roots)
                    if t_temp < t:
                        t = t_temp
                        ChangingIndices = [i]
                    else:
                        if t_temp == t:
                            ChangingIndices.append(i)

            if not(self.equal_signs_list(x +(t/2)*u, new = True)):
                print("Sign error new at some point. Step size :", t)

            for i in ChangingIndices:
                if i in self.m_indices.m_I_plus_new:
                    self.m_indices.m_I_plus_new.remove(i)
                else:
                    self.m_indices.m_I_minus_new.remove(i)
                self.m_indices.m_I_zero_new.append(i)
            self.m_indices.m_I_plus = list(self.m_indices.m_I_plus_new)
            self.m_indices.m_I_zero = list(self.m_indices.m_I_zero_new)
            self.m_indices.m_I_minus = list(self.m_indices.m_I_minus_new)
            return x+t*u, t

        I_plusminus = list(set(self.m_indices.m_I_plus).union(self.m_indices.m_I_minus)) #Union of I_plus and I_minus
        for i in I_plusminus:
            scal = 2*np.dot(u,x-self.m_C[i])
            norme_xi = np.linalg.norm(x - self.m_C[i])**2
            roots = np.roots([1, scal, norme_xi - self.m_R[i]**2])
            # Keep only real, positive roots
            positive_real_roots = []
            for r in roots:
                if np.isreal(r):
                    real_part = r.real
                    if real_part > self.m_tol:
                        positive_real_roots.append(real_part)
            if positive_real_roots:
                t_temp = min(positive_real_roots)
                if t_temp < t:
                    t = t_temp
                    ChangingIndices = [i]
                else:
                    if t_temp == t:
                        ChangingIndices.append(i)

        if not(self.equal_signs_list(x +(t/2)*u, new = False)):
            print("Sign error at some point. Step size :", t)

        for i in ChangingIndices:
            if i in self.m_indices.m_I_plus:
                self.m_indices.m_I_plus.remove(i)
            else:
                self.m_indices.m_I_minus.remove(i)
            self.m_indices.m_I_zero.append(i)
        return x+t*u, t

    def SphereDescent(self,c_S,R_S,x,y):
        """
        Given two points x, y on an intersection of sphere with center C_S and radius R_S, determine
        the point at which the geodesic [x,y] on the sphere S leaves the cell or (or y if y lies on the same cell as x)
        Parameters
        ----------
        C_S : (d,) array
        Center of the intersection of spheres
        R_S : float
        Radius of the intersection of spheres
        x : (d,) array
        Starting point of the geodesic.
        y : (d,) array
        End point of the geodesic.

        Returns
        -------
        z : (d,) vector
        the point at which the geodesic [x,y] on the sphere S leaves the cell or (or y if y lies on the same cell as x)
        """
        (s,t) = (-R_S,0)
        u = (x - c_S)/np.linalg.norm(x - c_S)
        v = y - c_S - np.dot(y - c_S, u)*u
        v = v/np.linalg.norm(v)
        (s_y, t_y) = (np.dot(u, y - c_S), np.dot(v, y - c_S))
        ChangingIndices = [] #Sets of indices in I_plus U I_minus to which the final z belongs - usually a singleton.
        I_plusminus_new = list(set(self.m_indices.m_I_plus_new).union(self.m_indices.m_I_minus_new))

        #Computations follow straightforwardly from the appendix of the article.
        for i in I_plusminus_new:
            if i not in self.m_indices.m_I_zero:
                D_i = -(1/2)*(self.m_R[i]**2 - np.linalg.norm(c_S - self.m_C[i])**2 - R_S**2)
                (w_ix, w_iy) = (np.dot(self.m_C[i]- c_S, u), np.dot(self.m_C[i] - c_S,v))
                w_i = w_ix**2 + w_iy**2
                Delta_i = R_S**2 - (D_i**2)/w_i
                if Delta_i >=  0:
                    (a,b) = (D_i/w_i,  np.sqrt(Delta_i/w_i))
                    (s_plus, s_minus) = (a*w_ix + b*w_iy, a*w_ix - b*w_iy)
                    (t_plus, t_minus) = (a*w_iy - b*w_ix, a*w_iy + b*w_ix)
                    candidates = [(s_plus, t_plus), (s_minus, t_minus)]
                    valid = []
                    for cand in candidates:
                        s_temp, t_temp = cand
                        if t_temp >= 0 and s_temp >= max(s_y,s) and s_temp < R_S:
                            valid.append((s_temp, t_temp))
                    if len(valid) == 1:
                        (a,b) = valid[0]

                        #Allows us to take care of multiple index changes (typically when there are some Spheres of positive multiplicity).
                        if a == s:
                            ChangingIndices.append(i)
                        else:
                            if a > s:
                                ChangingIndices = [i]
                        (s,t) = (a,b)
                    if len(valid) == 2:
                        ind = 0
                        s_1,t_1 = valid[0]
                        s_2,t_2 = valid[1]
                        if s_2 > s_1:
                            (a,b) = valid[1]
                        else:
                            (a,b) = valid[0]
                        if a == s:
                            ChangingIndices.append(i)
                        else:
                            if a > s:
                                ChangingIndices = [i]
                        (s,t) = (a,b)
        t_prime = t/(2*R_S)
        s_prime = np.sqrt(1 - t_prime**2)
        if not(self.equal_signs_list(c_S + R_S*(s_prime*u + t_prime*v), InSphere = True, new = True)):
            print("Sign error at some point. Corresponding step size :", t)
        for i in ChangingIndices:
            if i in self.m_indices.m_I_plus_new:
                self.m_indices.m_I_plus_new.remove(i)
            else:
                self.m_indices.m_I_minus_new.remove(i)
            self.m_indices.m_I_zero_new.append(i)

        #Update the set of Indices accordingly.
        self.m_indices.m_I_plus = list(self.m_indices.m_I_plus_new)
        self.m_indices.m_I_zero = list(self.m_indices.m_I_zero_new)
        self.m_indices.m_I_minus = list(self.m_indices.m_I_minus_new)

        #Checking for errors.
        if not(ChangingIndices):
            print("Error: empty ChangingIndices.")
        return c_S + s*u+ t*v

    def SphereIntersectionsPython(self, base=0):
        """
        Compute center and radius of the generic intersection of Euclidean spheres.
        Class attributed used
        ----------
        subC : (k, d) array, sub array of self.m_C
        Centers c_i in rows.
        R : (k,) array, sub array of self.m_R, in correpondance with subC.
        Radii R_i (nonnegative).
        base : int
        Index of the sphere used as reference for linearization.
        Returns
        -------
        c_S : (d,) array
        Center of the intersection sphere (in the ambient space).
        R_S : float
        Radius of the intersection sphere.
        L_proj : callable
        Function that orthogonally projects any x onto the affine subspace L.
        N : (d, m_dim) array
        Orthonormal basis for the direction subspace of L (so the sphere lives in m + span(N)).
        Here m_dim = d - rank(A).
        info : dict
        Extra diagnostics: {'rankA', 'dim_sphere', 'dist_to_L_from_base'}
        """
        subC = self.m_C[self.m_indices.m_I_zero_new]
        subR = self.m_R[self.m_indices.m_I_zero_new]
        k, d = subC.shape
        assert subR.shape == (k,)
        assert 0 <= base < k

        # Build A x = b from pairwise subtraction with the base sphere
        idx = [i for i in range(k) if i != base]
        A = subC[idx] - subC[base]                        # (k-1, d)
        s = np.sum(subC**2, axis=1) - subR**2             # ||c_i||^2 - R_i^2
        b = 0.5 * (s[idx] - s[base])                # (k-1,)

        # Rank and nullspace of A
        U, S, Vt = np.linalg.svd(A, full_matrices=False)
        rankA = np.sum(S > self.m_tol * S.max()) if S.size else 0
        # Orthonormal basis for the nullspace of A
        N = Vt[rankA:].T if rankA < d else np.zeros((d, 0))

        # Orthogonal projection onto L: P_L(x) = x - A^T (AA^T)^+ (A x - b)
        # Use pseudoinverse for numerical robustness
        AAt_pinv = np.linalg.pinv(A @ A.T, rcond= self.m_tol)
        def proj_L(x):
            return x - A.T @ (AAt_pinv @ (A @ x - b))

        # Center m is projection of c_base onto L
        c0 = subC[base]
        c_S = proj_L(c0)

        # Radius from the chosen base sphere
        d2 = np.dot(c_S - c0, c_S - c0)
        r2 = subR[base]**2 - d2
        # Clamp tiny negative due to roundoff
        if r2 < -self.m_tol * max(1.0, subR[base]**2, d2):
            raise ValueError("No real intersection: computed radius^2 is negative (%.3e)" % r2)
        R_S = np.sqrt(max(0.0, r2))

        dim_sphere = d - rankA - 1 if R_S > 0 else 0  #Generic formula

        info = dict(rankA=int(rankA),dim_sphere=int(max(0, dim_sphere)),dist_to_L_from_base=float(np.sqrt(d2)))
        return c_S, R_S
        #proj_L, N, info could also be returned if needed

    def ClarkeComputation(self,x):
        """
        Compute I_plus, I_zero, I_minus of the trajectory starting from x in our algorithm by computing the support of the Clarke gradient.
        Parameters
        ----------
        x : (d,) vector
        Current point.

        Class attributes used
        ----------
        m_indices.m_I_plus : list
        List of indices i such that f_i(x) positive
        m_indices.m_I_zero : list
        List of indices i such that f_i(x) zero
        m_indices.m_I_minus : list
        List of indices i such that f_i(x) negative


        Class atttributes modified
        ----------
        m_indices.m_I_plus_new : list
        List of indices i such that the trajectory after x verifies f_i positive
        m_indices.m_I_zero_new : list
        List of indices i such that the trajectory after x verifies f_i zero
        m_indices.m_I_minus_new : list
        List of indices i such that the trajectory after x verifies f_i negative

        Returns
        ---------
        MinimumAttained : boolean
        True if 0 belong to the Clarke gradient, and False otherwise.
        """
        #n,d = C.shape
        k_plus, k_zero  = len(self.m_indices.m_I_plus), len(self.m_indices.m_I_zero)
        if k_plus == 0:
            return True #In this case, the minimum is attained.  Should not happen.
        barycentre = np.mean(self.m_C[self.m_indices.m_I_plus],axis = 0)
        grad_plus = (x - barycentre)*k_plus
        A = (x - self.m_C[self.m_indices.m_I_zero]) #array whose vectors are (1/2)*(\nabla f_i) where i ranges among I_zero
        grad_norm = np.linalg.norm(grad_plus)

        # Define variables
        lmbda = cp.Variable(k_zero)

        # Constraints: 0 <= lambda_i <= 1
        constraints = [lmbda >= 0, lmbda <= 1,(1/grad_norm)*(A.T @ lmbda + grad_plus) == 0]

        #First check if 0 belongs to the Clarke gradient with the condition A.T@ lmbda = - grad_plus
        prob = cp.Problem(cp.Minimize(0), constraints)
        prob.solve(solver="ECOS", verbose=False)

        if prob.status == "optimal":
            return True

        # Define objective: || grad_plus + A lmbda ||^2 if 0 does not belong to the Clarke Gradient
        lmbda = cp.Variable(k_zero)
        cost = cp.sum_squares((1/grad_norm)*(grad_plus + A.T @ lmbda))
        objective = cp.Minimize(cost)

        # Problem definition
        prob =  cp.Problem(objective, [lmbda >= 0, lmbda <= 1])

        # Solve
        prob.solve()
        coeff = lmbda.value

        if self.m_params_run.get_vbl() >1: #If verbose > 1, display the sequence of norm of generalized gradient, the coefficient minimizing the QP problem, and the cells involved.
            print("Squared norm of the generalized gradient:", grad_norm*grad_norm*4*prob.value,"lmbda.value =", lmbda.value, "Indices of spheres the trajectory is [leaving, staying on the boundary, entering]:",[v for i,v in enumerate(self.m_indices.m_I_zero) if 1-coeff[i] < self.m_tol],[v for i,v in enumerate(self.m_indices.m_I_zero) if coeff[i] >= self.m_tol and 1-coeff[i] >= self.m_tol ], [v for i,v in enumerate(self.m_indices.m_I_zero) if coeff[i] < self.m_tol])

        if prob.status != "optimal":
            print("Computation of the generalized gradient is unstable.")

        #Computing the new set of indices, storing them in I_plus_new, I_zero_new, I_minus_new to keep the previous sets of indices in memory.

        self.m_indices.m_I_zero_new = [v for i,v in enumerate(self.m_indices.m_I_zero) if coeff[i] >= self.m_tol and 1-coeff[i] >= self.m_tol ]
        NewI_plus = [v for i,v in enumerate(self.m_indices.m_I_zero) if 1-coeff[i] < self.m_tol]
        self.m_indices.m_I_plus_new = self.m_indices.m_I_plus + NewI_plus
        NewI_minus = [v for i,v in enumerate(self.m_indices.m_I_zero) if coeff[i] < self.m_tol]
        self.m_indices.m_I_minus_new = self.m_indices.m_I_minus + NewI_minus

        if self.m_params_run.get_vbl() > 2:
            self.m_indices.lengths() #Display the length of sets of indices.
        return False

    def save_traj(self):
        """
        A function saving points in the trajectory as well as the trajectory type in a .npz file. Useful for drawings.
        """
        ofname = self.m_params_run.get_ofpath(r"-traj.npz")
        self.m_sc_stats.set_traj_ofpath(ofname)
        fp = open(ofname, "w")
        bin_traj_type = []
        for traj_type in self.m_sc_stats.m_traj_type:
            if traj_type == Traj_type(1) or traj_type == Traj_type(2):
                bin_traj_type.append(0)
            else:
                bin_traj_type.append(1)
        array_traj_type = np.array(bin_traj_type)
        array_traj = np.array(self.m_sc_stats.m_traj)
        np.savez(ofname, C = self.m_C, R = self.m_R, traj= array_traj, traj_type=array_traj_type)

    def MinSphereIntersections(self, c_S, R_S):
        """
        Iterative (non-vectorized) version.

        Given a set of indices of intersecting spheres S=S_{I_zero}, a set of indices contributing to the gradient I_plus,
        Return the argmin of f_{I_plus} restricted to S.
        Parameters
        ----------
        c_S : (d,) array
        Center of the intersection of spheres
        R_S : float
        Radius of the intersection of spheres

        Returns
        -------
        y : the argmin of f_{I_plus} restricted to S.
        """
        n, d = self.m_C.shape

        # Compute c_I_plus = mean of C[I_plus]
        c_I_plus = np.zeros(d, dtype=float)
        count_plus = len(self.m_indices.m_I_plus_new)
        for i in self.m_indices.m_I_plus_new:
            c_I_plus = c_I_plus + self.m_C[i]
        c_I_plus = (c_I_plus)/count_plus #by assumption, count_plus >= 1.

        # Compute affine projection of c_I_plus onto affine hull of C[I_zero]
        c_I_zero = np.zeros((len(self.m_indices.m_I_zero_new), d), dtype=float)
        row_counter = 0
        for i,idx in enumerate(self.m_indices.m_I_zero_new):
            c_I_zero[i] = self.m_C[idx]
        p = self.affine_projection(c_I_plus, c_I_zero)

        #The minimum of f_{I_plus} restricted to S_{I_zero} is either c_I_plus - p or its opposite. Check which is the minimum.
        u = c_I_plus - p
        if np.dot(c_S - c_I_plus, u) >= 0:
            u =  -u/np.linalg.norm(u)
        else:
            u = u/np.linalg.norm(u)
        return c_S + R_S*u

    def stratified_descent(self):
            """
            Returns
            -------
            x, where the minimum of F is reached.

            """
            self.m_num_iters = 0
            n, = self.m_R.shape
            self.m_nmax = n
            final_status = "Algorithm not finished"
            MinimumAttained = False

            if self.m_params_run.m_random_init > 0: #Initialization of the trajectory, possibly random
                i = self.m_params_run.get_rd_index() % n
                x = self.m_C[i]
                t_ms = int(time.time() * 1000)   # current time in milliseconds
                self.m_params_run.set_time_ms(t_ms)
                #if self.m_params_run.get_rd_index() == 0: #First among the different initialization is taken to be the barycenter fo
                    #x = self.m_bar_points
            else:
                x = self.m_bar_points #Classical init

            #Initializing the trajectory and its values.
            self.m_sc_stats.m_traj, self.m_sc_stats.m_F_traj, self.m_sc_stats.m_Izero_traj = [x], [self.objective_function(x)], [None]

            #Initializing the sets of indices.
            self.m_indices.m_I_plus, self.m_indices.m_I_zero, self.m_indices.m_I_minus = self.signs(x)
            k = len(self.m_indices.m_I_zero)

            #Checks if the given eta leads to a well defined problem.
            if (1 - 1/self.m_nmax) < self.m_eta:
                raise ValueError("Eta=", self.m_eta, " has been chosen larger than 1 - 1/n =", 1 - 1/n)

            start = time.perf_counter()

            #Gradient descent loop. Going until either the minimum is reached OR there have been too many iterates (more than n_max) or there has been a notable numerical error (sanity check).
            while not(MinimumAttained) and self.m_num_iters < self.m_nmax and self.sanity_check():
                k = len(self.m_indices.m_I_zero)
                self.m_sc_stats.m_dim.append(k)

                #Case where there is a point belonging to every ball. Does not happen in our context but could happen given general finite sets of spheres.
                if len(self.m_indices.m_I_plus) == 0:
                    final_status = "Spheres enjoy a common point of intersection."
                    MinimumAttained = True
                    break

                self.m_sc_stats.m_dim.append(k)
                if k == 0: #When the point lies in a full dimensional cell.
                    barycentre_plus = 0
                    for i in self.m_indices.m_I_plus:
                        barycentre_plus += self.m_C[i]
                    barycentre_plus /= len(self.m_indices.m_I_plus) #Computing the barycenter of centers of index in I_plus.
                    if self.equal_signs(x, barycentre_plus):
                        self.m_sc_stats.m_traj_type.append(Traj_type(1))
                        final_status = "Minimum attained in a cell of full dimension right after initialisation."
                        MinimumAttained = True
                        y = barycentre_plus
                        x = y
                    else:
                        self.m_sc_stats.m_traj_type.append(Traj_type(2))
                        direction_grad = barycentre_plus - x
                        y,t = self.LineDescent(x,direction_grad)
                        self.m_sc_stats.m_stepsize_traj.append(t)
                        x = y
                else: #The current point lies in a cell of positive codimension.

                    #Compute the Clarke Gradient at this point.
                    MinimumAttained = self.ClarkeComputation(x)

                    if MinimumAttained: #If the generalized gradient is zero, minimum has been reached. Exit the loop.
                        final_status = "Minimum attained in codim " + str(len(self.m_indices.m_I_zero)) + ". Generalized gradient = 0."
                        break

                    #Else, the minimum has not been reached. Whether the trajectory pursues in a cell of full dimension or positive codimension depends on whether I_zero_new is empty or not.
                    if len(self.m_indices.m_I_zero_new) == 0:  #In this case, I_zero_new empty, implying that a LineDescent follows.
                        self.m_sc_stats.m_traj_type.append(Traj_type(2))
                        barycentre_plus = 0
                        for i in self.m_indices.m_I_plus_new:
                            barycentre_plus += self.m_C[i]
                        barycentre_plus /= len(self.m_indices.m_I_plus_new)

                        if self.equal_signs_list(barycentre_plus, new = True): #Check if the minimum lies in the full-dimensional cell among which the trajectory pursues.
                            final_status = "Minimum attained in a cell of full dimension after a LineDescent."
                            MinimumAttained = True
                            self.m_indices.m_I_plus = list(self.m_indices.m_I_plus_new)
                            self.m_indices.m_I_zero = list(self.m_indices.m_I_zero_new)
                            self.m_indices.m_I_minus = list(self.m_indices.m_I_minus_new)
                            x = barycentre_plus

                        else: #Else, do a proper LineDescent procedure.
                            direction_grad = barycentre_plus - x
                            y, t = self.LineDescent(x, direction_grad, new=True)
                            self.m_sc_stats.m_stepsize_traj.append(t)
                            x = y

                    else: #I_zero_new is not empty a SphereDescent procedure follows.
                        self.m_sc_stats.m_traj_type.append(Traj_type(3))
                        c_S, R_S = self.SphereIntersectionsPython()
                        y = self.MinSphereIntersections(c_S, R_S)
                        tmp = self.equal_signs_list(y,InSphere=True, new = True)
                        if tmp:
                            self.m_sc_stats.m_stepsize_traj.append(np.linalg.norm(x-y))
                            x = y
                            if self.m_scan_cells:
                                # nb: frozenset is hashable
                                sig  = (frozenset(self.m_indices.m_I_zero),frozenset(self.m_indices.m_I_minus))
                            if self.m_params_run.get_vbl() > 1:
                                self.m_params_run.write("SphereDescent procedure leads to the minimum.")
                        else:
                            y = self.SphereDescent(c_S, R_S,x,y)
                            if self.m_params_run.get_vbl() > 1:
                                self.m_params_run.write("SphereDescent procedure encounters a cell.")
                            self.m_sc_stats.m_stepsize_traj.append(np.linalg.norm(x-y))
                            x = y
                self.m_sc_stats.m_traj.append(x) # update of the list of descent sequence.*
                x_value = self.objective_function(x)
                self.m_sc_stats.m_F_traj.append(x_value)
                self.m_sc_stats.m_Izero_traj.append(self.m_indices.m_I_zero)

                if self.m_scan_cells:
                    #frozenset: hashable
                    sig = (frozenset(self.m_indices.m_I_zero),frozenset(self.m_indices.m_I_minus))
                    # increment if new cell only
                    if self.m_zerominus_prev is None or sig != self.m_zerominus_prev:
                        self.m_sc_stats.m_multiset_zerominus[sig] += 1
                    self.m_zerominus_prev = sig

                self.m_num_iters = self.m_num_iters +1

            if not(self.m_sc_stats.m_sanity):
                x = self.m_sc_stats.m_traj[-2]
            stop = time.perf_counter()

            self.m_sc_stats.m_opt = x
            self.m_sc_stats.m_opt_value = self.objective_function(x)
            self.m_sc_stats.m_time = stop - start

            if self.m_params_run.get_vbl() >= 1:
                msg = final_status + " after " + str(self.m_num_iters) + " steps."
                self.m_params_run.write(msg)

            if self.m_scan_cells:
                self.save_traj()

            return x
