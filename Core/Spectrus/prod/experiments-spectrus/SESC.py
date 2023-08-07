# This file contains the definition of the class SESC (Subspace-Embedded Spherical Cluster)

import math as m
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import minimize
from scipy.linalg import orth
from copy import deepcopy


from SESC_solver_bfgs import Solver_bfgs
from SESC_solver_robust import Solver_robust

# useful auxiliary function
def check_indices(data, istart, istop):
    """Checks the correctness of the given indices.

    ARGUMENTS :
        data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
        istart (int) : first index to consider
        istop (int) : last index to consider (excluded)

    RETURNS :
        B (bool) : True iff the indices are both in (0, len(data)) and if istop - istart > 2
    """
    n = istop - istart
    return n > 1 and istart >= 0 and istop <= len(data)

# main work
class SESC:
    """Subspace-Embedded Spherical Cluster

    ATTRIBUTES :
        PRIVATE :
            _center (numpy.ndarray) : coodinates of the center
            _dir (list of numpy.ndarray) : orthonormal basis of the subspace
            _sqradius (float) : squared radius of the ball
            _epsilon (float) : tolerance for equality testing
            _eta (float) : between 0 and 1 (strict), multiplier of variance estimate for the sqradius computation
            _mu (float) : greater than 0 and likely to be lower than 1, balance between the two distances

        PUBLIC :
            None

    METHODS :
        BASICS :
            __eq__
            __init__
            __str__
        GETTERS and SETTERS :
            get_dim
            get_center
            set_center
            get_dir
            set_dir
            get_sqradius
            set_sqradius
            get_epsilon
            set_epsilon
            get_eta
            set_eta
            get_mu
            set_mu
        PRIVATE :
            _fit_center (self, data, istart, istop) : fits the clusters center to the data points
            _fit_subspace (self, data, istart, istop) : fits the subspace to the data points
            _lifted_point (self, coord) : transforms the points coordinates in the orthonormal basis of the cluster to its coordinates in the ambient space
            _projection_coordinates (self, point): returns the coordinates of the orthogonal projection of point in the orthonormal basis (self._center, self._dir)
            _update_radius (self, data, istart, istop) : computes the variance estimate of the dataset with respect to the cluster center, and updates the radius accordingly
        PUBLIC :
            RSS (self, data, istart, istop) : computes the sum of squared distances from points to the cluster
            fit (self, data, istart, istop) : fits the cluster to the data points
            plot (self) : plots the cluster if the dimension of the ambient space is 2 or 3
            plot_points_and_cluster (self, data, istart, istop) : plots the cluster with the associated points (in dimension 2 or 3)
            sqdist (self, point): returns the squared distance from point to cluster
            points_inside (self, data, istart, istop) : number of points that do not contribute to the cost function

    TBC"""

    ### MAGIC METHODS
    # __init__, __str__, __eq__

    def __init__(self, center_, dir_, sqradius_, mode_, mu_ = 0.3, eta_ = 0.9, epsilon_ = 1e-4):
        """Create an instance of class SESC :

        ARGUMENTS :
            center_ (numpy.ndarray) : coordinates of the center
            dir_ (list of numpy.ndarray) : list of numpy.ndarray of same shape as cluster - orthogonal basis of the subspace
            sqradius_ (float) : square of the radius of the cluster
            mu_ (float) : greater than 0 and likely to be lower than 1, balance between the two distances
            eta_ (float) : between 0 and 1 (strict), for computation of sqradius
            epsilon_ (float) : tolerance for equality test of two clusters - default = 1e-4

        RETURNS :
            Instance of SESC class
        """
        self._center = np.array(center_)
        self._sqradius = sqradius_
        self._epsilon = epsilon_
        self._eta = eta_
        self._mu = mu_
        self._mode = mode_

        if self._mode == "robust":
            self.m_solver  = Solver_robust(self._eta)
        elif self._mode == "bfgs":
            self.m_solver = Solver_bfgs(self._eta)
        else:
            raise(ValueError("Only the modes bfgs and robust are supported"))


        # take care of direction initialization
        if not ( isinstance(dir_,list) or isinstance(dir_,np.ndarray) ): #  if not a list of directions
            raise(TypeError("dir_ has to be either a list or a numpy.ndarray"))

        else:
            spacedim = len(self._center)
            incorrect_type = []
            incorrect_dim = []
            incorrect_norm = []
            normalized_dir = []

            for i in range(len(dir_)):

                # test the direction
                if not ( isinstance(dir_[i],list) or isinstance(dir_[i],np.ndarray) ): # if incorrect type
                    incorrect_type.append(i) # stores the indices of directions with incorrect type

                elif len(dir_[i]) == spacedim: # dir_[i] has correct dimension
                    n = np.linalg.norm(dir_[i])
                    if n != 0:
                        normalized_dir.append( np.array(dir_[i]) / n ) # stores the correct directions after normalization
                    else:
                        incorrect_norm.append(i) # stores the indices of directions with zero norm
                else:
                    incorrect_dim.append(i) # stores the indices of directions with incorrect dimensions

            # check orthogonality
                not_orthogonal = []
                for i in range(len(normalized_dir)):
                    for j in range(i+1, len(normalized_dir)):
                        if np.vdot(normalized_dir[i], normalized_dir[j]) > self._epsilon: # espilon tolerance for orthogonality
                            not_orthogonal.append((i,j))

            if len(incorrect_dim) == 0 and len(incorrect_norm) == 0 and len(incorrect_type) == 0 and len(not_orthogonal) == 0: # dir_ is correct
                self._dir = normalized_dir
            else:
                raise(ValueError("SESC : Failed to initialize cluster with incorrect directions. \n\tdir_[i] has to be either a list or a numpy.ndarray. This is not the case for i in "+str(incorrect_type)+"\n\tdir_[i] has to be of dimension "+str(spacedim)+". This is not the case for i in "+str(incorrect_dim)+"\n\tdir_[i] has to have non-zero norm. This is not the case for i in "+str(incorrect_norm)+"\n\tdir_[i] and dir[j] have to be orthogonal. This is not the case for (i,j) in "+str(not_orthogonal)))


    def __eq__(self, other):
        """Test the equality of clusters, up to some epsilon. Detail of the equality TO BE COMPLETED."""

        eps = min(self._epsilon, other.get_epsilon())

        B1 = self.get_dim() == other.get_dim() # same dimension
        B2 = abs(self._sqradius - other.get_sqradius()) < eps*eps # same radius
        B3 = np.linalg.norm(self._center - other.get_center()) < eps # same center
        if not (B1 and B2 and B3):
            return False # stops here if on of these simple conditions is not True
        else:
            # Testing the equality of linear subspace : grassmanian distance (same dimension case)

            dir1 = np.transpose(np.array(self._dir)) # already normalized
            dir2T = np.array(other.get_dir()) # already normalized
            Q = dir2T @ dir1
            sing = np.linalg.svd(Q, compute_uv = False) # only computes the singular values, not the matrices u and v
            angles = np.arccos(sing) # singular angles

            # REMARK : Some singular values 1. are transformed into nan by np.arccos ...
            for i in range(len(angles)):
                if np.isnan(angles[i]):
                    angles[i] = 0 # since we only have positive singular values, nan come from floating point numbers giving results above 1 due to imprecision
            # now nan have been removed

            distance = m.sqrt(np.sum(np.square(angles)))

            B2 = (distance < eps) # epsilon tolerance
            return B2

    def __str__(self):
        """String to print an SESC instance"""
        return ("SESC instance [ center : "+str(self._center)+", directions : "+str(self._dir)+", squared radius : "+str(self._sqradius)+" ]")

    ### GETTERS AND SETTERS

    def get_dim(self):
        return len(self._dir)

    def get_center(self):
        return self._center

    def set_center(self, center_):
        if len(self._center) != len(center_):
            raise(ValueError("You tried to replace the center with a center a different dimension"))
        else:
            self._center = center_

    def get_dir(self):
        return self._dir

    def set_dir(self, dir_):
        if not ( isinstance(dir_,list) or isinstance(dir_,np.ndarray) ): #  if not a list of directions
            raise(TypeError("dir_ has to be either a list or a numpy.ndarray"))

        else:
            spacedim = len(self._center)
            incorrect_type = []
            incorrect_dim = []
            incorrect_norm = []
            normalized_dir = []

            for i in range(len(dir_)):

                # test the direction
                if not ( isinstance(dir_[i],list) or isinstance(dir_[i],np.ndarray) ): # if incorrect type
                    incorrect_type.append(i) # stores the indices of directions with incorrect type

                elif len(dir_[i]) == spacedim: # dir_[i] has correct dimension
                    n = np.linalg.norm(dir_[i])
                    if n != 0:
                        normalized_dir.append( np.array(dir_[i]) / n ) # stores the correct directions after normalization
                    else:
                        incorrect_norm.append(i) # stores the indices of directions with zero norm
                else:
                    incorrect_dim.append(i) # stores the indices of directions with incorrect dimensions

            # check orthogonality
                not_orthogonal = []
                for i in range(len(normalized_dir)):
                    for j in range(i+1, len(normalized_dir)):
                        if np.vdot(normalized_dir[i], normalized_dir[j]) > self._epsilon: # espilon tolerance for orthogonality
                            not_orthogonal.append((i,j))

            if len(incorrect_dim) == 0 and len(incorrect_norm) == 0 and len(incorrect_type) == 0 and len(not_orthogonal) == 0: # dir_ is correct
                self._dir = normalized_dir
            else:
                raise(ValueError("SESC : Failed to change cluster directions with incorrect directions. \n\tdir_[i] has to be either a list or a numpy.ndarray. This is not the case for i in "+str(incorrect_type)+"\n\tdir_[i] has to be of dimension "+str(spacedim)+". This is not the case for i in "+str(incorrect_dim)+"\n\tdir_[i] has to have non-zero norm. This is not the case for i in "+str(incorrect_norm)+"\n\tdir_[i] and dir[j] have to be orthogonal. This is not the case for (i,j) in "+str(not_orthogonal)))

    def get_sqradius(self):
        return self._sqradius

    def set_sqradius(self, sqradius_):
        self._sqradius = sqradius_

    def get_epsilon(self):
        return self._epsilon

    def set_epsilon(self, epsilon_):
        self._epsilon = epsilon_

    def get_eta(self):
        return self._eta

    def set_eta(self, eta_):
        if 0 > eta_ or 1 < eta_:
            raise(ValueError("Unable to change eta, eta must be > 0 and < 1"))
        else:
            self._eta = eta_

    def get_mu(self):
        return self._mu

    def set_mu(self, mu_):
        if mu_ < 0:
            raise(ValueError("Unable to change mu, mu must be >= 0"))
        elif mu_ > 1:
            print("WARNING : mu changed to "+str(mu_)+". It is uncommon to set mu > 1")
            self._mu = mu_
        else:
            self._mu = mu_

    ### PLOTTING METHODS
    # Using matplotlib.pyplot framework

    def plot_cluster_geometry(self, plot_indices = None, color = 'red', figax = None):
        """Plot clusters in 2D or 3D using matplotlib.pyplot.

        ARGUMENTS :
            plot_indices (int list) : indices of columns to plot - default = 'None' plots all columns if possible
            color : a matplotlib-recognized color - default = 'red'
            figax : either None (default), or a tuple (fig, ax) as defined in the matplotlib framework. If None, then the cluster in directly plotted and shown on a new figure, else, it is added to the given (fig, ax) and matplotlib.pyplot.show() is not called.

        RETURNS :
            None
        """
        if plot_indices is None:
            if len(self._center) == 2: # 2D

                # deal with figax
                if figax is None:
                    fig = plt.figure()
                    ax = fig.add_subplot()
                    plt.axis('equal')
                else:
                    fig,ax = figax

                # plot 2D

                if self.get_dim() == 1:
                    # cluster is a line
                    x = [ self._center[0]-m.sqrt(self._sqradius)*self._dir[0][0], self._center[0]+m.sqrt(self._sqradius)*self._dir[0][0] ]
                    y = [ self._center[1]-m.sqrt(self._sqradius)*self._dir[0][1], self._center[1]+m.sqrt(self._sqradius)*self._dir[0][1] ]
                    ax.plot(x,y,color = color, linewidth = 4)
                elif self.get_dim() == 2:
                    # cluster is the plane, one simply has to draw the ball's boundary
                    theta = np.linspace(0,2*m.pi, 200)
                    x = self._center[0] * np.ones_like(theta) + m.sqrt(self._sqradius)*np.cos(theta)
                    y = self._center[1] * np.ones_like(theta) + m.sqrt(self._sqradius)*np.sin(theta)
                    ax.plot(x,y,color = color, linewidth = 4)
                else :
                    # cluster dimension > space dimension
                    raise(ValueError("Unrecognized cluster's dimension : "+str(self.get_dim()))+ " in 2D space")

                ax.scatter(self._center[0], self._center[1], color = color, marker = 'x', s = 50)

            elif len(self._center) == 3: #3D

                # deal with figax
                if figax is None:
                    fig = plt.figure()
                    ax = fig.add_subplot(projection='3d')
                    ax.set_xlim3d(-5,5)
                    ax.set_ylim3d(-5,5)
                    ax.set_zlim3d(-5,5)
                else:
                    fig,ax = figax

                # plot 3D
                if self.get_dim() == 1:
                    # cluster is a line
                    x = [ self._center[0]-m.sqrt(self._sqradius)*self._dir[0][0], self._center[0]+m.sqrt(self._sqradius)*self._dir[0][0] ]
                    y = [ self._center[1]-m.sqrt(self._sqradius)*self._dir[0][1], self._center[1]+m.sqrt(self._sqradius)*self._dir[0][1] ]
                    z = [ self._center[2]-m.sqrt(self._sqradius)*self._dir[0][2], self._center[2]+m.sqrt(self._sqradius)*self._dir[0][2] ]
                    ax.plot(x,y,z,color = color, linewidth = 10)
                elif self.get_dim() == 2:
                    # cluster is a plane
                    theta = np.linspace(0,2*m.pi, 100)
                    coeff1 = m.sqrt(self._sqradius)*np.cos(theta)
                    coeff2 = m.sqrt(self._sqradius)*np.sin(theta)
                    x = self._center[0] * np.ones_like(theta) + self._dir[0][0]*coeff1 + self._dir[1][0]*coeff2
                    y = self._center[1] * np.ones_like(theta) + self._dir[0][1]*coeff1 + self._dir[1][1]*coeff2
                    z = self._center[2] * np.ones_like(theta) + self._dir[0][2]*coeff1 + self._dir[1][2]*coeff2
                    ax.plot(x,y,z,color = color)
                elif self.get_dim() == 3:
                    # cluster is the 3D space, simply draw the sphere's surface
                    phi,psi = np.mgrid[0:2*np.pi:20j, 0:np.pi:10j]
                    x = m.sqrt(self._sqradius)*np.cos(phi)*np.sin(psi)
                    y = m.sqrt(self._sqradius)*np.sin(phi)*np.sin(psi)
                    z = m.sqrt(self._sqradius)*np.cos(psi)
                    x = x + self._center[0]
                    y = y + self._center[1]
                    z = z + self._center[2]
                    ax.plot_wireframe(x,y,z,color=color)
                else :
                    # cluster dimension > space dimension
                    raise(ValueError("Unrecognized cluster's dimension : "+str(self.get_dim()))+ " in 3D space")

                ax.scatter(self._center[0], self._center[1], self._center[2], color = color, marker = 'x', s = 50)

            else:
                # space dimension > 3
                raise(ValueError("Plot only supported in 2D or 3D"))

        else:
            # Given columns to plot
            if len(plot_indices) == 2: # 2D

                # deal with figax
                if figax is None:
                    fig = plt.figure()
                    ax = fig.add_subplot()
                    plt.axis('equal')
                else:
                    fig,ax = figax

                # plot 2D

                proj_center = [self._center[plot_indices[0]], self._center[plot_indices[1]]]
                proj_basis = np.array([[self._dir[i][plot_indices[0]],self._dir[i][plot_indices[1]]] for i in range(self.get_dim())])
                rank = np.linalg.matrix_rank(proj_basis)

                if rank == 0:
                    # cluster is orthogonal to the plane
                    # nothing to do, center will be plotted afterwards
                    pass
                elif rank == 1:
                    # cluster is a line
                    x = [ proj_center[0]-m.sqrt(self._sqradius)*proj_basis[0,0], proj_center[0]+m.sqrt(self._sqradius)*proj_basis[0,0] ]
                    y = [ proj_center[1]-m.sqrt(self._sqradius)*proj_basis[0,1], proj_center[1]+m.sqrt(self._sqradius)*proj_basis[0,1] ]
                    ax.plot(x,y,color = color, linewidth = 4)
                elif rank == 2:
                    # cluster is the plane, one simply has to draw the ball's boundary
                    # will print a true circle, which may be a poor approximation for an ellipsoidal cluster after projection
                    theta = np.linspace(0,2*m.pi, 200)
                    x = proj_center[0] * np.ones_like(theta) + m.sqrt(self._sqradius)*np.cos(theta)
                    y = proj_center[1] * np.ones_like(theta) + m.sqrt(self._sqradius)*np.sin(theta)
                    ax.plot(x,y,color = color, linewidth = 4)
                else :
                    # cluster dimension > space dimension
                    raise(ValueError("Unrecognized cluster's dimension : "+str(self.get_dim()))+ " in 2D space")

                ax.scatter(proj_center[0], proj_center[1], color = color, marker = 'x', s = 50)

            elif len(plot_indices) == 3: #3D

                # deal with figax
                if figax is None:
                    fig = plt.figure()
                    ax = fig.add_subplot(projection='3d')
                    ax.set_xlim3d(-5,5)
                    ax.set_ylim3d(-5,5)
                    ax.set_zlim3d(-5,5)
                else:
                    fig,ax = figax

                # plot 3D
                proj_center = [self._center[plot_indices[0]], self._center[plot_indices[1]], self._center[plot_indices[2]]]
                proj_basis = np.array([[self._dir[i][plot_indices[0]],self._dir[i][plot_indices[1]],self._dir[i][plot_indices[2]]] for i in range(self.get_dim())])
                rank = np.linalg.matrix_rank(proj_basis)

                if rank == 0:
                    # cluster is orthogonal to the plane
                    # nothing to do, center will be plotted afterwards
                    pass
                elif rank == 1:
                    # cluster is a line
                    x = [ proj_center[0]-m.sqrt(self._sqradius)*proj_basis[0,0], proj_center[0]+m.sqrt(self._sqradius)*proj_basis[0,0] ]
                    y = [ proj_center[1]-m.sqrt(self._sqradius)*proj_basis[0,1], proj_center[1]+m.sqrt(self._sqradius)*proj_basis[0,1] ]
                    z = [ proj_center[2]-m.sqrt(self._sqradius)*proj_basis[0,2], proj_center[2]+m.sqrt(self._sqradius)*proj_basis[0,2] ]
                    ax.plot(x,y,z,color = color, linewidth = 10)
                elif rank == 2:
                    # cluster is a plane
                    # will print a true circle, which may be a poor approximation for an ellipsoidal cluster after projection
                    theta = np.linspace(0,2*m.pi, 100)
                    coeff1 = m.sqrt(self._sqradius)*np.cos(theta)
                    coeff2 = m.sqrt(self._sqradius)*np.sin(theta)
                    x = proj_center[0] * np.ones_like(theta) + proj_basis[0,0]*coeff1 + proj_basis[1,0]*coeff2
                    y = proj_center[1] * np.ones_like(theta) + proj_basis[0,1]*coeff1 + proj_basis[1,1]*coeff2
                    z = proj_center[2] * np.ones_like(theta) + proj_basis[0,2]*coeff1 + proj_basis[1,2]*coeff2
                    ax.plot(x,y,z,color = color)
                elif rank == 3:
                    # cluster is the 3D space, simply draw the sphere's surface
                    phi,psi = np.mgrid[0:2*np.pi:20j, 0:np.pi:10j]
                    x = m.sqrt(self._sqradius)*np.cos(phi)*np.sin(psi)
                    y = m.sqrt(self._sqradius)*np.sin(phi)*np.sin(psi)
                    z = m.sqrt(self._sqradius)*np.cos(psi)
                    x = x + proj_center[0]
                    y = y + proj_center[1]
                    z = z + proj_center[2]
                    ax.plot_wireframe(x,y,z,color=color)
                else :
                    # cluster dimension > space dimension
                    raise(ValueError("Unrecognized cluster's dimension : "+str(self.get_dim()))+ " in 3D space")

                ax.scatter(proj_center[0], proj_center[1], proj_center[2], color = color, marker = 'x', s = 50)

            else:
                # space dimension > 3
                raise(ValueError("Plot only supported in 2D or 3D"))

        if figax is None:
            plt.show(); plt.clf()


    def plot_points_and_cluster(self, data, istart, istop, plot_indices = None, color1 = "red", color2 = "orange", figax = None):
        """Plot clusters in 2D or 3D, and associated points of data[istart,istop] using matplotlib.pyplot.

        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
            istart (int) : first index to consider
            istop (int) : last index to consider (excluded)
            plot_indices (int list) : indices of columns to plot - default = 'None' plots all columns if possible
            color1 : a matplotlib-recognized color for the cluster - default = 'red'
            color2 : a matplotlib-recognized color for the points - default = 'orange'
            figax : either None (default), or a tuple (fig, ax) as defined in the matplotlib framework. If None, then the cluster in directly plotted and shown on a new figure, else, it is added to the given (fig, ax) and matplotlib.pyplot.show() is not called.

        RETURNS :
            None
        """
        if not check_indices(data, istart, istop):
            raise(ValueError("Unusable indices"))

        if plot_indices is None:
            if np.shape(data)[1] == 2: # 2D
                # deal with figax
                if figax is None:
                    fig = plt.figure()
                    ax = fig.add_subplot()
                    plt.axis('equal')
                else:
                    fig,ax = figax

                # plot 2D
                ax.scatter(data[istart:istop,0], data[istart:istop,1], c = color2, s=10)
            elif np.shape(data)[1] == 3: # 3D
                # deal with figax
                if figax is None:
                    fig = plt.figure()
                    ax = fig.add_subplot(projection='3d')
                    ax.set_xlim3d(-5,5)
                    ax.set_ylim3d(-5,5)
                    ax.set_zlim3d(-5,5)
                else:
                    fig,ax = figax
                ax.scatter(data[istart:istop,0], data[istart:istop,1], data[istart:istop,2], c = color2, s=10)
            else:
                raise(ValueError("You did not give specific columns to plot. I tried to plot in dimension "+str(self.get_dim())+" and failed. (Warning: Python 3D plot is deficient for some examples.)"))

            #self.plot_cluster_geometry(plot_indices = plot_indices, color = color1, figax = (fig,ax))
            # with plot_indices
            ## xfc: commented out to resolve conflict: if needed????
            if len(self._center) <= 3:
                self.plot_cluster_geometry(plot_indices = plot_indices, color = color1, figax = (fig,ax))

        # plot_indices passed
        else:
            if len(plot_indices) == 2: # 2D
                # deal with figax
                if figax is None:
                    fig = plt.figure()
                    ax = fig.add_subplot()
                    plt.axis('equal')
                else:
                    fig,ax = figax

                # plot 2D
                ax.scatter(data[istart:istop,plot_indices[0]], data[istart:istop,plot_indices[1]], c = color2, s=10)

            elif len(plot_indices) == 3: # 3D
                # deal with figax
                if figax is None:
                    fig = plt.figure()
                    ax = fig.add_subplot(projection='3d')
                    #ax.set_xlim3d(-5,5)
                    #ax.set_ylim3d(-5,5)
                    #ax.set_zlim3d(-5,5)
                    ax.set_box_aspect(aspect=(1, 1, 1))
                else:
                    fig,ax = figax

                # plot 3D
                ax.scatter(data[istart:istop,plot_indices[0]], data[istart:istop,plot_indices[1]], data[istart:istop,plot_indices[2]], c = color2, s=10)

            else:
                raise(ValueError("You gave specific columns to plot. I tried to plot in dimension "+str(len(plot_indices))+" and failed. (Warning: Python 3D plot is deficient for some examples.)"))

            self.plot_cluster_geometry(plot_indices = plot_indices, color = color1, figax = (fig,ax))

        if figax is None:
            plt.axis('equal')
            plt.show(); plt.clf()

    ### PRIVATE METHODS
    # The naming "_method" or "_attribute" does not create any notion of privacy (since privacy is not implemented in python) but should be an indicator to programmers that this is for internal use only

    # RQ : One could use the python implemented "name mangling" (__method or __attribute) to simulate privacy. This way, instance.__method() would not be recognized, but it is not private since onecould access it with instance._classname__method()
    def _fit_center(self, data, istart, istop):
       # xfc tentative
       if not check_indices(data, istart, istop):
            raise(ValueError("Unusable indices"))

       projected_data = [self._projection_coordinates(data[i]) for i in range(istart, istop)]
       barycenter = self.m_solver(projected_data, istart, istop)
       self.set_center(self._lifted_point(barycenter))
       self._update_radius(data,istart,istop)


    def _fit_subspace(self, data, istart, istop):
        """Fits the subspace directions to the data points.

        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
            istart (int) : first index to consider
            istop (int) : last index to consider (excluded)

        RETURNS :
            None
        """
        if not check_indices(data, istart, istop):
            raise(ValueError("Unusable indices"))

        # centering step
        c = np.ones((istop-istart,1))
        centeredpoints = data[istart:istop,:] - c @ np.reshape(self._center,(1,-1))

        # perform svd
        u,s,vh = np.linalg.svd(centeredpoints)

        # RQ : Is there a way to perform SVD on a submatrix without slicing it before ? Just like giving the whole matrix with indices istart, istop, jstart, jstop ? And to do this plus the centering before ?
        # The objective of this would be to avoid the slicing step... I do not know if this would be possible and even interesting

        # update stored directions
        self.set_dir(vh[:self.get_dim(),:])

    def _lifted_point(self, coord):
        """Lifts back a point to the cluster subspace, using its coordinates in the orthonormal basis self._dir

        ARGUMENTS :
            coord (numpy.ndarray) : coordinates of the point in the orthonormal basis self._dir

        RETURNS :
            lifted_point (numpy.ndarray) : point in the ambient space (on the affine subspace defined by the center and th directions of the cluster)
        """

        lifted_point = self._center + np.sum([coord[i] * self._dir[i] for i in range(self.get_dim())], axis = 0)
        return lifted_point

    def _projection_coordinates(self, point):
        """Coordinates of the orthogonal projection  of point in the cluster subspace basis _dir. The projected point has the expression : self._center + proj_coord * self._dir

        ARGUMENTS :
            point (numpy.ndarray) : point to be projected

        RETURNS :
            proj_coord (numpy.ndarray) : coordinates of the orthogonally projected point in the subspace orthonormal basis self._dir
        """
        proj_coord = np.array([np.vdot(point - self._center, self._dir[i]) for i in range(self.get_dim())])
        return proj_coord

    def _update_radius(self, data, istart, istop):
        """Computes the variance estimate of the points of data[istart,istop], once projected onto the affine subspace of the cluster, with respect to the cluster center. Then update squared radius.

        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
            istart (int) : first index to consider
            istop (int) : last index to consider (excluded)

        RETURNS :
            None
        """
        if not check_indices(data, istart, istop):
            raise(ValueError("Unusable indices"))

        n = istop - istart
        sigma2 = 0
        for i in range(istart, istop):
            sigma2 += np.linalg.norm( self._projection_coordinates(data[i]) )**2
        sigma2 = 1/(n-1) * sigma2
        # update stored cluster radius
        self.set_sqradius(self._eta * sigma2)

    ### PUBLIC METHODS

    def BIC(self, data, istart, istop):
        """Returns the Bayesian Information Criterion for the cluster and data[istart,istop].

        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
            istart (int) : first index to consider
            istop (int) : last index to consider (excluded)

        RETURNS :
            bic (float) : the Bayesian Information Criterion

        """
        if not check_indices(data, istart, istop):
            raise(ValueError("Unusable indices"))

        n = istop - istart
        rss = self.RSS(data, istart, istop)
        dim = self._center.shape[0]
        param = dim * (1 + self.get_dim()-1) # NB: remove one since vectors are unit norm
        k = 1 + m.log(m.pi/2)
        # print(rss)
        rss = max(1e-9, rss) # threshold to avoid math domain error
        bic = m.log(n) * param + n * m.log(rss/n) + n*k

        return bic

    def fit_iterative(self, data, istart, istop):
        """Fits the cluster to the data points.

        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
            istart (int) : first index to consider
            istop (int) : last index to consider (excluded)

        RETURNS :
            None
        """
        if not check_indices(data, istart, istop):
            raise(ValueError("Unusable indices"))

        # CHEAT ? : init at the barycenter
        center_init = np.mean(data[istart:istop,:], axis = 0)
        self.set_center(center_init)

        # copy the cluster for convergence test
        oldcluster = deepcopy(self)

        # repeat until convergence
        maxiterations = 50
        i = 1

        while i < maxiterations:
            self._fit_subspace(data, istart, istop)
            self._fit_center(data, istart, istop)

            if self == oldcluster: # cf method __eq__ is class cluster
                break
            else:
                i += 1
                oldcluster = deepcopy(self)

    def fit_simple(self, data, istart, istop):
        """Fits the cluster to the data points.

        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
            istart (int) : first index to consider
            istop (int) : last index to consider (excluded)

        RETURNS :
            None
        """
        ### FASTER THAN ITERATIVE FIT SINCE WE ONLY PERFORM ONE STEP

        if not check_indices(data, istart, istop):
            raise(ValueError("Unusable indices"))

        # initiate at the barycenter
        center_init = np.mean(data[istart:istop,:], axis = 0)
        self.set_center(center_init)
        # fit the subspace directions
        self._fit_subspace(data, istart, istop)
        # fit the center on the subspace
        self._fit_center(data, istart, istop)

    def fit(self, data, istart, istop):
        """Temporary method to wrap both fit methods --- TO REMOVE IN THE FINAL VERSION"""
        self.fit_simple(data, istart, istop)

    def RSS(self, data, istart, istop):
        """Returns the sum of squared distances from points of data[istart,istop] to the cluster.

        ARGUMENTS :
            data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
            istart (int) : first index to consider
            istop (int) : last index to consider (excluded)

        RETURNS :
            rss (float) : the RSS, ie sum of squared distance from the points to the cluster

        """
        if not check_indices(data, istart, istop):
            raise(ValueError("Unusable indices"))

        rss = 0
        for i in range(istart, istop):
            temp = self.sqdist(data[i])
            if temp < 0:
                print(temp)
            rss += temp
        return rss

    def sqdist(self, point):
        """Returns squared distance from a point to the cluster

        ARGUMENTS :
            point (numpy.ndarray) : point whose dstance to the cluster is computed

        RETURNS :
            dist (float) : distance according to the SESC definition
        """
        projvec_sqnorm = np.linalg.norm(self._projection_coordinates(point))**2 # distance within the subspace
        perpvec_sqnorm = np.linalg.norm(point - self._center)**2 - projvec_sqnorm # distance normal to the subspace

        dist = perpvec_sqnorm + self._mu *  max(0, projvec_sqnorm - self._sqradius)
        dist = abs(dist) # avoids numerical errors
        return (dist)

    def points_inside(self, data, istart, istop):
        '''Number of points which do not contribute to the cost function'''
        if not check_indices(data, istart, istop):
            raise(ValueError("Unusable indices"))
        res = 0
        for i in range(istart, istop):
            if self.sqdist(data[i]) <= self.get_sqradius():
                res += 1
        return res
