
import numpy as np
import re
import pdb

from sklearn.datasets import make_spd_matrix
class Individual_data_generator:
    def __init__(self):
        self.m_data = None
        self.m_ofname = None

    def save_data(self):
        assert(self.m_data is not None and self.m_ofname is not None)
        np.savetxt(self.m_ofname, self.m_data)
        return self.m_ofname

    def get_data(self):
        return self.m_data

    def get_ofname(self):
        return self.m_ofname

class Randgen_mixture_of_gaussian_generic_d(Individual_data_generator):
    def __init__(self, centers, num_points, covariances=None, max_dim=None):
        '''
        ARGUMENTS:
            centers (numpy.ndarray) : coordinates of mean of the normally distributed clusters
            num_points (numpy.array) : number of poins in each cluster
            covariances (numpy.ndarray) : covariance matrices of the normally distributed clusters

        MEMBER VARIABLES:
            m_data (np.ndarray): generated set of points

        MEMBER FUNCTIONS:
            get_data(): method for accessing m_data
        '''


        np.random.seed()

        '''number of clusters intended and the dimension of the dataset'''
        assert(centers.ndim==2)
        nb_clusters = np.shape(centers)[0]

        if max_dim:
            nb_dimensions = max_dim
        else:
            nb_dimensions = np.shape(centers)[1]

        '''checking the consistency of the dimensions of the centers, covariance matrices etc.'''
        if covariances is not None and np.shape(covariances)[0] != nb_clusters:
            raise(ValueError("The number of centers and the number of covariance matrices do not agree"))

        if np.shape(num_points)[0] != nb_clusters:
            raise(ValueError("The number of centers and the length of the array denoting number of points in each cluster do not agree"))

        if covariances is None:
            # random symmetric, positive-definite matrix: used as covariance matrix
            for i in range(nb_clusters):
                covariances.append(make_spd_matrix(n_dim=centers[i].shape[0]))

        dataset = np.zeros(nb_dimensions).reshape((1, nb_dimensions))


        for i in range(nb_clusters):
            eigenvals, eigenvecs = np.linalg.eig(covariances[i])
            # xfc to gui: no, could be  a gaussian in d<D
            # assert(np.all(eigenvals > 0))

            B = eigenvecs @ np.diag(eigenvals)

            dim_i = centers[i].shape[0]

            # gen the nx3 ndarray
            Z = np.random.multivariate_normal(np.zeros(dim_i), np.sqrt(np.diag( np.ones(dim_i) )), num_points[i])

            # General Gaussian reads as X = B*Z+center
            data = np.transpose(B @ np.transpose(Z)) + centers[i]

            # possibly pad zeros if dimenions is not max_dim
            if max_dim is not None:
                zeros = np.zeros( (num_points, max_dim-dim_i) ) # 0 in the missing dimensions
                data = np.concatenate( (data, zeros), axis=1 )

            dataset = np.concatenate( (dataset,data), axis=0)
        self.m_data = dataset[1:,:]
        self.m_ofname = "gaussian-generic-d%d-N%d.asc" % (nb_dimensions, self.m_data.shape[1])


class Randgen_mixture_of_gaussian_axis_aligned_d(Individual_data_generator):
    def __init__(self, centers, variances, num_points, max_dim=None):
        '''
        ARGUMENTS:
            centers (numpy.ndarray) : coordinates of mean of the normally distributed clusters
            variances (numpy.ndarray) : variance vectors of the normally distributed clusters
            num_points (numpy.array) : number of poins in each cluster

        MEMBER VARIABLES:
            m_data (np.ndarray): generated set of points

        MEMBER FUNCTIONS:
            get_data(): method for accessing m_data
        '''

        np.random.seed()

        '''number of clusters intended and the dimension of the dataset'''
        assert(centers.ndim==2)
        nb_clusters = np.shape(centers)[0]

        if max_dim:
            nb_dimensions = max_dim
        else:
            nb_dimensions = np.shape(centers)[1]

        covariances = np.stack( [np.diag(var) for var in variances], axis=0) # mat from the variances vectors

        '''checking the consistency of the dimensions of the centers, covariance matrices etc.'''
        if np.shape(covariances)[0] != nb_clusters:
            raise(ValueError("The number of centers and the number of covariance matrices do not agree"))

        if np.shape(num_points)[0] != nb_clusters:
            raise(ValueError("The number of centers and the length of the array denoting number of points in each cluster do not agree"))



        dataset = np.zeros(nb_dimensions).reshape((1, nb_dimensions))
        for i in range(nb_clusters):
            dim_i = centers[i].shape[0]
            data = np.random.multivariate_normal(centers[i], covariances[i], num_points[i])
            # possibly pad zeros if dimenions is not max_dim
            if max_dim is not None:
                zeros = np.zeros( (num_points[i], max_dim-dim_i) ) # 0 in the missing dimensions
                data = np.concatenate( (data, zeros), axis=1 )

            #dataset = np.vstack((dataset,data))
            dataset = np.concatenate( (dataset,data), axis=0)
        self.m_data = dataset[1:,:]
        self.m_ofname = "gaussian-axis-aligned-d%d-N%d.asc" % (nb_dimensions, self.m_data.shape[1])


class Randgen_mixture_of_uniform_in_box_d(Individual_data_generator):
    def __init__(self, centers, widths, num_points, max_dim=None):
        '''
        Generates uniformly at random in a box center-width,center+width, in dimension dim

        ARGUMENTS:
            centers (numpy.ndarray) : coordinates of mean of the uniformly distributed clusters
            widths (numpy.ndarray) : max deviation of the cluster in the specified dimension from the mean
            num_points (numpy.array) : number of poins in each cluster

        MEMBER VARIABLES:
            m_data (np.ndarray): generated set of num_points

        MEMBER FUNCTIONS:
            get_data(): method for accessing m_data
        '''

        np.random.seed()

        '''number of clusters intended and the dimension of the dataset'''
        assert(centers.ndim==2)
        nb_clusters = np.shape(centers)[0]
        # small dim cluster embedded in higher dim space
        if max_dim:
            nb_dimensions = max_dim
        else:
            nb_dimensions = np.shape(centers)[1]

        '''checking the consistency of the dimensions of the centers, covariance matrices etc.'''
        if np.shape(widths)[0] != nb_clusters:
            raise(ValueError("The number of clusters according to the center and width array do not agree"))
        if np.shape(num_points)[0] != nb_clusters:
            raise(ValueError("The number of centers and the length of array denoting num_points in each cluster do not agree"))
        #if np.shape(widths)[1] != nb_dimensions:
        #    raise(ValueError("The number of dimension of centers and width do not agree"))

        dataset = np.zeros(nb_dimensions).reshape((1, nb_dimensions)) # to set the shape
        for i in range(nb_clusters):
            dim_i = centers[i].shape[0]
            # nb: size: output shape (s_1,\dots, s_d), with Prod s_i samples generated overall
            # data: np.ndarray  of shape (num_points, dimension)
            # exple with dim=3: np.random.uniform: low=xyz_min, high=xyz_max
            data = np.random.uniform(centers[i] + widths[i], centers[i] - widths[i], size = (num_points[i], dim_i))
            # possibly pad zeros if dimenions is not max_dim
            if max_dim is not None:
                zeros = np.zeros( (num_points[i], max_dim-dim_i) ) # 0 in the missing dimensions
                data = np.concatenate( (data, zeros), axis=1 )

            # dataset = np.vstack((dataset,data))
            dataset = np.concatenate( (dataset, data), axis=0)
        self.m_data = dataset[1:,:] # 1: since we put a row of zeros to begin with
        self.m_ofname = "boxd-d%d-N%d.asc" % (nb_dimensions, self.m_data.shape[1])


class Randgen_cross_d(Individual_data_generator):
    def __init__(self, center, num_points, diam = 1, noise = 0, max_dim=None):
        '''
        Generate points on segments of length 2 ([-diam,diam]) along each of the axes centered at the origin--in dimension dim

        ARGUMENTS:
            dim (int) : dimensionality of the generated point cloud
            num_points (int) : no. of points in total
            noise (float) : the spread of the clusters in the directions other than the one defining the subspace cluster

        MEMBER VARIABLES:
            m_data (np.ndarray): generated set of points

        MEMBER FUNCTIONS:
            get_data(): method for accessing m_data
        '''
        np.random.seed()
        dim = center.shape[1]
        centers = np.zeros(dim).reshape((1,dim))
        for i in range(0, dim):
            centers = np.concatenate( (centers, center), axis=0)
        centers = centers[1:,]

        nn  = int(num_points/dim)
        num_points_vec = [nn for i in range(dim-1)]
        num_points_vec.append(num_points-(dim-1)*nn)
        self.m_data = Randgen_mixture_of_uniform_in_box_d(centers, # np.zeros((dim,dim)),
                                                          noise*diam*np.ones((dim,dim)) + diam*(1 - noise)*np.identity(dim),
                                                          num_points_vec, max_dim).get_data()
        self.m_ofname = "crossd-d%d-N%d.asc" % (dim, self.m_data.shape[1])


# A mixture, each component living in each own dimensions
class Randgen_affine_mixture_independent_dimensions(Individual_data_generator):
    def __init__(self, dim_list, num_points, diam=1, noise = 0):
        '''
        Generates a mixture of todo

        ARGUMENTS:
            dim_list (numpy.array) : list of dimensions of the affine subspace clusters
            num_points (numpy.array) : list of num_points in each cluster
            noise (float) : the spread of the clusters in the directions other than the ones defining the subspace clusters

        MEMBER VARIAbles:
            m_data (np.ndarray): generated set of points
            dim (int) : dimensionality of the point cloud

        member functions:
            get_data(): method for accessing m_data
        '''

        '''checking the consistency of the data'''
        if len(dim_list) != len(num_points):
            raise(valueerror("length of the first and second arguments should match"))

        np.random.seed()
        self.dim = sum(dim_list)

        dataset = np.zeros(self.dim).reshape((1,self.dim))# to set the dimension
        cumulative_dim = 0
        for i in range(len(dim_list)):
            center = np.zeros((1,self.dim))
            # noise in all dimensions
            width = noise * diam * np.ones((1,self.dim))
            # but override the noise for the relevent dimensions
            for j in range(cumulative_dim, cumulative_dim + dim_list[i]):
                width[0][j] = diam

            new_data = Randgen_mixture_of_uniform_in_box_d(center, width, [num_points[i]]).get_data()
            # dataset = np.vstack((dataset, new_data))
            dataset = np.concatenate( (dataset,new_data), axis=0)

            cumulative_dim += dim_list[i]
        self.m_data = dataset[1:,:] # [1: remove first line
        self.m_ofname = "mixture-independent-dimensions.asc"
