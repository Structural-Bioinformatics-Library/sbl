#! /usr/bin/python

import numpy as np
import re
import argparse
import pdb

class DatasetGenerator:
    def __init__(self, center, covariance, points):
        '''
        ARGUMENTS:
            center (numpy.ndarray) : coordinates of mean of the normally distributed clusters
            covariance (numpy.ndarray) : covariance matrices of the normally distributed clusters
            points (numpy.array) : number of poins in each cluster

        MEMBER VARIABLES:
            m_data (np.ndarray): generated set of points

        MEMBER FUNCTIONS:
            get_data(): method for accessing m_data
        '''

        np.random.seed()

        '''number of clusters intended and the dimension of the dataset'''
        nb_clusters = np.shape(center)[0]
        nb_dimensions = np.shape(center)[1]

        '''checking the consistency of the dimensions of the centers, covariance matrices etc.'''
        if np.shape(covariance)[0] != nb_clusters:
            raise(ValueError("The number of centers and the number of covariance matrices do not agree"))
        if np.shape(points)[0] != nb_clusters:
            raise(ValueError("The number of centers and the length of the array denoting number of points in each cluster do not agree"))

        if np.shape(covariance)[1] != nb_dimensions or np.shape(covariance)[2] != nb_dimensions:
            raise(ValueError("Covariance matrices should have rows and columns equal to the number of dimensions"))
        dataset = np.zeros(nb_dimensions)
        for i in range(nb_clusters):
            data = np.random.multivariate_normal(center[i],covariance[i],points[i])
            dataset = np.vstack((dataset,data))
        self.m_data = dataset[1:,:]

    def get_data(self):
        return self.m_data


class DatasetGeneratorUniform:
    def __init__(self, center, width, points):
        '''
        ARGUMENTS:
            center (numpy.ndarray) : coordinates of mean of the uniformly distributed clusters
            width (numpy.ndarray) : max deviation of the cluster in the specified dimension from the mean
            points (numpy.array) : number of poins in each cluster

        MEMBER VARIABLES:
            m_data (np.ndarray): generated set of points

        MEMBER FUNCTIONS:
            get_data(): method for accessing m_data
        '''

        np.random.seed()

        '''number of clusters intended and the dimension of the dataset'''
        nb_clusters = np.shape(center)[0]
        nb_dimensions = np.shape(center)[1]

        '''checking the consistency of the dimensions of the centers, covariance matrices etc.'''
        if np.shape(width)[0] != nb_clusters:
            raise(ValueError("The number of clusters according to the center and width array do not agree"))
        if np.shape(points)[0] != nb_clusters:
            raise(ValueError("The number of centers and the length of array denoting points in each cluster do not agree"))

        if np.shape(width)[1] != nb_dimensions:
            raise(ValueError("The number of dimension of centers and width do not agree"))

        dataset = np.zeros(nb_dimensions)
        for i in range(nb_clusters):
            data = np.random.uniform(center[i] + width[i], center[i] - width[i], size = (points[i], nb_dimensions))
            dataset = np.vstack((dataset,data))
        self.m_data = dataset[1:,:]

    def get_data(self):
        return self.m_data



class DatasetGeneratorSegments:
    def __init__(self, dim, num_points_per_cluster, diam = 1, noise = 0):
        '''
        Generate points on segments of width 2 ([-1,1]) along each of the axes centered at the origin

        ARGUMENTS:
            dim (int) : dimensionality of the generated point cloud
            num_points_per_cluster (int) : no. of points in each cluster
            noise (float) : the spread of the clusters in the directions other than the one defining the subspace cluster

        MEMBER VARIABLES:
            m_data (np.ndarray): generated set of points

        MEMBER FUNCTIONS:
            get_data(): method for accessing m_data
        '''
        np.random.seed()
        self.dim = dim
        self.data = DatasetGeneratorUniform(np.zeros((dim,dim)),
                                            noise*np.ones((dim,dim)) + (1 - noise)*np.identity(dim),
                                            [num_points_per_cluster for i in range(dim)]).get_data()
    def get_data(self):
        return self.data


class DatasetGeneratorAffineMixture:
    def __init__(self, dim_list, points, noise = 0):
        '''
        ARGUMENTS:
            dim_list (numpy.array) : list of dimensions of the affine subspace clusters
            points (numpy.array) : list of points in each cluster
            noise (float) : the spread of the clusters in the directions other than the ones defining the subspace clusters

        MEMBER VARIABLES:
            m_data (np.ndarray): generated set of points
            dim (int) : dimensionality of the point cloud

        MEMBER FUNCTIONS:
            get_data(): method for accessing m_data
        '''

        '''checking the consistency of the data'''
        if len(dim_list) != len(points):
            raise(ValueError("Length of the first and second arguments should match"))

        np.random.seed()
        self.dim = 0
        for dim in dim_list:
            self.dim += dim
        dataset = np.zeros(self.dim)
        cummulative_dim = 0
        for i in range(len(dim_list)):
            center = np.zeros((1,self.dim))
            width = noise * np.ones((1,self.dim))
            for j in range(cummulative_dim, cummulative_dim + dim_list[i]):
                width[0][j] = 1
            new_data = DatasetGeneratorUniform(center, width, [points[i]]).get_data()
            dataset = np.vstack((dataset, new_data))
            cummulative_dim += dim_list[i]
        self.m_data = dataset[1:,:]
    def get_data(self):
        return self.m_data




# data = DatasetGeneratorAffineMixture([2,2,4], [200,200,200])


# data = DatasetGeneratorUniform(np.array([[1,2],[7,8]]),np.array([[1,1],[1,1]]),np.array([200,200]))

# data = DatasetGenerator(np.zeros((10,10)), 0.01*np.ones((10,10)) + 0.99*np.identity(10), [200 for i in range(10)])

# for i in data.get_data():
#     for j in i:
#         print(j, end=" ")
#     print("")

class Data_generator(object):

    # choose the solver to be used throughout the simulation
    def __init__(self, options):
        self.options = options

    def run(self):
        model = self.options.model
        dim = self.options.dimension
        num = self.options.num_points
        diam = self.options.diameter
        noise = self.options.noise

        ofname = "%s-dim%s-N%s-diam%s-noise%s.txt" % (model, dim, num, re.sub("\.", "dot", str(diam)), re.sub("\.", "dot", str(noise)))

        if self.options.model == "segments":
            data = DatasetGeneratorSegments(dim, num, diam, noise).get_data()
            np.savetxt(ofname, data)
            print(ofname)

# options for using from the command line
################################################################################
parser = argparse.ArgumentParser(description='My parser')
# input filename ifname
parser.add_argument("-m", "--model", dest="model", help="Model name")
parser.add_argument("-d", "--dim", dest="dimension", type=int, help="Ambient space dimension")
parser.add_argument("-n", "--num_points", dest="num_points", type=int, default=100, help="Num points")
parser.add_argument("--noise",  dest="noise", type=float, default=0, help="Noise")
parser.add_argument("--diam",  dest="diameter", type=float, default=2, help="Diameter")

options = parser.parse_args()
proj   = Data_generator(options)
proj.run()

# todo xfc: integrate the new generator class with the command line interface
