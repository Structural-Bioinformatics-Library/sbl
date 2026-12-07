import math
import numpy as np
import random
import pdb
import os
from datetime import datetime

import statistics
import matplotlib.pyplot as plt


#i################################################################################
##\sbl_add_package_main_class{Cluster_spherical, SBL::SESC_tools::SESC_tools,
##  Long: this class bla bla, and also bla bla
##  Short: this class bla bla, and also bla bla
## }
#i################################################################################


class SESC_tools:

    @staticmethod
    def transform_points(X,eta):
        """
        Parameters
        ----------
        X : np.ndarray of shape (n, d)
        Input points
        eta : float
        Parameter eta

        Returns
        -------
        C : np.ndarray of shape (n, d)
        Transformed points
        R : np.ndarray of shape (n,)
        Values computed per point
        """
        n, d = X.shape
        eta_prime = (n/(n-1))*eta # eta_prime

        # Compute barycenter
        x_bar = np.mean(X, axis=0)

        # Compute C
        C = (X - eta_prime * x_bar) / (1 - eta_prime)

        # Precompute norms squared
        norms_sq = np.sum(X**2, axis=1)  # shape (n,)
        avg_norm_sq = np.mean(norms_sq)

        # Compute R
        diff = X - eta_prime*x_bar
        diff_norm_sq = np.sum(diff**2, axis=1)

        R = np.sqrt((diff_norm_sq /( (1 - eta_prime)**2)) - ((norms_sq - eta_prime* avg_norm_sq) / (1 - eta_prime)))
        return C, R


    @staticmethod
    def transform_pointsPython(X, eta):
        """
        Parameters
        ----------
        X : np.ndarray of shape (n, d)
        Input points
        eta : float
        Parameter eta

        Returns
        -------
        C : np.ndarray of shape (n, d)
        Transformed points
        R : np.ndarray of shape (n,)
        Values computed per point
        """
        n, d = X.shape
        eta_prime = (n/(n-1))*eta # eta_prime

        # Compute barycenter
        x_bar = np.mean(X, axis=0)

        # Compute C
        C = (X - eta_prime * x_bar) / (1 - eta_prime)

        # Precompute norms squared
        norms_sq = np.sum(X**2, axis=1)  # shape (n,)
        avg_norm_sq = np.mean(norms_sq)

        # Compute R
        diff = X - eta_prime*x_bar
        diff_norm_sq = np.sum(diff**2, axis=1)

        R = np.sqrt((diff_norm_sq /( (1 - eta_prime)**2)) - ((norms_sq - eta_prime* avg_norm_sq) / (1 - eta_prime)))
        return C, R





    # OLD ???

    @staticmethod
    def nearest_pair(data, seeds_indices):
        d2min = -1
        best = None
        for i in range(len(seeds_indices)):
            for j in range(i+1, len(seeds_indices)):
                d2 = np.sum(np.square(data[seeds_indices[i]]-data[seeds_indices[j]]))
                if d2min == -1:
                    d2min = d2; best = (i,j)
                else:
                    if d2<d2min:
                        d2min = d2; best = (i,j)
        return (best, d2min)


    @staticmethod
    # take K samples out of n
    def subsample(samples, K):
        (n,d) = samples.shape
        assert(K<=n)


        # microsecond level seed
        seed = int(datetime.now().microsecond)
        np.random.seed(seed = seed)
        perm = np.random.permutation(range(0,n)) # flat array

        subsampling = []
        for i in range(0,K):
            subsampling.append( samples[ perm[i] ] )
        return np.array(subsampling)

    # EStimate the diameter using K or sqrt(N) samples
    @staticmethod
    def estimate_diameter(samples, K = None):
        # take sqrt samples
        (n,d) = samples.shape
        if K is None:
            k = int(math.sqrt(n))
        else:
            assert(K <= n)
            k = K
        sampling = SESC_tools.subsample(samples, k)

        # Iterate through all pairs of points
        dmax = 0
        for i in range(0, k):
            for j in range(i + 1, k):
                distance = np.linalg.norm(samples[i] - samples[j])
                # Update dmax if current distance is greater
                if distance > dmax:
                    dmax = distance
        return dmax

    @staticmethod
    def project_point_onto_hyperplane(point, normal_vector, bias):
        """
        Project a point onto a hyperplane defined by its normal vector and bias.

        Parameters:
            point (numpy.ndarray): The point to be projected onto the hyperplane.
            normal_vector (numpy.ndarray): The normal vector of the hyperplane.
            bias (float): The bias term of the hyperplane equation.

        Returns:
            numpy.ndarray: The projected point onto the hyperplane.
        """

        # normalize the vector
        norm = np.linalg.norm(normal_vector)
        assert(norm>0)
        normal_vector = normal_vector / norm

        # Calculate the signed distance of the point to the hyperplane
        distance = np.dot(point, normal_vector) + bias
        # Project the point onto the hyperplane
        projected_point = point - distance * normal_vector
        return projected_point

    @staticmethod
    def project_points_onto_hyperplane(points, normal_vector, bias):
        (n,d) = points.shape
        pps = []
        for i in range(0,n):
            pp = SESC_tools.project_point_onto_hyperplane(points[i], normal_vector, bias)
            pps.append(pp)
        return np.array(pps)

    @staticmethod
    def variance_of_distances_to_com(points):
        com = np.mean(points, axis = 0)
        d2 = np.sum(np.square(points-com), axis=1)
        d = np.sqrt(d2)
        return statistics.median(d)
