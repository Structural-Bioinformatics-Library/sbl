#regular expressions
import re

#system dependent 
import sys

#os depedent
import os

import math
import numpy

#A conformation is an array of coordinates.
class lRMSD:

    dimension = 3

    @staticmethod
    def __make_matrix_from_conformation__(C):

        M = numpy.zeros(shape=(lRMSD.dimension, len(C)/lRMSD.dimension))
        for i in range(len(C)):
            M.itemset((i%3, i/3), C[i])
        return M

    @staticmethod
    def __get_centroid__(M):

        return M.mean(1)

    @staticmethod
    def __get_centered_matrix__(M, centroid):

        centered = numpy.zeros(shape=M.shape)

        for x in range(M.shape[0]):
            for y in range(M.shape[1]):
                centered.itemset((x, y), M.item((x, y)) - centroid.item(x))

        return centered

    #Align M_1 over M_2
    @staticmethod
    def __get_aligned_matrix__(M_1, M_2):
        
        centroid_1 = lRMSD.__get_centroid__(M_1)
        centroid_2 = lRMSD.__get_centroid__(M_2)
        
        centered_1 = lRMSD.__get_centered_matrix__(M_1, centroid_1)
        centered_2 = lRMSD.__get_centered_matrix__(M_2, centroid_2)

        #Covarience matrix
        A = centered_1.dot(centered_2.transpose())

        #SVD Decomposition
        U, D, Vt = numpy.linalg.svd(A)
        V = Vt.transpose()
        T = U.dot(V)

        #Optimal rotation
        E = numpy.identity(lRMSD.dimension)
        if numpy.linalg.det(T) < 0:
            E.itemset((lRMSD.dimension - 1, lRMSD.dimension - 1), -1)
        R = V.dot(E.dot(U.transpose()))

        #Rotate M_1 to M_2
        R_1 = R.dot(centered_1)
        
        #Align M_2 over M_1
        aligned_2 = numpy.zeros(shape = M_2.shape)
        for x in range(R_1.shape[0]):
            for y in range(R_1.shape[1]):
                aligned_2.itemset((x, y), centroid_2.item(x) + R_1.item((x, y)))

        return aligned_2

    #Compute the RMSD between the two matrices
    @staticmethod
    def __get_rmsd__(M_1, M_2):
                        
        #Compute the distance between M_2 and M_1
        diff = M_2 - M_1
        distance = 0
        
        for x in range(diff.shape[0]):
            for y in range(diff.shape[1]):
                distance += diff.item((x, y))*diff.item((x, y))

        return math.sqrt(distance/diff.shape[1])

    #Main method
    @staticmethod
    def compute(C_1, C_2):

        M_1 = lRMSD.__make_matrix_from_conformation__(C_1)
        M_2 = lRMSD.__make_matrix_from_conformation__(C_2)

        aligned = lRMSD.__get_aligned_matrix__(M_1, M_2)

        return lRMSD.__get_rmsd__(M_2, aligned)
