# This file contains the definition of the class Clustering, implementing the clustering problem itself

import math as m
import numpy as np
from scipy.linalg import orth
import matplotlib.pyplot as plt
from copy import deepcopy
import sklearn
from sklearn.decomposition import PCA

from sklearn.preprocessing import StandardScaler
import pandas as pd

import pdb

from multiprocess import Process
from time import sleep


# import cluster definitions
from SESC import SESC

class SESC_clustering:
    """The class Clustering implements the whole problem : the data, the clusters, and the optimization procedure.

    ATTRIBUTES :
        PRIVATE :
            _clusters (list) : list containing the k cluster objects
            _data (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
            _partition (list) : list of (k+1) integers, s.t. self._data[self._partition[i]:self._partition[i+1]] is the data corresponding to the i-th cluster
            _plot_indices (int list) : default columns plotted when calling the method plot - default = None plots all
        PUBLIC :
            None

    METHODS :
        BASICS :
            __eq__ # TODO ???
            __init__
            __str__
        GETTERS AND SETTERS :
            get_cluster
            get_clusters
            set_clusters # TODO ???
            get_data
            set_data
            get_nb_clusters
            get_nb_points
            get_partition
            set_partition
        PRIVATE :
            _fit_partition (self) : computes and stores the partition by nearest cluster
            _fit_clusters (self) : fits the clusters on their corresponding data using their fit method
            _get_interval (self, i): returns start and stop indices of the data corresponding to the i-th cluster
            _move (self, oldindex, newindex) : move data line from self._data[oldindex] to self._data[newindex]
            _nearest_cluster (self, index) : returns the cluster index of the nearest cluster from data point self._data[index]
        PUBLIC :
            RSS (self) : computes and returns the sum of squared distances from points to their cluster
            fit (self) : performs the Lloyd-like clustering algorithm # DEAL WITH EMPTY CLUSTERS
            plot (self) : plot the clusters and points
            number_of_points_inside (self) : return the number of points in each cluster that do not contribute anything to the cost function

    """

    ### SIGNIFICATION
    # ? = to be implemented and/or resumed
    # ??? = not sure this needs to be done

    ### MAGIC METHODS

    def __init__(self, data_, clusters_ = None, dimensions_ = None, nb_clusters_ = None, mode = "bfgs", mu_ = 0.3, eta_ = 0.9):
        """Creates an instance of class Clustering

        ARGUMENTS :
            data_ (numpy.ndarray) : dataset of shape (n,d), where n is the number of points, and d the dimension of the ambient space
            WARNING : one of clusters_, dimensions_, and nb_clusters_ has to not be None while both other have to be None
            clusters_ (list) : list containing the k cluster objects
            dimensions_ (list) : list positive integer indicating the dimension of the k clusters and requiring random initialization
            nb_clusters_ (int) : number of clusters to initialize
            plot_indices_ (int list) : indices of columns to plot - default = 'None' plots all columns if possible

        RETURNS :
            Instance of Clustering class
        """
        self._data = np.array(data_)
        self._mode = mode
        self._mu = mu_
        self._eta = eta_

        self._plot_indices = None

        if (not clusters_ is None) and (dimensions_ is None) and (nb_clusters_ is None):
            # initialize with given clusters
            self._clusters = clusters_
        elif (clusters_ is None) and (not dimensions_ is None) and (nb_clusters_ is None):
            # initialize with given dimensions
            # random initialization as k-means ++
            self._clusters = [None]*len(dimensions_)
            self._random_init_pp(len(dimensions_),dimensions = dimensions_,create = True, mu_ = mu_, eta_= eta_)
            # random initialization
        elif (clusters_ is None) and (dimensions_ is None) and (not nb_clusters_ is None):
            # initialize only with given nb of clusters
            # random initialization as k-means ++
            self._clusters = [None]*nb_clusters_
            self._random_init_pp(nb_clusters=nb_clusters_, create = True, mu_ = mu_, eta_= eta_)
        else:
            raise(ValueError("Exactly one of the three arguments dimensions_, clusters_ and nb_clusters_ have to not be None and the other do"))

        _ = self._fit_partition()

    def __str__(self):
        """Returns a string for printing"""
        result = "Clustering instance :" + "\n"

        result = result + "\t" + "_data :" + "\n"
        result = result + "\t\t" + "Shape : " + str(self._data.shape) + "\n"

        result = result + "\t" + "_clusters :" + "\n"
        for i in range(self.get_nb_clusters()):
            result = result + "\t\t" + str(self._clusters[i]) + "\n"

        result = result + "\t" + "_partition :" + "\n"
        result = result + "\t\t" + str(self._partition)

        return result

    ### GETTERS AND SETTERS

    def get_cluster(self, i):
        return self._clusters[i]

    def get_clusters(self):
        return self._clusters

    def set_clusters(self, clusters_):
        # TODO ? Verification of the correctness of clusters ???
        self._clusters = clusters_
        _ = self._fit_partition()

    def get_data(self):
        return self._data

    def set_data(self, data_):
        _, d = data_.shape
        if d == self.get_dim():
            self._data = data_
        else:
            raise(ValueError("Could not change the data with wrong dimension"))

    def get_dim(self) :
        _, d = self._data.shape
        return d

    def get_nb_clusters(self):
        return len(self._clusters)

    def get_nb_points(self):
        n, _ = self._data.shape
        return n

    def get_partition (self):
        return self._partition

    def set_partition (self, partition_):
        if len(partition_) == self.get_nb_clusters() +1 :
            if partition_[0] == 0 and partition_[-1] == self.get_nb_points():
                B1 = True
                B2 = True
                for i in range(self.get_nb_clusters()):
                    B1 = B1 and partition_[i] <= partition_[i+1]
                    B2 = B2 and partition_[i] < partition_[i+1] - 1
                if B1:
                    self._partition = partition_
                    if B2:
                        pass
                    else:
                        print("WARNING : there are empty or single point clusters (set-partition)")
                else:
                    raise(ValueError("Could not set partition with non increasing indices"))
            else :
                raise(ValueError("Could not set the partition, since it does not start at 0 and finish on the last point"))
        else :
            raise(ValueError("Could not set the partition with wrong length, length must be number of cluster +1"))

    def get_plot_indices (self):
        return self._plot_indices

    def set_plot_indices (self, plot_indices_):
        if len(plot_indices_) <= self.get_dim() and max(plot_indices_) < self.get_dim():
            self._plot_indices = plot_indices_

    ### PRIVATE METHODS

    def _get_interval (self, i):
        """Returns the indices corresponding to start and stop of the i-th cluster's data.

        ARGUMENTS :
            i (int) : index of the cluster whose start and stop indices are returned

        RETURNS :
            (istart, istop) : the start and stop indices
        """
        return (self._partition[i], self._partition[i+1])

    def _fit_clusters (self):
        """Fits the clusters using the partition and the cluster's fit methods

        ARGUMENTS :
            None

        RETURNS :
            None
        """
        for i in range(self.get_nb_clusters()):
            istart, istop = self._get_interval(i)
            if istart >= istop - 1:
                raise(ValueError("There are empty or single point clusters. Unable to fit."))
            self._clusters[i].fit(self._data, istart, istop)

    def _fit_partition (self):
        """Computes the partition according to the actual clusters, and calls set_partition with the result to store it in the instance of the class.

        ARGUMENTS :
            None

        RETURNS :
            nopermutation (boolean) : True iff the function did no permutation on the partition
        """
        # temporary partition :
        # first element is zero, last element is the limit of points that are already in the right interval of the partition, and middle ones delimit the intervals
        nopermutation = True
        tmp_partition = [0]*(self.get_nb_clusters() +1)
        for i in range(self.get_nb_points()):
            cluster_index = self._nearest_cluster(i)
            # move the data line (always to the left, or to the same place, never to the right)
            if nopermutation and i != tmp_partition[cluster_index+1]:
                nopermutation = False
            self._move(i,tmp_partition[cluster_index+1])
            # update the delimiters in tmp_partition
            for j in range(cluster_index+1, self.get_nb_clusters()+1):
                tmp_partition[j] += 1
        # set the computed partition
        self.set_partition(tmp_partition)
        return nopermutation

    def _move(self, oldindex, newindex):
        """Moves the data line from oldindex to new index in self._data.

        ARGUMENTS :
            oldindex (int) : the initial index of the data line
            newindex (int) : the index at which the line is inserted, other elements of the list are displaced in the direction of old index

        RETURNS :
            None
        """
        if oldindex > newindex:
            line = self._data[oldindex].copy()
            for i in range(oldindex, newindex, -1):
                for j in range(self.get_dim()):
                    self._data[i,j] = self._data[i-1,j]
            for j in range(self.get_dim()):
                self._data[newindex,j] = line[j]
        elif oldindex < newindex:
            line = self._data[oldindex].copy()
            for i in range(oldindex, newindex):
                for j in range(self.get_dim()):
                    self._data[i,j] = self._data[i+1,j]
            for j in range(self.get_dim()):
                self._data[newindex,j] = line[j]
        else : # oldindex = newindex
            pass

    def _nearest_cluster (self, index):
        """Returns the index of the cluster that is at shortest distance from the point self._data[index]

        ARGUMENTS :
            index (int) : the index of the point in self._data

        RETURNS :
            cluster_index (int) : the index of the nearest cluster
        """
        cluster_index = 0
        sq_distance = self._clusters[cluster_index].sqdist(self._data[index])
        # select the cluster at shortest distance
        for i in range(self.get_nb_clusters()):
            sq_dist_tmp = self._clusters[i].sqdist(self._data[index])
            if sq_dist_tmp < sq_distance:
                cluster_index = i
                sq_distance = sq_dist_tmp
        return cluster_index

    def _random_init(self, index, dimension, create = False):
        """Randomly initiate the designed cluster by picking points and orthonormalizing the basis they give.

        ARGUMENTS :
            index (int) : the index of cluster to be initialized in self._clusters
            dimension (int) : the dimension of the cluster's subspace after the initialization
            create (boolean) : tells if one has to create the cluster or only update it -- default is update
        """
        print("(Re?)-initializing cluster %i"%(index))
        # origin
        center_ = self._data[np.random.randint(self.get_nb_points())]
        # pick random points to initiate the directions
        pts = []
        for i in range(dimension):
            pts.append(self._data[np.random.randint(self.get_nb_points())])
        pts = np.array(pts)
        # directions
        col = np.ones((pts.shape[0], 1))
        dir_ = pts - col @ center_.reshape(1,-1)
        # orthonormalization
        dir_ = orth(dir_.T).T

        # check dimension (linear dependence makes the dimension decrease)
        while dir_.shape[0] != dimension:
            # new directions
            new_pts = []
            for i in range(dimension-dir_.shape[0]):
                new_pts.append(self._data[np.random.randint(self.get_nb_points())])
            new_pts = np.array(new_pts)
            col =np.ones((new_pts.shape[0], 1))
            new_dir = new_pts - col @ center_.reshape(1,-1)
            # add them to old ones and orthonormalize again
            dir_ = np.vstack((dir_,new_dir))
            dir_ = orth(dir_.T).T

        # get radius
        total = 0
        for i in range(dimension):
            total += np.linalg.norm(dir_[i,:])**2
        sqradius_ = total / (dimension)

        if create:
            # creates cluster
            self._clusters[index] = SESC(center_, dir_, sqradius_, self._mode, mu_, eta_)
        else:
            # update cluster
            self._clusters[index].set_center(center_)
            self._clusters[index].set_dir(dir_)
            self._clusters[index].set_sqradius(sqradius_)

    def _random_init_pp(self, nb_clusters, dimensions = None, create = False, mu_ = 0.3, eta_= 0.9):
        """Random initialization of all clusters with k-means ++ like process.

        ARGUMENTS :
            nb_clusters (int) : the number of clusters to initialize
            dimensions (int list) : specified list of dimensions. If None then automatic PCA MLE's dimension choice -- default is None -- length must be equal to nb_clusters
            create (boolean) : tells if one has to create the cluster or only update it -- default is update
        """
        # initial probabilities = uniform
        nb_points = self.get_nb_points()
        proba = (1 / nb_points)*np.ones(nb_points, dtype=np.float64)
        # initial distances
        sqdistances = None

        for i in range (nb_clusters):
            # initialize i-th cluster

            # pick center according to proba
            try:
                rdvalue = np.random.choice(nb_points, p=proba)
            except ValueError:
                # try again
                s = np.sum(proba)
                rdvalue = np.random.choice(nb_points, p=proba/s)
                # if it fails a second time leave it as it is
            center_ = self._data[rdvalue]

            ## we will now initialize the cluster from a PCA on the k nearest neighbors
            # recompute distances and probabilities
            if sqdistances is None:
                sqdistances = np.sum(np.square(self._data - center_), axis=1)
                proba = (sqdistances/np.sum(sqdistances)).tolist()
                # compute  10 to 50 nearest neighbors to new center
                k = max(10,min(50,nb_points//10))
                # not enough points: use what you have and not k !
                if np.shape(sqdistances)[0]>k:
                    nearestneighbors = np.argpartition(sqdistances,k)[:k+1] # first k+1 indices
                else:
                    nearestneighbors = np.array(range(0, np.shape(sqdistances)[0]))
            else:
                newsqdistances = np.sum(np.square(self._data - center_), axis=1) # dist to new center
                sqdistances = np.minimum(sqdistances,newsqdistances) # elementwise min = dist to nearest center
                proba = (sqdistances/np.sum(sqdistances)).tolist()
                # compute  10 to 50 nearest neighbors to new center
                k = max(10,min(50,nb_points//10))
                # not enough points: use what you have and not k !
                if np.shape(sqdistances)[0]>k:
                    nearestneighbors = np.argpartition(newsqdistances,k)[:k+1]
                else:
                    nearestneighbors = np.array(range(0, np.shape(sqdistances)[0]))

            # initialize directions from PCA of neighboring points
            nn_data = self._data[nearestneighbors]
            if dimensions is None:
                # unimposed dimension
                # xfc: bug here with digits dataset: (nn, dd) = np.shape(nn_data) #(51, 64): 51 samples in dim 64: problem
                # see also https://vismod.media.mit.edu/tech-reports/TR-514.pdf
                pca = PCA(n_components='mle')
                pca.fit(nn_data)
                directions_ = pca.components_
                sqradius_ = pca.explained_variance_[0]
            else:
                # imposed dimension
                pca = PCA(n_components=dimensions[i])
                pca.fit(nn_data)
                directions_ = pca.components_
                sqradius_ = pca.explained_variance_[0]

            # store results
            if create:
                # creates cluster
                self._clusters[i] = SESC(center_, directions_, sqradius_, self._mode, mu_ = mu_, eta_ = eta_)
            else:
                # update cluster
                self._clusters[i].set_center(center_)
                self._clusters[i].set_dir(directions_)
                self._clusters[i].set_sqradius(sqradius_)

    def _select_model(self, index):
        """Model selection scheme based on the BIC.

        ARGUMENTS :
            index (int) : the index of the cluster for which we want to select the model, this also indicates its associated data

        RETURNS :
            changes (boolean) : true iff the dimension has changed
        """
        # initial dimension for comparison
        olddim = self._clusters[index].get_dim()
        # BIC
        bic_results = []
        # compare
        for newdim in range(1, self._data.shape[1]+1):
            # test cluster with newdim
            center_ = self._clusters[index].get_center()
            if olddim >= newdim:
                dir_ = self._clusters[index].get_dir()[:newdim]
            else:
                ident = np.identity(self._data.shape[1])
                dir_ = [ident[i,:] for i in range(newdim)]
            sqradius_ = self._clusters[index].get_sqradius()
            mu_ = self._clusters[index].get_mu()
            eta_ = self._clusters[index].get_eta()
            epsilon_ = self._clusters[index].get_epsilon()
            testCluster = SESC(center_, dir_, sqradius_, self._mode, mu_, eta_, epsilon_)
            # fit
            istart, istop = self._get_interval(index)
            if istart >= istop - 1:
                raise(ValueError("There are empty or single point clusters. Unable to fit."))
            testCluster.fit(self._data, istart, istop)
            # BIC
            bic_results.append([deepcopy(testCluster), testCluster.BIC(self._data, istart, istop)])
        # get min
        bic_min = bic_results[0][1]
        min_index = 0
        for i in range(1,len(bic_results)):
            if bic_results[i][1] < bic_min:
                bic_min = bic_results[i][1]
                min_index = i
        # print(bic_results)
        # compare
        if bic_results[min_index][0].get_dim() != olddim:
            self._clusters[index] = bic_results[min_index][0]
            return True
        else:
            return False



    ### PUBLIC METHODS

    def RSS(self):
        """Computes and return the sum of squared distances from points to clusters.

        ARGUMENTS :
            None

        RETURNS :
            disp : the RSS value
        """
        disp = 0
        for i in range(self.get_nb_clusters()):
            istart, istop = self._get_interval(i)
            if istart >= istop - 1:
                print("WARNING : There are empty or single point clusters (rss)")
            else:
                disp += self._clusters[i].RSS(self._data, istart, istop)
        return disp

    def fit(self, force_model = False):
        """Lloyd-like algorithm to obtain the clustering

        ARGUMENTS :
            None

        RETURNS :
            None
        """
        maxit = 50
        it = 1

        while it < maxit:
            print(f"Iteration index : {it}") # uncomment later, if needed


            # detect and deal with empty clusters
            while True:
                exit = True
                for i in range(self.get_nb_clusters()):
                    if self._partition[i] >= self._partition[i+1] - 1 : # empty cluster or single point cluster
                        # no exit
                        exit = False
                        # re-init cluster
                        self._random_init(i,self._clusters[i].get_dim())
                        # update partition
                        _ = self._fit_partition()
                if exit:
                    break

            oldpart = self._partition.copy()
            self._fit_clusters()
            nopermutation = self._fit_partition()

            # detect and deal with empty clusters
            while True:
                exit = True
                for i in range(self.get_nb_clusters()):
                    if self._partition[i] >= self._partition[i+1] - 1 : # empty cluster or single point cluster
                        # no exit
                        exit = False
                        # avoids convergence at this step
                        nopermutation = False
                        # re-init cluster
                        self._random_init(i,self._clusters[i].get_dim())
                        # update partition
                        _ = self._fit_partition()
                if exit:
                    break

            if nopermutation and oldpart == self._partition:
                if force_model:
                    print("Convergence detected at step "+str(it))
                    break
                else:
                    print("Model selection ...") # uncomment later, if needed
                    changes = False
                    for i in range(self.get_nb_clusters()):
                        changes = self._select_model(i) or changes
                    if not changes:
                        print("Convergence detected at step "+str(it)) # uncomment later, if needed
                        break
                    else:
                        it += 1
                        print("Model selection changed some clusters") # uncomment later, if needed
            else:
                it += 1

    # todo xfc: remove code redundancy
    def plot_old(self, ofname=None):
        """Plot the clusters and associated points

        ARGUMENTS :
            plot_indices (int list) : indices of columns to plot - default = 'None' plots all columns if possible

        RETURNS :
            None
        """
        if self.get_plot_indices() is None:
            # no specific index given
            if self.get_dim() == 2:
                fig = plt.figure()
                ax = fig.add_subplot()
                plt.axis('equal')
            elif self.get_dim() == 3:
                fig = plt.figure()
                ax = fig.add_subplot(projection='3d')
                ax.set_xlim3d(-5,5)
                ax.set_ylim3d(-5,5)
                ax.set_zlim3d(-5,5)
            else:
                raise(ValueError("You did not give specific columns to plot. I tried to plot in dimension "+str(self.get_dim())+" and failed. (Warning: Python 3D plot is deficient for some examples.)"))
            figax = (fig,ax)
            colors = [['darkgreen', 'green'],['blue','lightblue'],['red','lightcoral'],['orange','yellow'], ['purple','pink'], ['dimgrey','lightgray']]

            for i in range(self.get_nb_clusters()):
                istart, istop = self._get_interval(i)
                self._clusters[i].plot_points_and_cluster(self._data, istart, istop, color1 = colors[i%len(colors)][0], color2 = colors[i%len(colors)][1], figax = figax)
            if not ofname:
                plt.show(); plt.clf()
            else:
                plt.savefig(ofname); plt.clf()
        # specific indices given for plotting
        else:
            if len(self._plot_indices) == 2:
                fig = plt.figure()
                ax = fig.add_subplot()
                plt.axis('equal')
            elif len(self._plot_indices) == 3:
                i0 = self._plot_indices[0]; i1 = self._plot_indices[1]; i2 = self._plot_indices[2]
                fig = plt.figure()
                ax = fig.add_subplot(projection='3d')
                ax.set_box_aspect(aspect=(1, 1, 1))
                #ax.set_xlim3d(min(self._data[:,i0]), max(self._data[:,i0]))
                #ax.set_ylim3d(min(self._data[:,i1]), max(self._data[:,i1]))
                #ax.set_zlim3d(min(self._data[:,i2]), max(self._data[:,i2]))
            else:
                raise(ValueError("You gave specific columns to plot. I tried to plot in dimension "+str(len(self._plot_indices))+" and failed. (Warning: Python 3D plot is deficient for some examples.)"))

            figax = (fig,ax)
            colors = [['darkgreen', 'green'],['blue','lightblue'],['red','lightcoral'],['orange','yellow'], ['purple','pink'], ['dimgrey','lightgray']]
            for i in range(self.get_nb_clusters()):
                istart, istop = self._get_interval(i)
                self._clusters[i].plot_points_and_clusters(self._data, istart, istop, plot_indices = self._plot_indices, color1 = colors[i%len(colors)][0], color2 = colors[i%len(colors)][1], figax = figax)

            if not ofname:
                plt.show(); plt.clf()
            else:
                plt.savefig(ofname); plt.clf()

    def mixture_signature(self):
        """Liste de tuple : pour chaque cluster la dimension et le nombre de points et le RSS"""
        res = []
        for i in range(self.get_nb_clusters()):
            c = self.get_cluster(i)
            interval = self._get_interval(i)
            res.append((c.get_dim(), interval[1] - interval[0], \
                        c.RSS(self._data, interval[0], interval[1])))
        return res

    def number_of_points_inside(self):
        '''Number of points in each cluster which contribute zero cost to the total cost'''
        res = []
        for i in range(self.get_nb_clusters()):
            c = self.get_cluster(i)
            interval = self._get_interval(i)
            res.append(c.points_inside(self.get_data(), interval[0], interval[1]))
        return res


    def plot_points_and_clusters(self, ofname=None):
        """Plot the clusters and associated points

        ARGUMENTS :
            plot_indices (int list) : indices of columns to plot - default = 'None' plots all columns if possible

        RETURNS :
            None
        """

        # prepare the data: either native coordinates, or PCA
        data = np.array([])
        if self.get_dim() == 2:
            fig = plt.figure()
            ax = fig.add_subplot()
            data = self._data
            plt.axis('equal')
        elif self.get_dim() == 3:
            fig = plt.figure()
            ax = fig.add_subplot(projection='3d')
            data = self._data
            plt.axis()
        # either plot_indices or plot with pca
        elif self.get_dim() > 3:
            fig = plt.figure()
            ax = fig.add_subplot(projection='3d')
            df1 = pd.DataFrame(self._data)
            scaling = StandardScaler()
            scaling.fit(df1)
            Scaled_data = scaling.transform(df1)
            principal = PCA(n_components = 3)
            principal.fit(Scaled_data)
            data = principal.transform(Scaled_data)
            plt.axis()
        else:
            raise(ValueError("Plotting in 1 dimension is not supported"))

        # color plot of the data: color codes the i-th cluster
        figax = (fig,ax)
        colors = [['darkgreen', 'green'],['blue','lightblue'],['red','lightcoral'],['orange','yellow'], ['purple','pink'], ['dimgrey','lightgray']]
        for i in range(self.get_nb_clusters()):
            istart, istop = self._get_interval(i)
            self._clusters[i].plot_points_and_cluster(data, istart, istop, color1 = colors[i%len(colors)][0], color2 = colors[i%len(colors)][1], figax = figax)
        if not ofname:
            plt.show(); plt.clf()
        else:
            plt.savefig(ofname); plt.clf()

    def BIC(self):
        bic = 0
        for i in range(self.get_nb_clusters()):
            start, stop = self._get_interval(i)
            cluster = self.get_cluster(i)
            bic += cluster.BIC(self._data, start, stop)
        return bic
