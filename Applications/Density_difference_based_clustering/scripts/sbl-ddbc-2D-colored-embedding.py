#!/usr/bin/env python3

# -*- coding: utf-8 -*-
"""
Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
All rights reserved.

This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
to use this file for non-commercial research purposes only.
This file remains at your institution and is not published, distributed,
or otherwise transferred or made available to other than institution employees
and students involved in research under your supervision.

NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE.
PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).

This file is provided "as is" and user undertakes to use the file on its own and entire liability.
Any express or implied warranties, including, but not limited to, the implied warranties of merchantability
and fitness for a particular purpose are disclaimed.

You should have received a copy of the license along with SBL (see LICENSE.txt).
If not, see <http://sbl.inria.fr/license>

Author(s)     : Alix Lhéritier <alix.lheritier@inria.fr>

"""
__author__ = 'alheriti'

##\sbl_add_program_to_Applications{sbl-ddbc-based-colored-embedding.py, Density difference based clustering: Multi-Dimensional Scaling based 2D embeddings, Density_difference_based_clustering}

from SBL import Density_difference_based_clustering_commons as cm
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from sklearn import manifold
from sklearn.metrics.pairwise import pairwise_distances
import re
import sys
import pdb
import argparse


#i################################################################################
class DDBC_opt_step:

    def __init__(self, options):
        self.options = options
        #print(self.options)

    def run(self):
        # Note that in theory, MDS requires the Gram matrix, or the matrix of squared distances
            if self.options.distance == 'euclid':
                self.mds_from_file(self.options.filePrefix, cm.euclidean_dist_square, n_jobs=3)
            elif self.options.distance == 'lrmsd':
                self.mds_from_file(self.options.filePrefix, cm.get_lrmsd, n_jobs=3)
            else:
                sys.exit("Unkown distance type: %s" % self.options.distance)


    def plot_it(self, fnamePrefix, points2d,local_jsd, labels):
            plt.figure(1)
            cmap = plt.cm.YlOrRd
            cmaplist = [cmap(i) for i in range(cmap.N)]
            cmaparray = np.array(cmaplist)
            cmaparray[:,3] = np.linspace(0,1,cmap.N)
            alphaCmap = colors.ListedColormap(cmaparray)
            sc = plt.scatter(points2d[:,0],points2d[:,1], c=local_jsd, cmap=alphaCmap,linewidth=0)
            plt.colorbar(sc)
            plt.savefig(fnamePrefix + "-step2-2Dembedding-discrepancy.png")

            plt.figure(2)

            N = np.unique(labels).size
            if N == 3:
                    cmap = colors.ListedColormap(['blue', 'red', 'green'])
            elif N == 2:
                    cmap = colors.ListedColormap(['blue', 'red'])
            else:
                    sys.exit('Wrong number of labels')

            bounds = range(N+1)
            norm = colors.BoundaryNorm(bounds, N)

            shuffleIndx = np.arange(points2d.shape[0])
            np.random.shuffle(shuffleIndx)

            sc = plt.scatter(points2d[shuffleIndx,0],points2d[shuffleIndx,1], c=labels[shuffleIndx],cmap=cmap, # norm=norm,
                             linewidth='0', alpha=0.7, lw = 0)
            #plt.colorbar(sc)
            plt.colorbar(ticks=range(N))
            plt.clim(-0.5, N - 0.5)
            plt.savefig(fnamePrefix + "-step2-2Dembedding-populations.png")

            if self.options.view:
                    plt.show()


    def mds(self, points,labels, local_jsd, fnamePrefix , metric , n_jobs=3):
            twoDFname = fnamePrefix + '.2Dpoints'


            full = np.arange(points.shape[0])
            # numpy.random.choice(a, size=None, replace=True, p=None): size:  output shape as int or tuple of ints

            if self.options.subsample>0:
                choice = np.random.choice(full, self.options.subsample)
                points = points[choice,:]
                labels = labels[choice]
                local_jsd = local_jsd[choice]

            if points.shape[1]>2:
                dist_matrix = pairwise_distances(points,metric=metric)

                Y = manifold.MDS(n_components=2, max_iter=100, n_init=1, dissimilarity= 'precomputed', n_jobs=n_jobs).fit_transform(dist_matrix)
            else:
                Y = points

            if self.options.subsample>0:
                indY = np.column_stack((choice,Y))
            else:
                indY = np.column_stack((full,Y))

            np.savetxt(twoDFname, indY)
            self.plot_it(fnamePrefix, Y,local_jsd, labels)


#    def mds_from_file(self, fnamePrefix, metric, subsample, specialPointsFname=None, n_jobs=3):
    def mds_from_file(self, fnamePrefix, metric, n_jobs=3):

            specialPointsFname  = self.options.specialFname

            pointsWdimFname = fnamePrefix + '.pointd'
            verticesFname = fnamePrefix + '.vertices'
            with open(pointsWdimFname) as f:
                dim = int(f.readline().split(' ')[0])
            points = np.loadtxt(pointsWdimFname,usecols=range(1,dim+1))
            info = np.loadtxt(verticesFname)
            labels = info[:,0].astype(int)
            local_jsd = info[:,1]

            if specialPointsFname is not None:
                specialPoints = np.loadtxt(specialPointsFname,usecols=range(1,dim+1))
                points = np.concatenate((points,specialPoints))
                labels = np.concatenate((labels,np.zeros(shape=(specialPoints.shape[0],))+2))
                local_jsd = np.concatenate((local_jsd,np.zeros(shape=(specialPoints.shape[0],))))

            self.mds(points,labels,local_jsd,fnamePrefix, metric, n_jobs)


# Parser
#i################################################################################
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument('-f', '--file-prefix', dest='filePrefix',  default=None, help='File prefix',)
parser.add_argument('-s', '--special-points', dest='specialFname', default=None, help='Additional  points filename--landmarks to be included in the 2D embeddings')
parser.add_argument('-d', '--distance', dest='distance', default='euclid',  help='using lRMSD (lrmsd) or Euclidean (euclid) distance (defulat is euclid)')
parser.add_argument('-n', '--subsample', nargs='?', type=int, default=0, const=0, dest='subsample',  help='Subsample (large)  input datasets prior to performing the 2D embeddings [default: %%default]')
parser.add_argument("-v", action="store_true", dest="view", default=False, help="Show the plots")

options = parser.parse_args()
proj   = DDBC_opt_step(options)
proj.run()
