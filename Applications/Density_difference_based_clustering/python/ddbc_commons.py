__author__ = 'alheriti'

import math
import numpy as np
from sklearn import manifold
from sklearn.metrics.pairwise import pairwise_distances

from collections import namedtuple
import matplotlib.pyplot as plt
import matplotlib.colors as colors


LabeledPoint = namedtuple('LabeledPoint', 'point label')


def localJSD(condProb0,theta0):
    f = lambda condP,th0: 0 if condP == 0 else math.log(condP/th0,2)
    return condProb0 *  f(condProb0,theta0) + (1-condProb0) *  f(1-condProb0,1-theta0)


def outputFeedback(labeledpoints, local_jsd, fnamePrefix):
    pointsWdimFname = fnamePrefix + '.pointsWdim'
    #condProb0Fname = fnamePrefix + '.condProb0'
    localJSDFname = fnamePrefix + '.heightDiv'
    verticesFname = fnamePrefix + '.vertices'

    pointsWdimFp = open( pointsWdimFname, 'w');
    #condProb0Fp = open( condProb0Fname, 'w');
    localJSDFp = open( localJSDFname, 'w');
    verticesFp = open(verticesFname, 'w')

    for i in xrange(len(labeledpoints)):
        lp = labeledpoints[i]

        pointsWdimFp.write('%i %s\n' % (len(lp.point),' '.join(map(str, lp.point))))
        #condProb0Fp.write('%.5f\n' % condProb0[i])
        localJSDFp.write('%.5f\n' % -local_jsd[i])
        verticesFp.write('%i %.5f\n'  % (lp.label,local_jsd[i]))

    pointsWdimFp.close()
    #condProb0Fp.close()
    localJSDFp.close()
    verticesFp.close()


def euclidean_dist_square(x, y):
    diff = np.array(x) - np.array(y)
    return np.dot(diff, diff)

def kofn_pow(n,power):
    return int(math.ceil(math.pow(n,power)))

def toArrays(labeledpoints):
    points = np.zeros(shape=(len(labeledpoints),len(labeledpoints[0].point)))
    labels = np.zeros(shape=(len(labeledpoints),1))
    i=0
    for lp in labeledpoints:
        points[i] = lp.point
        labels[i] = lp.label
        i += 1
    return points,labels


def plotIt(points2d,local_jsd, labels):
    plt.figure(1)

    cmap = plt.cm.YlOrRd
    cmaplist = [cmap(i) for i in range(cmap.N)]
    cmaparray = np.array(cmaplist)
    cmaparray[:,3] = np.linspace(0,1,cmap.N)
    alphaCmap = colors.ListedColormap(cmaparray)

    sc = plt.scatter(points2d[:,0],points2d[:,1], c=local_jsd, cmap=alphaCmap,linewidth='0')
    plt.colorbar(sc)

    plt.figure(2)
    cmap = colors.ListedColormap(['blue', 'red', 'green'])
    bounds = [0,1,2,3]
    norm = colors.BoundaryNorm(bounds, cmap.N)

    shuffleIndx = np.arange(points2d.shape[0])
    np.random.shuffle(shuffleIndx)

    plt.scatter(points2d[shuffleIndx,0],points2d[shuffleIndx,1], c=labels[shuffleIndx], cmap=cmap, norm=norm,
                linewidth='0', alpha=0.7)
    plt.show()


def mds(points,labels, local_jsd, fnamePrefix , metric , subsample, n_jobs=3):
    twoDFname = fnamePrefix + '.2Dpoints'


    full = np.arange(points.shape[0])
    if subsample is not None:
        choice = np.random.choice(full,subsample)
        points = points[choice,:]
        labels = labels[choice]
        local_jsd = local_jsd[choice]

    if points.shape[1]>2:
        dist_matrix = pairwise_distances(points,metric=metric)

        Y = manifold.MDS(n_components=2, max_iter=100, n_init=1, dissimilarity= 'precomputed', n_jobs=n_jobs).fit_transform(dist_matrix)
    else:
        Y = points

    if subsample is not None:
        indY = np.column_stack((choice,Y))
    else:
        indY = np.column_stack((full,Y))

    np.savetxt(twoDFname, indY)

    plotIt(Y,local_jsd, labels)


def mds_fromFile(fnamePrefix, metric,subsample, specialPointsFname=None, n_jobs=3):
    pointsWdimFname = fnamePrefix + '.pointsWdim'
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

    mds(points,labels,local_jsd,fnamePrefix, metric,subsample, n_jobs)





