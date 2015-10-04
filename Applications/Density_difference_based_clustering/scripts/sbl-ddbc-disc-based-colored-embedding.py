#!/usr/bin/python
__author__ = 'alheriti'
import sys
sys.path.append('/user/alheriti/home/projects/proj-soft/sbl/Applications/Density_difference_based_clustering/python')
import ddbc_commons as cm
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from sklearn import manifold
from sklearn.metrics.pairwise import pairwise_distances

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

    if np.unique(labels).size== 3:
        cmap = colors.ListedColormap(['blue', 'red', 'green'])
    elif np.unique(labels).size== 2:
        cmap = colors.ListedColormap(['blue', 'red'])
    else:
        sys.exit('Wrong number of labels')


    bounds = range(cmap.N+1)
    norm = colors.BoundaryNorm(bounds, cmap.N)

    shuffleIndx = np.arange(points2d.shape[0])
    np.random.shuffle(shuffleIndx)

    sc = plt.scatter(points2d[shuffleIndx,0],points2d[shuffleIndx,1], c=labels[shuffleIndx], cmap=cmap, norm=norm,
                linewidth='0', alpha=0.7)
    #plt.colorbar(sc)
    plt.colorbar(ticks=range(cmap.N))
    plt.clim(-0.5, cmap.N - 0.5)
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




if __name__ == "__main__":
    from optparse import OptionParser

    parser = OptionParser()
    parser.add_option('-f', '--file-prefix', dest='filePrefix', help='file prefix', default=None)
    parser.add_option('-s', '--special-points', dest='specialFname', help='special points filename', default=None)
    parser.add_option('-l', '--use-lrmsd', action='store_true',
                      dest='useLRMSD', help='use lrmsd as metric for mds, otherwise euclidean', default=False)
    parser.add_option('-n', '--subsample', dest='subsample', type='int',
                      help='subsample [default: %default]', default=None)


    (options, args) = parser.parse_args()

    mds_fromFile(options.filePrefix, cm.euclidean_dist_square, options.subsample, options.specialFname, n_jobs=3)
