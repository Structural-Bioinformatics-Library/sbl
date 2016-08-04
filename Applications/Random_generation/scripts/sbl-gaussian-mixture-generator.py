#!/usr/bin/python

# http://docs.scipy.org/doc/numpy/reference/generated/numpy.random.multivariate_normal.html
# http://stackoverflow.com/questions/34932499/draw-multiple-samples-using-numpy-random-multivariate-normalmean-cov-size

import os
import sys
from optparse import OptionParser
import numpy # as numpy
import matplotlib.pyplot as plt

# mean = [0, 0]
# mean = numpy.random.rand(2)
# cov = [[1, 0], [0, 100]]  # diagonal covariance
# cov = numpy.random.rand(2, 2)# 2x2 matrix
# x, y = numpy.random.multivariate_normal(mean, cov, 5000).T
# plt.plot(x, y, 'x')
# plt.axis('equal')
# plt.show()

def rot_matrix(angle):

    theta = (angle/180.) * numpy.pi
    return numpy.array([[numpy.cos(theta), -numpy.sin(theta)], 
                        [numpy.sin(theta),  numpy.cos(theta)]])


class Project:

    def __init__(self, options):
        self.options = options

    def gauss_data(self, xx, yy, angle, N):
        ori = (0,0)
        
        m = 4
        cov =  [[m, 0], [0, 1]] # covariance matrix

        X = []; Y = []

        ## Att: xA and yA are numpy.ndarray
        A  = numpy.random.multivariate_normal(ori, cov, N).T
        Ar = numpy.dot(rot_matrix(angle), A)       # rotated
        meanA = numpy.array([xx, yy]).reshape((2,1)) # translated
        Art = numpy.add(Ar, meanA)
        return Art

    def one_distance(self, d):
        N = int(self.options.N)
                                     
        Art = self.gauss_data(-d, d, 45, N)
        Brt = self.gauss_data(-d, -d, -45, N)
        Crt = self.gauss_data(0, d/2., 0, N)
        Drt = self.gauss_data(2*d, 2*d, 135, N)
        Ert = self.gauss_data(2*d, 2*d, 45, N)

        str = "Distance %.2f" % d
        fig = plt.figure()
        fig.suptitle(str, fontweight='bold')

        plt.plot(Art[0], Art[1], 'r--', Brt[0], Brt[1], 'g*', Crt[0], Crt[1], 'b^', 
                 Drt[0], Drt[1], 'ro', Ert[0], Ert[1], 'go')

        plt.axis('equal')
        #plt.show()


        XY = numpy.concatenate( (Art, Brt, Crt, Drt, Ert), axis=1)

        # let us add a new row of two (2s), namely the dimension for Point_d
        one = numpy.ones((1, 5*int(self.options.N)))
        two = one + one
        points_d = numpy.vstack([two, XY])
        
        ofname_txt = "points-N%d-d%d.txt" % (N,d)
        numpy.savetxt(ofname_txt, numpy.transpose(points_d), fmt = "%d %.5f %.5f")
        
        ofname_png = "points-N%d-d%d.png" % (N,d)
        plt.savefig(ofname_png)


    def series_of_distances(self):
        L = [2,4,6,8,10]
        for l in L:
            self.one_distance(l)


    def run(self):

        if not self.options.N:
            sys.exit("Give num samples N")
            
        if  self.options.series:
            self.series_of_distances()

        elif not self.options.d:
            sys.exit("Give a distance d")
        else:
                 d = float(self.options.d)
                 self.one_distance(d)



##================================================================================
#options


parser = OptionParser()

parser.add_option("-N", dest="N", help="nb samples per gaussian")
parser.add_option("-d", dest="d", help="distance d")

parser.add_option("-s", action="store_true", dest="series", default=False, help="series of distances")

(options, args) = parser.parse_args()

proj = Project(options)

proj.run()
