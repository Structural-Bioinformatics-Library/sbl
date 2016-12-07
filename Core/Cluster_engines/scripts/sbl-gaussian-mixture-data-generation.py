#!/usr/bin/python

# http://docs.scipy.org/doc/numpy/reference/generated/numpy.random.multivariate_normal.html
# http://stackoverflow.com/questions/34932499/draw-multiple-samples-using-numpy-random-multivariate-normalmean-cov-size

import os
import sys
from optparse import OptionParser
import numpy # as numpy
import matplotlib.pyplot as plt
import pdb
import re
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
        self.ifn_points = "" # file
        self.ifd = "./"        # directory
        

    # drawwing at random N samples for a 2D gaussian centered at xx,yy
    def gauss_data(self, xx, yy, angle, N):
        ori = (0,0)
        
        m = 100 #4
        cov =  [[m, 0], [0, m/4]] # covariance matrix

        X = []; Y = []

        ## Att: xA and yA are numpy.ndarray
        A  = numpy.random.multivariate_normal(ori, cov, N).T
        Ar = numpy.dot(rot_matrix(angle), A)       # rotated
        meanA = numpy.array([xx, yy]).reshape((2,1)) # translated
        Art = numpy.add(Ar, meanA)
        return Art

    # function generating the data used in the Clustering_engine user manual
    def five_gaussians(self, d):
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
        if self.options.viewer:
            plt.show()


        XY = numpy.concatenate( (Art, Brt, Crt, Drt, Ert), axis=1)

        # let us add a new row of two (2s), namely the dimension for Point_d
        one = numpy.ones((1, 5*int(self.options.N)))
        two = one + one
        points_d = numpy.vstack([two, XY])

        odn = "%s/N%d-d%d" % (self.options.odn,N,d)
        if not os.path.exists(odn):
            os.system( ( "mkdir %s" % odn) )

        ofname_txt = "points-N%d-d%d.txt" % (N,d)
        odfn = odn + "/" + ofname_txt
        odfn = ofname_txt
        numpy.savetxt(odfn, numpy.transpose(points_d), fmt = "%d %.5f %.5f")

        self.ifn_points = ofname_txt # possibly analyzed
        self.idn = odn
        
        #pdb.set_trace()
        ofname_png = "points-N%d-d%d.png" % (N,d)
        plt.savefig(ofname_png)

        #cmd = "mv %s %s" % (ofname_png,odn); os.system(cmd)
        #os.system( ("display %s&" % ofname_png) )

    def run(self):
        
        if self.options.d and self.options.N:
            print "Generating data with %s and %s" % (self.options.d, self.options.N)
            d = float(self.options.d)
            self.five_gaussians(d)
            
##================================================================================
parser = OptionParser()

parser.add_option("-N", dest="N", help="nb samples per gaussian")
parser.add_option("-d", dest="d", help="distance d")
parser.add_option("-o", dest="odn", default =  "./", help="Output directory name")
parser.add_option("-v", action="store_true", dest="viewer", default=False, help="Open a window to display the points")

(options, args) = parser.parse_args()

proj = Project(options)

proj.run()
