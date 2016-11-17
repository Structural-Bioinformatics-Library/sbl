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

        odn = "N%d-d%d" % (N,d)
        #if not os.path.exists(odn):
        #    os.system( ( "mkdir %s" % odn) )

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


    def analyze(self, idn, ifn_pts):
        # 0 .. N-1
        #pdb.set_trace()
        points = open(idn + "/" + ifn_pts).readlines()
        print "Num pts read:",len(points)

        cmd = "./clust.exe --points-file %s/%s -o%s --num-neighbors %s --persistence-threshold %s --split-basins --report-MSW-as-txt --no-popup" % (idn,idn,ifn_pts,self.options.k,self.options.p)
        print "Executing...",cmd
        #pdb.set_trace()
        os.system(cmd)

        os.system("cat sbl-Morse-theory-based-analyzer-nng-euclid-density-gauss__persistence_diagram.txt")
        os.system("okular sbl-Morse-theory-based-analyzer-nng-euclid-density-gauss__persistence_diagram.pdf")

        re_clust_index = re.compile("sbl-Morse-theory-based-analyzer-nng-euclid-density-gauss__stable_manifold_cluster_(\d+).txt")
        cmd = "ls sbl-Morse-theory-based-analyzer-nng-euclid-density-gauss__stable_manifold_cluster*"

        xx = []
        yy = []
        zz = []
        fp = open("points-with-colors.txt", "w")
        num_clusts = 0
        for file in os.popen(cmd).readlines(): 
            num_clusts += 1
            # first grab the index of the cluster
            rem = re_clust_index.search(file)
            if not rem:
                sys.exit("index not found")
            cluster_index = int(rem.group(1))
            #print "file and index", file.rstrip(),"--",index

            # one line : index of 1 point in this cluster
            lines = open(file.rstrip()).readlines()
            for line in lines:
                idx = line.rstrip()
                xy = points[ int(line) ].rstrip()
                words = re.split('\s+', xy)
                xx.append(words[1])
                yy.append(words[2])
                zz.append(num_clusts)#cluster_index)
                fp.write( ("%s %s %s\n" % (words[1],words[2],cluster_index)))

        print "Num clusters:",num_clusts
        fp.close()
        #plt.scatter(xx,yy,c=zz)
        #plt.show()

        ##    
        ##plot  "points_96" using 2:3, "points_401" using 2:3



# for f in sbl-Morse-theory-based-analyzer-nng-euclid-density-gauss__stable_manifold_cluster_*.txt; do
# x=$(echo $f | egrep -o '[0-9]+')
# rm -rf points_$x.txt
# while read i; do; perl -n -e 'print $_ if $.==(${i}+1)' points.txt >> points_$x.txt; done < $f;
# done;

    def series_of_distances(self):
        L = [2,4,6,8,10]
        for l in L:
            self.one_distance(l)


    def run(self):
        
        if self.options.d and self.options.N:
            print "Generating data with %s and %s" % (self.options.d, self.options.N)
            d = float(self.options.d)
            self.one_distance(d)
            
        # if self.idn and self.ifn_points:
        #     self.analyze(self.idn, self.ifn_points)
        # elif self.options.idn and self.options.ifn_points:
        #     self.analyze(self.options.idn, self.options.ifn_points)





##================================================================================
#options


parser = OptionParser()

parser.add_option("-N", dest="N", help="nb samples per gaussian")
parser.add_option("-d", dest="d", help="distance d")
parser.add_option("-s", action="store_true", dest="series", default=False, help="series of distances")

parser.add_option("-D", dest="idn", default =  "./", help="Input dir name")
parser.add_option("-f", dest="ifn_points", help="Points")
parser.add_option("-k", dest="k", default = "10", help="Num neighbors")
parser.add_option("-p", dest="p", default = "1.",help="Pers threshold")


(options, args) = parser.parse_args()

proj = Project(options)

proj.run()
