#!/usr/bin/python

# This script display the clusters yielded by the kmeans algorithm from the SBL.
# A typical call looks as follows:
# ./data.py -f data/points-N200-d50.txt -c clusters.txt -C centers.txt


# Requirements:
# -- all points should have the Point_d format
# -- the file containing centers is optional

import sys
import re
from optparse import OptionParser
import matplotlib.pyplot as plt
import pdb
import os.path

class Project:

    def __init__(self, options):
        self.options = options

    def display(self):

        # data
        points = open(self.options.ifn_points).readlines()
        clusters = open(self.options.ifn_clusters).readlines()
        centers = []
        if self.options.ifn_centers and os.path.isfile(self.options.ifn_centers):
            centers = open(self.options.ifn_centers).readlines()
        
        # num of points, clusters, centers
        num_points = len(points)
        num_clusters = len(set(clusters))
        num_centers = len(centers)

        # filenames
        words_points = os.path.split(self.options.ifn_points)
        words_clusters = os.path.split(self.options.ifn_clusters)
        if self.options.ifn_centers:
            words_centers = os.path.split(self.options.ifn_centers)
        
        # make sure we have a cluster index for each point
        if num_points != len(clusters):
            msg = "Size mismatch: we must have one label for each sample point but got #p: %s #l:%d" %(num_points,len(clusters))
            sys.exit(msd)
            
        # tables for coordinates
        xx = []
        yy = []
        zz = []
        

        print "Processing points and clusters"
        for i in range(0, num_points):
            c_index = int(clusters[i].rstrip())
            xy = points[i].rstrip()
            words = re.split('\s+', xy)
            xx.append(words[1])
            yy.append(words[2])
            zz.append(c_index)
            #fp.write( ("%s %s %s\n" % (words[1],words[2],cluster_index)))

        print "Processing k-means centers..."
        if self.options.ifn_centers:
            # new index for centers
            centers_index = num_clusters+1
            print "Adding centers, num_centers=",num_centers
            for i in range(0,num_centers):
                xy = centers[i].rstrip()
                words = re.split('\s+', xy)
                xx.append(words[1])
                yy.append(words[2])
                zz.append(centers_index)
        
        # output file name to dump the figure
        prefix_points = re.sub('\..*', '', words_points[1])
        prefix_clusters = re.sub('\..*', '', words_clusters[1])
        if self.options.ifn_centers:
            prefix_centers  = re.sub('\..*', '', words_centers[1])
        
        if self.options.ifn_centers:
            ofn_png = "%s--%s--%s.png" % (prefix_points, prefix_clusters, prefix_centers)
        else:
            ofn_png = "%s--%s.png" % (prefix_points, prefix_clusters)
            
        #fp.close()
        plt.scatter(xx,yy,c=zz)
        plt.savefig(ofn_png)
        plt.show()

        
        if self.options.ifn_persistences:
            lines = open(self.options.ifn_persistences).readlines()
            xxp = []
            yyp = []
            for line in lines:
                xy = line.rstrip()
                words = re.split('\s+', xy)
                xxp.append(words[1])
                yyp.append(words[2])
            ofn_png = "%s--%s--persistences.png" % (prefix_points, prefix_clusters)
            plt.scatter(xxp,yyp)
            plt.savefig(ofn_png)
            plt.show()

    def run(self):
        self.display()




##================================================================================
#options


parser = OptionParser()

parser.add_option("-f", dest="ifn_points", help="Points")
parser.add_option("-c", dest="ifn_clusters", help="Clusters")

# this option is specific to k-means
parser.add_option("-C", dest="ifn_centers", help="Centers")

# this option is specific to Tomato
parser.add_option("-p", dest="ifn_persistences", help="Persistences of local maxima")


(options, args) = parser.parse_args()

proj = Project(options)

proj.run()
