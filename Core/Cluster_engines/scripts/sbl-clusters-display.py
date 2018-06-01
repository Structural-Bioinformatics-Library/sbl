#!/usr/bin/python

# This script display the clusters yielded by the kmeans algorithm from the SBL.
# A typical call looks as follows:

# Result of k-means:
# ./data.py -f data/points-N200-d50.txt -c clusters.txt -C centers.txt

# Result of tomato:
# ./sbl-clusters-display.py -f points-N100-d100.txt -c sbl-cluster-MTB-euclid__clusters.txt -C sbl-cluster-MTB-euclid__centers.txt -p sbl-cluster-MTB-euclid__persistence_diagram.txt

# Requirements:
# -- all points should have the Point_d format
# -- the file containing centers is optional

import sys
import re
from optparse import OptionParser
import matplotlib.pyplot as plt
import matplotlib.colors as clr
import pdb
import os.path

class Project:

    def __init__(self, options):
        self.options = options


        # a line in the persistence file provides
        # (i) the pt index (ii) the birth date b (possibly infinity) (iii) the death date d < b
        # Example
        #292 0.036 -inf
        #145 0.034 0.026
        #457 0.036 0.028
    def display_persistences(self):

            lines = open(self.options.ifn_persistences).readlines()
            #leaders = []
            xxp = []; yyp = []; n = 0
            for line in lines:
                if re.search("-inf", line):
                    #leaders.append(line.rstrip())
                    words = re.split('\s+', line.rstrip())
                    xxp.append(float(words[1]))
                    yyp.append(0)
                    continue
            
                # 2 finite numbers
                xy = line.rstrip(); 
                words = re.split('\s+', xy)
                xxp.append(float(words[1]))
                yyp.append(float(words[2]))
                print len(words)
            ofn_png = "%s--%s--persistences.png" % (self.prefix_points, self.prefix_clusters)
            plt.scatter(xxp,yyp)
            print min(xxp)," ",max(xxp)
            print min(yyp)," ",max(yyp)
            plt.plot([0,max(max(xxp), max(yyp))], [0, max(max(xxp), max(yyp))], 'k-', lw=2)
            plt.savefig(ofn_png)
            plt.show()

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
            sys.exit(msg)
            
        # tables for coordinates
        xx = []
        yy = []
        zz = []

        #xrt: cluster point dicts
        max_i = 0
        cluster_dicts = {}
        for i in clusters:
            x = []
            y = []
            l = []
            l.append(x)
            l.append(y)
            cluster_dicts[int(i)] = l
            if int(i) > max_i:
                max_i = int(i)

        if num_clusters != max_i:
            num_clusters = max_i

        #xrt: for the cluster centers
        l = []
        l.append([])
        l.append([])
        cluster_dicts[num_clusters] = l

        #xrt: colors for my version ( <= 10) must find a better way..
        #cluster_colors = ['chocolate', 'g', 'b', 'c', 'm', 'y', 'maroon', 'darkcyan', 'rosybrown', 'teal', 'r']

        #xrt: colors for the legend
        cluster_colors = []
        for name in clr.cnames.iteritems():
            cluster_colors.append(name)
            
        print "Processing points and clusters"
        for i in range(0, num_points):
            c_index = int(clusters[i].rstrip())
            xy = points[i].rstrip()
            words = re.split('\s+', xy)
            xx.append(words[1])
            yy.append(words[2])
            zz.append(c_index)
            #xrt: my version
            cluster_dicts[c_index][0].append(words[1])
            cluster_dicts[c_index][1].append(words[2])  
            #fp.write( ("%s %s %s\n" % (words[1],words[2],cluster_index)))

        if self.options.ifn_centers:
            print "Processing k-means centers..."
            # new index for centers
            centers_index = num_clusters+1
            print "Adding centers, num_centers=",num_centers
            for i in range(0,num_centers):
                xy = centers[i].rstrip()
                words = re.split('\s+', xy)
                xx.append(words[1])
                yy.append(words[2])
                zz.append(centers_index)
                #xrt:my version
                cluster_dicts[num_clusters][0].append(words[1])
                cluster_dicts[num_clusters][1].append(words[2])
        
        # output file name to dump the figure
        self.prefix_points = re.sub('\..*', '', words_points[1])
        self.prefix_clusters = re.sub('\..*', '', words_clusters[1])
        if self.options.ifn_centers:
            prefix_centers  = re.sub('\..*', '', words_centers[1])
        
        if self.options.ifn_centers:
            ofn_png = "%s--%s--%s.png" % (self.prefix_points, self.prefix_clusters, prefix_centers)
        else:
            ofn_png = "%s--%s.png" % (self.prefix_points, self.prefix_clusters)
            
        #fp.close()
        #plt.scatter(xx,yy,label=zz, c=zz)
        #xrt:my version
        for i in cluster_dicts:
            plt.scatter(cluster_dicts[i][0], cluster_dicts[i][1], label=str(i), color=cluster_colors[i])
        if self.options.ifn_centers:
            plt.scatter(cluster_dicts[num_clusters][0], cluster_dicts[num_clusters][1], color = 'r', label="centers")
        plt.legend(loc='lower right')
        plt.savefig(ofn_png)
        plt.show()



    def run(self):
        self.display()

        if self.options.ifn_persistences:
            self.display_persistences()



##================================================================================
#options


parser = OptionParser()

parser.add_option("-f", dest="ifn_points", help="File containing the points (Point_d) format")
parser.add_option("-c", dest="ifn_clusters", help="File containing the indices mapping points to clusters")
parser.add_option("-C", dest="ifn_centers", help="Centers (k-means: centers of mass) (tomato: local max of density) ")

# this option is specific to Tomato
parser.add_option("-p", dest="ifn_persistences", help="Persistences of local maxima")


(options, args) = parser.parse_args()

proj = Project(options)

proj.run()
