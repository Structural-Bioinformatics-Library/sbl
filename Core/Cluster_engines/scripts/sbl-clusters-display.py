#!/usr/bin/env python3

# This script display the clusters yielded by the kmeans algorithm from the SBL.
# A typical call looks as follows:

# Result of k-means:
# ./data.py -f data/points-N200-d50.txt -c clusters.txt -C centers.txt

# Result of tomato:
# ./sbl-clusters-display.py -f points-N100-d100.txt -c sbl-cluster-MTB-euclid__clusters.txt -C sbl-cluster-MTB-euclid__centers.txt -p sbl-cluster-MTB-euclid__persistence_diagram.txt

# Requirements:
# -- all points should have the Point_d format
# -- the file containing centers is optional

# Rmks
# -- clusters indices are integers, but no requirement on them: we use a set to collect them uniquely


import sys
import re
from optparse import OptionParser
import matplotlib.pyplot as plt
import matplotlib.colors as clr
import pdb
import os.path

from SBL import PALSE
from PALSE import *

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
            #print(len(words))

        ofn_png = "%s--%s--persistences.png" % (self.prefix_points, self.prefix_clusters)
        if self.options.odir:
            ofn_png = "%s/%s" % (self.options.odir, ofn_png)

        plt.clf() # clear current figure: to remove the previous plot
        plt.scatter(xxp,yyp)
        #pdb.set_trace()
        #print(min(xxp)," ",max(xxp))
        #print(min(yyp)," ",max(yyp))
        plt.plot([0,max(max(xxp), max(yyp))], [0, max(max(xxp), max(yyp))], 'k-', lw=2)
        plt.savefig(ofn_png)

        # possibly display it
        if self.options.view:
            plt.show()

    def display(self):
        # data points
        points = open(self.options.ifn_points).readlines()

        # list of indices for clusters: directly from txt file
        clusters = []
        if re.search(".txt", self.options.ifn_clusters):
            clusters_str = open(self.options.ifn_clusters).readlines()
            #clusters = map(int, clusters_str)
            clusters = [int(c) for c in clusters_str]
        # list of indices for clusters: from xml file stable_manifold_partition
        elif re.search("stable_manifold_partition.xml", self.options.ifn_clusters):
            print(self.options.ifn_clusters)
            dir_file  = os.path.split(self.options.ifn_clusters)

            database = PALSE_xml_DB()
            database.load_from_directory(dir_file[0], ".*stable_manifold_partition.xml")
            cluster_sizes = database.get_all_data_values_from_database("stable_manifold_partition/item/count", int)[0]
            indices = database.get_all_data_values_from_database("stable_manifold_partition/item/item", int)[0]
            i_min = min(indices); i_max = max(indices)

            # create one set of index values for each cluster
            tot = 0; aaa = []
            for c in cluster_sizes:
                aaa.append( set(indices[tot:tot+c]) ); tot += c

            # for each point index, find the cluster containing it
            for i in range(i_min, i_max+1):
                assigned = -1
                for j in range(0, len(aaa)):
                    if (i in aaa[j]):
                        assigned = j; clusters.append(assigned); break
                if assigned == -1: sys.exit( ("Cluster not found for sample of index %s" % i) )
            print("Num of samples assiged from xml files of cluster indices:", len(clusters))
        else:
            sys.exit("No clusters info passed")


        centers = []
        if self.options.ifn_centers and os.path.isfile(self.options.ifn_centers):
            centers = open(self.options.ifn_centers).readlines()

        # num of points, clusters, centers
        num_points = len(points)
        num_centers = len(centers)

        # filenames
        dir_fname_points = os.path.split(self.options.ifn_points)
        dir_fname_clusters = os.path.split(self.options.ifn_clusters)
        if self.options.ifn_centers:
            dir_fname_centers = os.path.split(self.options.ifn_centers)

        # make sure we have a cluster index for each point
        if num_points != len(clusters):
            msg = "Size mismatch: we must have one label for each sample point but got #p: %s #l:%d" %(num_points,len(clusters))
            sys.exit(msg)

        # In the sequel, we work with cluster_dicts: a map mapping a cluster index to two lists ie the lists of x and y coordinates
        # of points in that cluster
        cluster_dicts = {}

        # for each cluster: we shall have a list of x coords, and alist of y coords
        unique_cluster_indices = list(set(clusters))
        #print(unique_cluster_indices)

        # for the clusters: list of x and y coordinates for each cluster
        for u in unique_cluster_indices:
            cluster_dicts[u] = [[], []]

        # and for the centers:  list of x and y coordinates for centers
        centers_index = max(unique_cluster_indices)+1
        cluster_dicts[centers_index] = [[], []]

        #xrt: colors for the legend
        cluster_colors = []
        for name in clr.cnames.items():     cluster_colors.append(name)
        cluster_colors = ['chocolate', 'g', 'b', 'c', 'm', 'y', 'maroon', 'darkcyan', 'rosybrown', 'teal', 'r']
        num_colors = len(cluster_colors)-1 # last color ie red is for centers

        print("Processing points and clusters")
        for i in range(0, num_points):
            # if i == 10:                 print(cluster_dicts)

            c_index = clusters[i]
            xy = points[i].rstrip()
            words = re.split('\s+', xy)

            # add x to the list of x coords of cluster c_index
            cluster_dicts[c_index][0].append( float(words[1]) )
            # add y to the list of x coords of cluster c_index
            cluster_dicts[c_index][1].append( float(words[2]) )



        if self.options.ifn_centers:
            print("Processing cluster centers")
            # new index for centers

            print("Adding centers, num_centers=",num_centers)
            for i in range(0,num_centers):
                xy = centers[i].rstrip()
                words = re.split('\s+', xy)
                #pdb.set_trace()
                cluster_dicts[centers_index][0].append( float(words[1]))
                cluster_dicts[centers_index][1].append( float(words[2]))

        # output file name to dump the figure
        #pdb.set_trace()
        self.prefix_points = re.sub('\..*', '', dir_fname_points[1]) # fname for points: remove suffix
        self.prefix_clusters = re.sub('\..*', '', dir_fname_clusters[1]) # fname for clustes: remove suffix
        # default output filename
        ofn_png = "%s--%s.png" % (self.prefix_points, self.prefix_clusters)

        if self.options.ifn_centers:
            prefix_centers  = re.sub('\..*', '', dir_fname_centers[1])
            ofn_png = "%s--%s--%s.png" % (self.prefix_points, self.prefix_clusters, prefix_centers)

        if self.options.odir:
            ofn_png = "%s/%s" % (self.options.odir, ofn_png)
        print("Dumping pict:",ofn_png)

        # first: plot each cluster
        print("Num clusters:", len(cluster_dicts.keys())-1)
        #for i in range(0, len(cluster_dicts.keys())-1):
        for u in unique_cluster_indices:
            plt.scatter(cluster_dicts[u][0], cluster_dicts[u][1], label=str(u), color=cluster_colors[u % num_colors])

        # second: plot the centers of the clusters
        if self.options.ifn_centers:
            plt.scatter(cluster_dicts[centers_index][0], cluster_dicts[centers_index][1], color = 'r', label="centers")
        plt.legend(loc='lower right')

        # save pict
        plt.savefig(ofn_png)

        # possibly display it
        if self.options.view:
            plt.show()



    def run(self):
        self.display()

        if self.options.ifn_persistences:
            self.display_persistences()



##================================================================================
#options


parser = OptionParser()

parser.add_option("-f", dest="ifn_points", help="File containing the points (Point_d) format")
parser.add_option("-c", dest="ifn_clusters", help="File containing the indices mapping points to clusters -- txt or xml file")
parser.add_option("-C", dest="ifn_centers", help="Centers (k-means: centers of mass) (tomato: local max of density) ")
parser.add_option("-v", action="store_true", dest="view", default=False, help="View plot")


parser.add_option("-o", dest="odir", help="Output directory for plot figures")

# this option is specific to Tomato
parser.add_option("-p", dest="ifn_persistences", help="Persistences of local maxima")


(options, args) = parser.parse_args()

proj = Project(options)

proj.run()
