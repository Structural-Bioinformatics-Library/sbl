import scipy.cluster.hierarchy
from scipy.cluster.hierarchy import dendrogram, linkage, ward, fcluster
import matplotlib.pyplot as plt
import os
import pdb
import sys

import numpy as np
from scipy.spatial.distance import squareform

"""
# The text for the leaf nodes is going to be big so force
# a rotation of 90 degrees.
dendrogram(Z, leaf_label_func=llf, leaf_rotation=90)

# leaf_label_func can also be used together with ``truncate_mode``,
# in which case you will get your leaves labeled after truncation:
dendrogram(Z, leaf_label_func=llf, leaf_rotation=90,
           truncate_mode='level', p=2)
"""
class Dendograms:

    @staticmethod
    def dendrogram_and_clusters(fnames, dist_method, distances_square, clust_method, dpath, file_tag, with_labels=True, view=False):
        print(fnames)
        (n,d) = distances_square.shape

        distances_condensed = squareform(distances_square)

        ofpath = "%s/%s-%s-distancesHisto.png" % ( os.path.dirname(dpath), os.path.basename(dpath), file_tag)
        plt.hist(distances_condensed)
        if view:
            plt.show()
        plt.savefig(ofpath)
        plt.close()
        print("Dumped ", ofpath)

        def llf(i):
            return fnames[i]

        # 1. Hierarchical clustering
        # clust method: https://docs.scipy.org/doc/scipy/reference/cluster.hierarchy.html
        #SciPy returns a linkage matrix Z of shape (n-1, 4) -- n-1 merges required to connect the n samples
        # Z[i, 0]	Index of the first cluster merged at step i
        # Z[i, 1]	Index of the second cluster merged at step i
        # Z[i, 2]	Distance (or height) at which these clusters were merged
        # Z[i, 3]	Number of original observations in the newly formed cluster
        # NB: Z[0]: first merge ie clostst  2 points

        Z = None
        if clust_method == "linkage":
            Z = scipy.cluster.hierarchy.linkage(distances_condensed, 'single')
        elif clust_method == "ward":
            Z = scipy.cluster.hierarchy.ward(distances_condensed)

        # heights of merge steps; sorted by increasing values
        # the tree is binary i.e. (L, R, Father): values are (min(L, R), max(L, R), Father)
        # whence the possible division giving ratios
        heights = Z[:, 2]
        ratios = heights[1:] / heights[:-1]
        msg = "Min and max ratios in dendrogram are %.2f %.2f"  % (min(ratios), max(ratios)); print(msg)

        t = 1.5   # example threshold
        jumps = np.where(ratios > t)[0]
        #if len(jumps) > 0:
        #    cut_index = jumps[0] + 1   # index where jump occurs
        #else:
        #    cut_index = len(heights)   # no big jump → single cluster

        cut_index = jumps[0]+1                     # first jump
        cut_index = np.argmax(ratios) + 1        # largest jump
        #threshold = heights[cut_index]             # distance at which to cut_index
        threshold = (heights[cut_index] + heights[cut_index-1])/2 # cut in the middle
        num_clusters = n - cut_index
        # msg = "Cut index is %d; num  clusters is %d; threshold is %.2f" % (cut_index, num_clusters, threshold); print(msg)

        # 2. cluster assignment
        cluster_assignments = scipy.cluster.hierarchy.fcluster(Z, threshold, criterion='distance')     # Tags between 0 and n-1
        #cluster_assignments = scipy.cluster.hierarchy.fcluster(Z, num_clusters, criterion='maxclust') - 1  # Tags between 0 and n-1

        # 3. generate the dendro
        #dendrogram(Z)
        plt.figure(figsize=(10, 5))

        # NB: using color_thresholds:
        # Colors all the descendent links below a cluster node the same color if is the first node below the cut threshold .
        if with_labels:
            dendro = dendrogram(Z, color_threshold=threshold, leaf_label_func=llf, leaf_rotation=90, leaf_font_size=12)
        else:
            dendro = dendrogram(Z ,color_threshold=threshold)

        # 4. save dendro to file
        title = "Clustering with %s, %d observations" % (dist_method, n)
        plt.title(title)
        plt.axhline(y=threshold, c="k", ls="--")
        plt.xlabel('Sample Index')
        plt.ylabel(dist_method)
        plt.tight_layout()  # to ensure long labels are not cut out
        ofpath = "%s/%s-%s.png" % ( os.path.dirname(dpath), os.path.basename(dpath), file_tag)
        if view:
            plt.show()
        plt.savefig(ofpath)
        plt.close()
        print("Dumped ", ofpath)

        # 5. clusters into txt file
        leaves_permutation = dendro['leaves']    # Leaf indices in the dendrogram order: permutation of 0..n-1
        leaves_labels = dendro['ivl']            # Corresponding labels ie strings

        cluster_tags = [cluster_assignments[i]-1 for i in leaves_permutation] # Map cluster assignments to dendrogram order
        num_tags = len(list(set(cluster_tags)))

        ofpath  = "%s/clusters-%s.txt" % (dpath, file_tag)
        with open(ofpath, 'w') as fp:
            fp.write("# fileIndex fileName clusterIndex\n")
            for index, tag in zip(leaves_permutation, cluster_tags):
                fname = fnames[index]
                fp.write(f"{index} {fname} {tag}\n")
        print("Dumped ", ofpath)
        fp.close()

        msg = "Num clusters at threshold %.2f and num tags: %d %d" % (t, num_clusters, num_tags); print(msg)

    @staticmethod
    def plot_dendogram_circular(fnames, dist_method, distances, clust_method, ofpath, view=False):
        return False
