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
        (n,d) = distances_square.shape

        distances_condensed = squareform(distances_square)

        def llf(i):
            return fnames[i]

        # 1. Hierarchical clustering
        # clust method: https://docs.scipy.org/doc/scipy/reference/cluster.hierarchy.html
        Z = None
        if clust_method == "linkage":
            Z = linkage(distances_condensed, 'single')
        elif clust_method == "ward":
            Z = ward(distances_condensed, )

        heights = Z[:, 2] # heights of merge steps
        #height_diffs = np.diff(heights) # gaps between consecutive heights
        #max_gap_index = np.argmax(height_diffs) # largest gap determines the cut point
        #num_clusters = len(heights) - max_gap_index
        #print("Num clusters suggested is ", num_clusters)
        ratios = heights[1:] / heights[:-1]

        t = 1.5   # example threshold
        jumps = np.where(ratios > t)[0]
        if len(jumps) > 0:
            cut = jumps[0] + 1   # index where jump occurs
        else:
            cut = len(heights)   # no big jump → single cluster

        cut = np.argmax(ratios) + 1          # largest jump
        threshold = heights[cut]             # distance at which to cut

        # number of clusters = n_samples - cut
        n_clusters = n - cut
        msg = "Num clusters is %d" % n_clusters
        print(msg)

        # 2. cluster assignment
        #cluster_assignments = fcluster(Z, n_clusters, criterion='maxclust') - 1  # Tags between 0 and n-1
        cluster_assignments = fcluster(Z, threshold, criterion='distance')  # Tags between 0 and n-1

        # 3. generate the dendro
        #dendrogram(Z)
        plt.figure(figsize=(10, 5))

        if with_labels:
            dendro = dendrogram(Z, leaf_label_func=llf, leaf_rotation=90, leaf_font_size=12)
        else:
            dendro = dendrogram(Z) #, color_threshold=heights[max_gap_index])

        # 4. save dendro to file
        title = "Clustering with %s, %d observations" % (dist_method, n)
        plt.title(title)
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
        ordered_labels = dendro['ivl']  # Leaf labels in dendrogram order
        leaf_order = dendro['leaves']    # Leaf indices in the dendrogram order
        ordered_tags = [cluster_assignments[i] for i in leaf_order] # Map cluster assignments to dendrogram order

        ofpath  = "%s/clusters-%s.txt" % (dpath, file_tag)
        with open(ofpath, 'w') as fp:
            for label, tag in zip(ordered_labels, ordered_tags):
                fp.write(f"{label}: {tag}\n")
        print("Dumped ", ofpath)
        fp.close()



    @staticmethod
    def plot_dendogram_circular(fnames, dist_method, distances, clust_method, ofpath, view=False):
        return False
