import pdb
import numpy as np
from matplotlib import pyplot as plt
from scipy.cluster.hierarchy import dendrogram, linkage, ward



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
    def plot_dendogram(fnames, x_label, y_label, dist_name, distances, clust_method, odir, ofname, mode=None, view=False):

        def llf(i):
            return fnames[i]

        # clust method: https://docs.scipy.org/doc/scipy/reference/cluster.hierarchy.html
        if clust_method == "linkage":
            Z = linkage(distances, 'single')
        elif clust_method == "ward":
            Z = ward(distances)

        plt.figure(figsize=(10, 5))
        #dendrogram(Z)
        dendrogram(Z, leaf_label_func=llf, leaf_rotation=15, leaf_font_size=12)

        plt.title('Hierarchical Clustering with dendrogram')
        plt.xlabel(x_label)
        plt.ylabel(y_label)
        plt.title(dist_name)
        if view:
            plt.show()
        ofpath = "%s/%s-%s-%s.png" % (odir, ofname, dist_name, clust_method)
        plt.savefig(ofpath)
        plt.close()
        print("Dumped ",ofpath)
        return ofpath
