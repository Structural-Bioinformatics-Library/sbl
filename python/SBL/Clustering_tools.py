import re
import os
import sys

import numpy as np
#import matplotlib as plt
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

from SBL.Params_base import *

# A class to record various pieces of info about a cluster
# Use in cluster analysis and related calculations
#i################################################################################
class Cluster_id:
    def __init__(self, ifpath):
        #super().__init__(ifpath)
        self.m_cid = None


        # cluster id: used in filenames
        m = re.search(r'cid\d+', self.m_ifpath)
        #cid = 0
        #reg = re.compile(self.options.cid_pattern)
        if m:
            self.m_cid = m.group(0)
        else:
            print(r"String  cid\d+ not found; using default cluster id 0")

    def has_cid(self):
        return self.m_cid is not None
    def get_cid(self):
        return self.m_cid



# A class to record various pieces of info about a cluster
# Use in cluster analysis and related calculations
#i################################################################################

class Cluster_tools:
    @staticmethod
    def projection_plot(X, q_points, q_names, q_colors, ofpath, params_int, title_tag="", labels=None):
        # Step 2: Perform PCA using Singular Value Decomposition (SVD)
        # Center the data
        X_mean = np.mean(X, axis=0)
        X_centered = X - X_mean

        # SVD to get principal components
        U, S, Vt = np.linalg.svd(X_centered)

       # The first two principal components
        PC1 = Vt[0]
        PC2 = Vt[1]

        # Step 3: Project the data onto the first two principal components
        X_projected = np.dot(X_centered, np.array([PC1, PC2]).T)

        # Step 4: Project point q onto the same principal components
        q_projected = []
        for q in q_points:
            q_centered = q - X_mean  # Center q in the same way as X
            q_projected.append( np.dot(q_centered, np.array([PC1, PC2]).T) )


        # Step 5: Plot the projected points and the projection of q
        if labels is None:
            plt.scatter(X_projected[:, 0], X_projected[:, 1], label="Projected data points", s=5)
        else:
            unique_labels = np.unique(labels)
            cmap = plt.get_cmap('tab10')  # up to 10 distinct colors
            for label_index, label in enumerate(unique_labels):
                mask = labels == label # points with that label
                plt.scatter(X_projected[mask, 0], X_projected[mask, 1], color=cmap(label), label=f"Label {label}", s=5)

        # https://matplotlib.org/stable/api/markers_api.html
        # nb:markerfacecolor='none' => empty shapes
        markers = [".", "o", "s", "^", "v", "+", "x"]

        for i in range(0, len(q_projected)):
            qp = q_projected[i]
            marker = markers[ i % len(markers) ]
            plt.scatter(qp[0], qp[1], color=q_colors[i], label=q_names[i],  marker=marker, facecolor='none', s=100)

        plt.xlabel("PC1")
        plt.ylabel("PC2")
        msg = "Projection onto PC1+PC2" + title_tag
        plt.title(msg)
        plt.legend()
        plt.grid(True)
        # plt.show()
        plt.savefig(ofpath)
        params_int.write("* Dumped projection plot: view with\n")
        params_int.write("\tdisplay " + ofpath)
        if params_int.get_viewflag():
            plt.show()
        plt.clf()
        return ofpath
