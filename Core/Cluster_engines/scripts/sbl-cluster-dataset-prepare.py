#! /usr/bin/python
import numpy as np

import sys
import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse

import  pandas as  pd
import sklearn.datasets as skl_datasets
import math


import multiprocessing

#from SBL.Cluster_analysis import *


def dec_str(a):
    return re.sub(r"\.", "dot", str(a))

def load_by_name(name):
    # map the name to the corresponding function
    loader_name = f"load_{name.lower()}"
    if hasattr(skl_datasets, loader_name):
        loader = getattr(skl_datasets, loader_name)
        return loader()
    else:
        raise ValueError(f"No dataset named '{name}' found in sklearn.datasets")




# Statistics collected for a cluster
#i################################################################################
class Cluster_prepare:
    def __init__(self, options):
        self.m_options = options
        self.m_ds = None
        self.m_X = None   # x_i
        self.m_y = None # y_i

    def run(self):
        if self.m_options.list_ds:
            print(dir(skl_datasets))

        if self.m_options.ds_name is None:
            return

        self.m_ds = load_by_name(self.m_options.ds_name)
        self.m_X, self.m_y = self.m_ds.data, self.m_ds.target
        print("Dataset shape ", self.m_X.shape, self.m_y.shape)
        print("Dataset features", self.m_ds.feature_names)
        num_features = self.m_X.shape[1]

        # Save to text file in pointd format
        if not os.path.exists(self.m_options.odpath):
            cmd = "mkdir -p %s" % self.m_options.odpath
            os.system(cmd)

        ofpath = "%s/%s-%dD.pointd" % (self.m_options.odpath, self.m_options.ds_name, num_features)
        with open(ofpath, "w") as f:
            for row in self.m_X:
                line = f"{num_features} " + " ".join(map(str, row)) + "\n"
                f.write(line)
        print("Dumped ", ofpath)

        ofpath = "%s/%s-%dD.nd" % (self.m_options.odpath, self.m_options.ds_name, num_features)
        np.savetxt(ofpath, self.m_X)
        print("Dumped ", ofpath)

# options for using from the command line
################################################################################
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter)
parser.add_argument("--dataset", dest="ds_name", default=None, help="Dataset name to be retrieved using  sklearn -- https://scikit-learn.org/stable/datasets.html")
parser.add_argument("--algo",  dest="clust_algo", default=None, help="Clustering algo to be used -- executable")
parser.add_argument("-k", dest="k", type=int, default=5, help="K used for kmeans")
parser.add_argument("-o", "--odname", dest="odpath", default="datasets", help="Output directory name --relative or absolute")
parser.add_argument("--list-ds", dest="list_ds", action="store_true", default=False, help="List datasets and their shape")

parser.add_argument("--view", dest="view", action="store_true", default=False, help="View plots")
parser.add_argument("--verbose", dest="verbose_level", type=int, default=0, help="Verbose level")

options = parser.parse_args()
proj   = Cluster_prepare(options)
proj.run()
