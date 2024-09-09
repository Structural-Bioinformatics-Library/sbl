#! /usr/bin/python
import pdb
import sys
import argparse

import numpy as np

import matplotlib.pyplot as plt

from sklearn import svm
from sklearn.datasets import make_blobs

from SBL import SVM_cluster_challenger
from SVM_cluster_challenger import *

class Challenge_cluster_with_binary_split:
    def __init__(self, options):

        #X, y = make_blobs(n_samples=40, centers=2, random_state=6)
        # load data file and cluster with k=2
        X = np.loadtxt(options.ifpath)

        cha = Cluster_challenger(X)
        print("Is valid:", cha.is_valid())
        print("Msg:", cha.get_msg())
        cha.plot_svm_separator()


# options for using from the command line
################################################################################
parser = argparse.ArgumentParser(description='My parser')
# input filename ifname
parser.add_argument("-f", "--fname", dest="ifpath", help="Dataset in text format  or keyword from scikitlearn")

options = parser.parse_args()
proj   = Challenge_cluster_with_binary_split(options)
