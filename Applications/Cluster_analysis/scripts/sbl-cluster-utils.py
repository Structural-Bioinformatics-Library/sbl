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

# Cluster_datasets_utils
#i################################################################################
class Cluster_datasets_utils:
    @staticmethod
    def sklearn_load_by_name(name):
        # map the name to the corresponding function
        loader_name = f"load_{name.lower()}"
        if hasattr(skl_datasets, loader_name):
            loader = getattr(skl_datasets, loader_name)
            return loader()
        else:
            raise ValueError(f"No dataset named '{name}' found in sklearn.datasets")


# DS manipulator
#i################################################################################

class File_DS_manipulator:

    def __init__(self, options):
        assert(os.path.exists(options.fpath))

        self.m_options = options

        self.m_data = None
        self.m_n = None
        self.m_dim  = None

        self.m_ds_format = None # pointd euclid
        self.m_file_format = None # csv txt pointd

        self.load_data()


    def load_data(self):

        if self.m_options.fpath.endswith(".txt"):
            self.m_file_format = "txt"
            self.m_ds_format = "euclid"
            self.m_data = np.loadtxt(self.m_options.fpath)

        elif self.m_options.fpath.endswith(".pointd"):
            self.m_file_format = "pointd"
            self.m_ds_format = "pointd"
            self.m_data = np.loadtxt(self.m_options.fpath)

            # check we have only one value in the first column, and remove if in self.m_data
            values, counts = np.unique(self.m_data[:, 0], return_counts=True)
            assert( len(values) == 1 )
            self.m_data = self.m_data[:, 1:]

        elif self.m_options.fpath.endswith(".csv"):
            self.m_file_format = "csv"
            self.m_ds_format = "euclid"

            line = open(self.m_options.fpath).readlines()[0]
            self.m_dim = len(line.strip().split(";")) -1 # remove first colum
            self.m_data = np.genfromtxt(self.m_options.fpath, delimiter=";", skip_header=1, usecols=range(1, self.m_dim+1)) # dim+1: past the end

        row_norms = np.linalg.norm(self.m_data, axis=1, keepdims=True)
        if self.m_options.verbose:
            msg = "File format %s, and self.m_data has shape " % self.m_ds_format
            print(msg, self.m_data.shape)

            diff = np.abs( min(row_norms), max(row_norms))
            Sd = True if  diff<self.m_options.tolerance else False
            print("Loaded file: min and max of row norms self.m_data:", min(row_norms), max(row_norms))





    # convert: generate the other 2 formats
    def convert(self):

        gen_txt = False; gen_pointd = False
        if self.m_file_format == "csv":
            gen_txt = True; gen_pointd = True
        elif self.m_file_format == "txt":
            gen_pointd = True
        elif self.m_file_format == "pointd":
            gen_txt = True


        if gen_txt:
            ofpath = re.sub(r"\.([a-zA-Z]+)$", r".txt", self.m_options.fpath)

            fmt = ['%.6f'] * self.m_dim
            np.savetxt(ofpath, self.m_data, fmt=fmt)
            if self.m_options.verbose:
                print("Dumped ", ofpath, "\n")

        if gen_pointd:
            ofpath = re.sub(r"\.([a-zA-Z]+)$", r".pointd", self.m_options.fpath)

            col = np.full((self.m_data.shape[0], 1), self.m_dim)
            data_with_dim  = np.hstack((col, self.m_data)) # concatenate along axis=1

            fmt = ['%d'] + ['%.6f'] * self.m_dim
            np.savetxt(ofpath, data_with_dim, fmt=fmt)
            if self.m_options.verbose:
                print("Dumped ", ofpath, "\n")


    # norm: whatever the input, save as .txt AND .pointd
    def normalize(self):
        row_norms = np.linalg.norm(self.m_data, axis=1, keepdims=True)

        min_rn = float(np.min(row_norms))
        max_rn = float(np.max(row_norms))
        diff_norm = max_rn - min_rn

        if np.abs(diff_norm) < self.m_options.tolerance:
            msg = "Max - min row norm is %.6f < %.2f; normalization skipped" % (diff_norm, self.m_options.tolerance)
            print(msg); sys.exit()

        # prepare the normalized data
        data_norm = self.m_data / row_norms
        row_norms_check = np.linalg.norm(data_norm, axis=1, keepdims=True)

        # save file in euclidean format -- no dimension at the beg of the line
        # output_file_txt = re.sub(r"\.([a-zA-Z]+)$", r"-norm.\1", self.m_ifpath)
        ofpath = re.sub(r"\.([a-zA-Z]+)$", r"-norm.txt", self.m_options.fpath)
        fmt = ['%.6f'] * self.m_dim
        np.savetxt(ofpath, data_norm, fmt=fmt)
        if self.m_options.verbose:
            print("Dumped ", ofpath, "\n")

        # save the row normalized np matrix in point d format, by adding 1280 to each row
        ofpath = re.sub(r"\.([a-zA-Z]+)$", r"-norm.pointd", self.m_options.fpath)
        col = np.full((self.m_data.shape[0], 1), self.m_dim)
        data_norm_with_dim  = np.hstack((col, data_norm)) # concatenate along axis=1
        if self.m_options.verbose:
            print("Point d format matrix has shape ", data_norm_with_dim.shape)

        # save file in pointd format
        fmt = ['%d'] + ['%.6f'] * self.m_dim
        np.savetxt(ofpath, data_norm_with_dim, fmt=fmt)
        if self.m_options.verbose:
            print("Dumped ", ofpath, "\n")


# Cluster_utils
#i################################################################################
class Cluster_utils:
    def __init__(self, options):
        self.m_options = options
        self.m_ds = None
        self.m_X = None   # x_i
        self.m_y = None # y_i


    def fetch_sklearn_dataset(self):
        self.m_ds = Cluster_datasets_utils.sklearn_load_by_name(self.m_options.ds_name)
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

        ofpath = "%s/%s-%dD.txt" % (self.m_options.odpath, self.m_options.ds_name, num_features)
        np.savetxt(ofpath, self.m_X)
        print("Dumped ", ofpath)


    def run(self):

        if self.m_options.list_ds:
            print(dir(skl_datasets))
            sys.exit()

        # fetch dataset
        if self.m_options.ds_name is not None:
            self.fetch_sklearn_dataset()

        # convert file
        elif self.m_options.convert:
            if os.path.exists(self.m_options.fpath):
                manip = File_DS_manipulator(self.m_options)
                manip.convert()

        elif self.m_options.normalize:
            if os.path.exists(self.m_options.fpath):
                manip = File_DS_manipulator(self.m_options)
                manip.normalize()

# options for using from the command line
################################################################################
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter)
parser.add_argument("--list-ds", dest="list_ds", action="store_true", default=False, help="List datasets and their shape")
parser.add_argument("--fetch", dest="ds_name", default=None, help="Dataset name to be retrieved using  sklearn -- https://scikit-learn.org/stable/datasets.html")

parser.add_argument("-f", "--fpath", dest="fpath", default=None, help="File path to process")
parser.add_argument("--conv", "--convert",   dest="convert",  default=False, action='store_true', help="Convert format")
parser.add_argument("--norm", "--normalize", dest="normalize", default=False, action='store_true', help="Normalize rows")

parser.add_argument("--tol", "--tolerance", dest="tolerance", type=float, default=1e-6, help="Tolerance to check whether points are on Sd")


parser.add_argument("-o", "--odpath", dest="odpath", default="datasets", help="Output directory name --relative or absolute")
parser.add_argument("--view", dest="view", action="store_true", default=False, help="View plots")
parser.add_argument("-v", "--verbose", dest="verbose", default=False, action='store_true', help="Verbose")

options = parser.parse_args()
proj   = Cluster_utils(options)
proj.run()
