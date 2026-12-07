#! /usr/bin/python
## https://pymotw.com/2/argparse/
## (https://docs.python.org/3/library/argparse.html)

import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse
import numpy as np
import re


class Project:
    # NB: om obtained from vars(options): keys not set have value None
    def __init__(self, options):
        self.m_options = options

        if self.m_options.ifpath is None:
            sys.exit("Provide the input file path")


    def prepare_input_file_pointd(self):
        # find out the number of columns
        line = open(self.m_options.ifpath).readlines()[0]
        dim = len(line.strip().split(";")) -1 # remove protein name

        print("Loading ", self.m_options.ifpath)
        dname = os.path.split(self.m_options.ifpath)[0]
        if dname == "":
            dname = "."
        fname = os.path.split(self.m_options.ifpath)[1]

        output_file_pointd   = "%s/%s" % (dname, re.sub(".csv", "-norm.pointd", fname))
        output_file_txt = "%s/%s" % (dname, re.sub(".csv", "-norm.txt", fname))
        #sys.exit( (dname,output_file_d, output_file_txt) )

        # data = np.loadtxt(output_file_txt)
        # data = np.loadtxt(self.m_options.ifpath, delimiter=";", skiprows=1)
        data = np.genfromtxt(self.m_options.ifpath, delimiter=";", skip_header=1, usecols=range(1, dim+1)) # dim+1: past the end
        print("Loaded file: numerical part has shape ",data.shape, "\n")

        row_norms = np.linalg.norm(data, axis=1, keepdims=True)
        print("Loaded file: min and max of row norms data:", min(row_norms), max(row_norms))

        # normalize each row to 1
        data_norm = data / row_norms
        row_norms_check = np.linalg.norm(data_norm, axis=1, keepdims=True)
        print("Data_norm matrix has shape ", data_norm.shape)
        print("After normalization, min and max of row norms:", min(row_norms_check), max(row_norms_check))

        # save file in euclidean format -- no dimension at the beg of the line
        fmt = ['%.6f'] * dim
        np.savetxt(output_file_txt, data_norm, fmt=fmt)
        print("Dumped ",output_file_txt,"\n")

        # save the row normalized np matrix in point d format, by adding 1280 to each row
        col = np.full((data.shape[0], 1), dim)
        data_norm_with_dim  = np.hstack((col, data_norm)) # concatenate along axis=1
        print("Point d format matrix has shape ", data_norm_with_dim.shape)

        # save file in pointd format
        fmt = ['%d'] + ['%.6f'] * dim
        np.savetxt(output_file_pointd, data_norm_with_dim, fmt=fmt)
        print("Dumped ",output_file_pointd, "\n")


    def check_file_Sd(self):
        data = np.loadtxt(self.m_options.ifpath)

        # find num of different value sin the first column
        values, counts = np.unique(data[:, 0], return_counts=True)
        print(values)

        fformat = "pointd"
        if len(values)>1:
            fformat = "euclid"
        else:
            print("Infered dimension is ", int(values[0]))

        if fformat == "pointd":
            data = data[:, 1:]

        msg = "Under format %s, data has shape " % fformat
        print(msg, data.shape)
        row_norms = np.linalg.norm(data, axis=1, keepdims=True)
        print("Loaded file: min and max of row norms data:", min(row_norms), max(row_norms))

    def run(self):
        if self.m_options.action is None:
            sys.exit("Specify the action -- see help")
        elif self.m_options.action == "convert":
            self.prepare_input_file_pointd()
        elif self.m_options.action == "checkSd":
            self.check_file_Sd()


#options
#i################################################################################
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter, allow_abbrev=False)

parser.add_argument("-f", dest="ifpath", help="Input file path")
parser.add_argument("--action", dest="action", help="Action: convert (to xyz and pointd; del first row and col); checkSd")
#parser.add_argument("--format", dest="format", help="If checking, format of the input file: euclid pointd")

options = parser.parse_args()
proj   = Project(options)
proj.run()
