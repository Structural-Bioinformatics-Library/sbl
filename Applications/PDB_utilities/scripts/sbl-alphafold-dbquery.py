#!/usr/bin/env python3

import pdb
import re  #regular expressions
import sys #misc system
import os
import argparse
import subprocess
import random
import numpy as np
import warnings
from mpl_toolkits.mplot3d import Axes3D


from multiprocess import Pool
import multiprocessing
import matplotlib.pyplot as plt
import itertools

import pandas as pd

from SBL import AF_pLDDT
from AF_pLDDT import *

from SBL import AF_arity
from AF_arity import *

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

### Filters
class NP_filter:
    def __init__(self, df, vname, vmin, vmax):
        self.df = df
        self.vname = vname

        self.vmin = None
        if vmin is not None:
            self.vmin = vmin
        self.vmax = None
        if vmax is not None:
            self.vmax = vmax
        #print("Filter ", vname, vmin, vmax)

    def select(self, row_i):
        val = self.df.at[row_i, self.vname]
        ok_min = True; ok_max = True
        if self.vmin is not None:
            ok_min = val>=self.vmin
        if self.vmax is not None:
            ok_max = val<=self.vmax
        return ok_min and ok_max


class NP_filters:
    def __init__(self, df, fspec):
        self.df = df
        self.filters = []

        # pattern = r'([\w]+)\s+vmin:(\d*\.?\d+)?|vmax:(\d*\.?\d+)?'
        pattern = r'([\w]+)\s+(vmin:)?(\d*\.?\d+)?\s+(vmax:)?(\d*\.?\d+)?'

        lines = open(fspec).readlines()
        for line in lines:
            if re.search("^#", line):
                continue
            if line.strip() == "":
                continue
            matches = re.findall(pattern, line)
            if len(matches)!=1:
                continue
            m = matches[0]

            vmin = None; vmax = None
            if m[2] != "":
                vmin = float(m[2])
            if m[4] != "":
                vmax = float(m[4])
            self.filters.append( NP_filter(self.df, m[0], vmin, vmax) )
        print("NUm filters is ",len(self.filters))


    def select(self, row_i):

        for f in self.filters:
            if not f.select(row_i):
                return False
        return True

class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.m_options = options
        self.m_file_to_chains = dict()

        self.m_dpath = None
        self.m_odir = None
        self.m_model = None
        self.m_selection_list = None



    # Selection: [('AF-A0A6Q8PHA8-F1-model_v4', 20), ('AF-Q86Y28-F1-model_v4', 39)]
    def arity_cluster_selection(self):
        n = len(self.m_selection_list)
        t = 10

        if n<t:
            msg = "=== Too few structures for clustering: %d < %d. exiting" % (n,t)
            print(msg)
            return
        else:
            msg = "=== Clustering %d structures with EMD" % n
            print(msg)

        ifiles = []
        for i in range(0, len(self.m_selection_list)):
            # ifiles.append( "%s/%s.pdb" % (self.m_dpath, self.m_selection_list[i]) )
            ifiles.append( "%s.pdb" % self.m_selection_list[i] )

        # pass them to compute signatures
        afd = AF_arity_directory(self.m_dpath)

        values = [str(x) for x in self.m_options.qrect]
        sel_tag = "-rect%s" % "x".join(values)

        afd.run_for_subset(set(ifiles), sel_tag)

    # # for HSapiens-arity.csv
    # def arity_query(self, fpath):
    #     assert(len(self.m_options.qrect) == 4)
    #     xmin = self.m_options.qrect[0]; xmax = self.m_options.qrect[1]
    #     ymin = self.m_options.qrect[2]; ymax = self.m_options.qrect[3]

    #     print("=== Querying ", fpath)
    #     df = pd.read_csv(fpath, header=None)
    #     names        = df.iloc[:, 0].tolist()
    #     matrix_df = df.iloc[:, 1:]  # This slices the DataFrame to exclude the first column
    #     matrix_np = matrix_df.to_numpy()
    #     (n,d) = matrix_np.shape
    #     assert((d-1) %3 == 0) # num aa + num_quantiles * (q, arity_q, q_real)
    #     num_triples = (d-1)//3


    #     selection = []
    #     # we build the arity map with the first and last triples
    #     for i in range(0, n):
    #         num_aa = int(matrix_np[i,0])
    #         arity_min = matrix_np[i,2]
    #         arity_max = matrix_np[i,3*num_triples-1]
    #         if  arity_min >= xmin and  arity_min <= xmax and\
    #             arity_max >= ymin and  arity_max <= ymax:
    #             selection.append( (names[i], num_aa ) )
    #     # pairs (pdbid, #aa)
    #     selection_sorted = sorted(selection, key=lambda p : p[1])
    #     # plain list
    #     self.m_selection_list = [p[0] for p in selection_sorted]

    # PDB_name,cp_fraction,mean_pers, pers_entropy
    #human-AF-Q96MU5-F1-model_v4,0.045,0.781,1.049
    def get_min_max_indices(self, vname):
        # min_index = np.argmin(self.m_matrix_np[:, col_index])
        # max_index = np.argmax(self.m_matrix_np[:, col_index])
        vals = self.m_df[vname].to_numpy()
        return (np.argmin(vals), np.argmax(vals))

    def scatter_2D(self, vnames, labels, oftag):

        ofpath = "%s/%s-%s.png" % (self.m_odir, self.m_model, oftag)
        assert(len(vnames)==2)
        xyz = self.m_df[vnames ].to_numpy()
        x = xyz[:, 0]
        y = xyz[:, 1]
        m, b = np.polyfit(x, y, deg=1)

        r, p = scipy.stats.pearsonr(x, y)
        title = r"Pearson $r=%0.2f$." % r
        #title += "Line y=%s*x+%s" % (round(m, 3), round(b,3))

        plt.scatter(x,y)
        plt.xlabel(labels[0]); plt.ylabel(labels[1])
        plt.title(title)

        if self.m_options.view:
            plt.show()
        plt.savefig(ofpath)
        print("Dumped ",ofpath)
        plt.close()

    def scatter_3D(self, vnames, labels, title, oftag):
        assert(len(vnames)==3)
        ofpath = "%s/%s-%s.png" % (self.m_odir, self.m_model, oftag)

        xyz = self.m_df[vnames ].to_numpy()
        x = xyz[:, 0]
        y = xyz[:, 1]
        z = xyz[:, 2]

        # Create a 3D scatter plot
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')
        ax.scatter(x, y, z)

        ax.set_xlabel(labels[0])
        ax.set_ylabel(labels[1])
        ax.set_zlabel(labels[2])

        if title is not None:
            ax.set_title(title)

        if self.m_options.view:
            plt.show()
        plt.savefig(ofpath)
        print("Dumped ",ofpath)
        plt.close()


    def afstat_plots(self, fpath):

        # values = self.m_df[["num_aa"]].to_numpy()
        # unique, counts = np.unique(values, return_counts=True)
        # plt.hist(values, bins=100)
        # plt.show()
        # sys.exit()

        self.scatter_2D(["num_aa", "NCC_max_pLDDT"], ["#a.a.",  "#CC_MAX for pLDDT"], "aa-x-nn_max_pLDDT")
        self.scatter_2D(["FPCP", "persH"], ['FPCP', 'Pers. entropy'], "FPCP-x-persH")
        self.scatter_2D(["FPCP", "meanP"], ['FPCP', 'Mean pers.'], "FPCP-x-meanP")
        self.scatter_2D(["meanP", "persH"], ['Mean pers.', 'Pers. entropy'], "meanP-x-persH")
        self.scatter_2D(["persH", "PLM0dot05"],  ['Pers. entropy', 'PLM0dot050'], "persH-x-PLM0dot05")


        if self.m_options.view:
            labels  = ['#a.a.', 'PH', 'Max num c.c.']
            self.scatter_3D(["num_aa", "persH", "NCC_max_pLDDT"], labels, "", "numAA-persH-NCC-max-pLDDT")

            labels  = ['#a.a.', 'PH', 'Frac. pos. crit. pts']
            self.scatter_3D(["num_aa", "persH", "FPCP"], labels, "", "numAA-persH-FPCP")

            labels  = ['#a.a.', 'Pers. entropy', '#persistent maxima']
            self.scatter_3D(["num_aa", "persH", "PLM0dot025"], labels, "", "numAA-persH-PLM0dot025")

    # for HSapiens-afstats.csv
    #name,1:num_aa,2:q25,3:ar25,4:cdf25,5:q50,6:ar50,7:cdf50,8:q75,9:ar75,10:cdf75,11:FPCP,12:meanP,13:persH,14:t25,15:PLM25,16:t50,17:PLM50
    def afstat_query(self, fpath):

        if self.m_options.odir is not None:
            self.m_odir = self.m_options.odir


        print("=== Querying ", fpath)
        self.m_df = pd.read_csv(fpath,  comment='#')# , header=None)
        self.m_names     = self.m_df.iloc[0:, 0].tolist()
        self.m_varnames        = self.m_df.columns.tolist()
        self.m_n,self.m_d = self.m_df.shape
        assert(len(self.m_varnames) == self.m_d)

        #self.m_matrix_np = self.m_df.iloc[0:, 1:].to_numpy(dtype='float')
        #(self.m_n,self.m_d) = self.m_matrix_np.shape

        (m,M) = self.get_min_max_indices('FPCP')
        print("Bounds fcp ",  self.m_df.at[m,'FPCP'], self.m_df.at[M,'FPCP'])
        print("Models matching the bounds are ", self.m_names[m], self.m_names[M])

        (m,M) = self.get_min_max_indices('meanP')
        print("Bounds meanP", self.m_df.at[m,'meanP'], self.m_df.at[M,'meanP'])
        print("Models matching the bounds are ", self.m_names[m], self.m_names[M])

        (m,M) = self.get_min_max_indices('persH')
        print("Bounds persH", self.m_df.at[m,'persH'], self.m_df.at[M,'persH'])
        print("Models matching the bounds are ", self.m_names[m], self.m_names[M])


        # Selection: set filters and go
        if self.m_options.fpath_filters is None:
            print("Note in query mode, exiting")
            return
        filters = NP_filters(self.m_df, self.m_options.fpath_filters)

        selection = []
        for i in range(0, self.m_n):
            if filters.select(i):
                selection.append(self.m_names[i])

        # pairs (pdbid, #aa)
        # selection_sorted = sorted(selection, key=lambda p : p[1])
        # plain list
        print("Modelels selected:", selection)
        print("Num models selected:", len(selection))


    def run(self):
        odir = None

        # $afdb/HSapiens/HSapiens-gen-arity/HSapiens-afstats.csv
        fpath = self.m_options.fpath
        self.m_dpath = os.path.dirname(fpath) # directory containing the file
        self.m_model = os.path.basename(os.path.dirname(self.m_dpath))

        self.m_odir = self.m_dpath
        self.m_dpath = os.path.dirname(self.m_dpath)
        fname = os.path.split(fpath)[1]

        # Obsolete: see afstats_query() which is more general
        # if re.search("arity", fname):
        #     assert( len(self.m_options.qrect)==4 )
        #     self.m_options.action = "query"
        #     self.arity_query(fpath)
        #     self.arity_cluster_selection()

        if re.search("afstats", fname):
            self.afstats_query(fpath)
            self.afstats_plots()


##================================================================================
#options
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter, allow_abbrev=False)

parser.add_argument("-f", "--fpath", nargs='+', default=[], dest="fpaths", help="File path of the database processed")
parser.add_argument("-o", "--odir", dest="odir", help="Output directory")
parser.add_argument("-F", "--filters", dest="fpath_filters", default=None, help="File defining filters")
#parser.add_argument("-m", "--mode", default="list", dest="mode", help="list, query/que")

parser.add_argument("-v", action="store_true", dest="verbose", default=False, help="Verbose")
parser.add_argument("-V", action="store_true", dest="view", default=False, help="View")


options = parser.parse_args()
proj   = Project(options)
proj.run()
