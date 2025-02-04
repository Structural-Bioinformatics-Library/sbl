#! /usr/bin/python
import pdb
import sys
import argparse

import numpy as np

import matplotlib.pyplot as plt

from sklearn import svm
from sklearn.datasets import make_blobs

from SBL import SESC_tools
from SESC_tools import *
from SBL import SESC_clustering
from SESC_clustering import *

from sklearn.cluster import KMeans
from scipy.stats import pearsonr
from scipy.stats import spearmanr
import os
import csv
import time
import multiprocessing                                                          
import random

def compute_inertia(data, seeds):
    inertia = 0

    for datum in data:
        min_dist = float("inf")
        for seed in seeds:
            dist = np.sum(np.square(datum - seed))
            min_dist = dist if dist < min_dist else min_dist
        inertia += min_dist
    return inertia



def compute_com_inertia(data, seeds_idx):
    nbc = len(seeds_idx)
    seeds = data[seeds_idx]
    num_points = len(data)
    
    coms = np.zeros(seeds.shape)
    cluster_counts = [0] * nbc
    nn1 = []

    for i in range(num_points):
        min_dist = float("inf")

        ci = -1
        for j in range(len(seeds_idx)):
            if i == seeds_idx[j]:
                ci = j
                break

            dist = np.sum(np.square(data[i] - seeds[j]))
            if dist < min_dist:
                min_dist = dist
                ci = j
        
        nn1.append(ci)
        coms[ci] += data[i]
        cluster_counts[ci] += 1

    for i in range(nbc):
        coms[i] /= cluster_counts[i]

    com_inertia = 0

    for i in range(num_points):
        com = coms[nn1[i]]
        dist = np.sum(np.square(data[i] - com))
        com_inertia += dist

    return com_inertia



class Bench_kmpp:
    def __init__(self, options):
        self._num_repeats = options.num_repeats
        self._blind = options.blind
        self._verbose = options.verbose
        self._path = options.path
        self._opath = options.opath
        if os.path.isfile(self._path):
            self._dname = os.path.split(self._path)[-1].split('.')[-2]
        self._nbc = options.nbc
        self._custom_nbcs = None

        if options.custom_nbc_path is not None:
            self._custom_nbcs = dict()
            
            with open(options.custom_nbc_path, "r") as file:
                for line in file:
                    words = line.split()
                    self._custom_nbcs[words[0]] = int(words[1])
        elif options.nbc is None:
            raise Exception("Must set either -nbc or --nbc-path")

        self._com_inertia = options.com_inertia
        self._seeding_depth = options.seeding_depth
        self._second_lap = options.second_lap
        self._reverse = options.reverse
        self._n_local_trials = options.n_local_trials

    def run(self):
        with open(self._opath, "w", newline='') as csvfile:
            writer = csv.writer(csvfile, delimiter=',')
            writer.writerow(["dataset_name", 
                             "com_inertia_min", "com_inertia_mean", "com_inertia_std",
                             "seed_inertia_min", "seed_inertia_mean", "seed_inertia_std",
                             "final_inertia_min", "final_inertia_mean", "final_inertia_std",
                             "seed_pearsonr", "seed_spearmanr",
                             "com_pearsonr", "com_spearmanr", "n_iter", "init_time"])
 
        if os.path.isdir(self._path):
            data_files = [os.path.join(self._path, file) for file in os.listdir(self._path)]
            data_files.sort()
            for filepath in data_files:
                if not filepath.endswith('.csv'):
                    continue

                file = os.path.split(filepath)[-1]
                self._dname = file.split('.')[-2]
    
                if self._custom_nbcs is not None :
                    if file not in self._custom_nbcs.keys():
                        raise Exception("Custom nbc not given for dataset %s" % self._dname)
                
                    self._nbc = round(self._custom_nbcs[file])
                    print("Custom nbc for dataset %s : %s"%(self._dname, self._nbc))
                
                self.bench_method(filepath)
        else:
            if self._custom_nbcs is not None :
                file = os.path.split(self._path)[-1]
                if file not in self._custom_nbcs.keys():
                    raise Exception("Custom nbc not given for dataset %s" % self._dname)
            
                self._nbc = self._custom_nbcs[file]
                print("Custom nbc for dataset %s : %s"%(self._dname, self._nbc))
            
            self.bench_method(self._path)

    def parallel_run(self, params):                       
        pool = multiprocessing.Pool()  # Create a multiprocessing Pool              
        results = pool.starmap(self.run_method, params)  # Use starmap for functions with multiple arguments
        pool.close()  # Close the pool                                              
        pool.join()  # Wait for all processes to finish                             
        return results                             

    def bench_method(self, fpath):
        X = np.loadtxt(fpath, delimiter=',', dtype=float)

        engine = SESC_clustering(X)
        engine._seeding_depth = self._seeding_depth

        com_inertias = []
        seed_inertias = []
        inertias = []
        n_iters = []
        init_times = []

        rd_seeds = []
        for i in range(self._num_repeats):
            rd_seeds.append(random.randrange(0,999999))
        params = [(X, engine, rd_seed) for rd_seed in rd_seeds]

        results = self.parallel_run(params)

        for result in results:
            com_inertias.append(result[0])
            seed_inertias.append(result[1])
            inertias.append(result[2])
            n_iters.append(result[3])
            init_times.append(result[4])



#        for i in range(self._num_repeats):
#            print("(%s/%s)" % (i,self._num_repeats))
#
#            com_inertia, seed_inertia, inertia, n_iter, init_time = self.run_method(X, engine)
#

        self.output_results(com_inertias, seed_inertias, inertias, n_iters, init_times)
        
        if not self._blind:
            self.plot_results(com_inertias, seed_inertias, inertias)

    def run_method(self, X, engine, rd_seed):
        
        random.seed(rd_seed)
        np.random.seed(rd_seed)

        X_std = (X - X.min(axis=0)) / (X.max(axis=0) - X.min(axis=0))
        X = np.nan_to_num(X_std)

        start_time = time.time()
        (seeds_idx, _) = engine.recursive_smart_seeding_via_challenge(X, self._nbc, C=1000, 
                n_local_trials=self._n_local_trials, com_inertia=self._com_inertia, second_lap=self._second_lap, reverse=self._reverse)
        
        init_time = (time.time() - start_time) * 1000

        print("Init finished")
        
        seeds = X[seeds_idx]

        kmeans = KMeans(init=seeds, n_clusters = self._nbc, max_iter=100, tol=1e-6)
        kmeans = kmeans.fit(X)


        com_inertia = compute_com_inertia(X, seeds_idx)
        seed_inertia = compute_inertia(X, seeds)

        inertia = kmeans.inertia_
        n_iter = kmeans.n_iter_

        return com_inertia, seed_inertia, inertia, n_iter, init_time



    def output_results(self, com_inertias, seed_inertias, inertias, n_iters, init_times):

        com_inertia_min = np.min(com_inertias)
        seed_inertia_min = np.min(seed_inertias)
        inertia_min = np.min(inertias)

        com_inertia_mean = np.mean(com_inertias)
        seed_inertia_mean = np.mean(seed_inertias)
        inertia_mean = np.mean(inertias)

        com_inertia_std = np.std(com_inertias)
        seed_inertia_std = np.std(seed_inertias)
        inertia_std = np.std(inertias)

        seed_final_pearsonr, _ = pearsonr(seed_inertias, inertias)
        seed_final_spearmanr = spearmanr(seed_inertias, inertias).statistic

        com_final_pearsonr, _ = pearsonr(com_inertias, inertias)
        com_final_spearmanr = spearmanr(com_inertias, inertias).statistic
        
        n_iter = np.mean(n_iters)
        init_time = np.mean(init_times)

        with open(self._opath, "a", newline='') as csvfile:
            writer = csv.writer(csvfile, delimiter=',')
            writer.writerow([self._dname,
                                com_inertia_min, com_inertia_mean, com_inertia_std,
                                seed_inertia_min, seed_inertia_mean, seed_inertia_std,
                                inertia_min, inertia_mean, inertia_std,
                                seed_final_pearsonr, seed_final_spearmanr,
                                com_final_pearsonr, com_final_spearmanr, n_iter, init_time])

        if self._verbose:
            print("Min COM inertia is : %s"% com_inertia_min)
            print("Mean COM inertia is : %s"% com_inertia_mean)
            print("Std COM inertia is : %s"% com_inertia_std)    

            print("Min seed inertia is : %s"% seed_inertia_min)
            print("Mean seed inertia is : %s"% seed_inertia_mean)
            print("Std seed inertia is : %s"% seed_inertia_std)    

            print("Min final inertia is : %s"% inertia_min)
            print("Mean final inertia is : %s"% inertia_mean)
            print("Std final inertia is : %s"% inertia_std)    
        
            print("Seed inertia pearson correlation is : %s" % seed_final_pearsonr)
            print("Seed inertia spearman correlation is : %s" % seed_final_spearmanr)
            
            print("COM inertia pearson correlation is : %s" % com_final_spearmanr)
            print("COM inertias spearman correlation is : %s" % seed_final_spearmanr)

 
    def plot_results(self, com_inertias, seed_inertias, inertias):
        fig = plt.figure()
        plt.scatter(seed_inertias, inertias)
        plt.xlabel("seed_inertias") 
        plt.ylabel("final_inertias")
        plt.close(fig)
        
        fig = plt.figure()      
        plt.scatter(com_inertias, inertias)
        plt.xlabel("com_inertias") 
        plt.ylabel("final_inertias")
        plt.close(fig)

# options for using from the command line
################################################################################
parser = argparse.ArgumentParser(description='My parser')
# input filename ifname
parser.add_argument("-p", "--path", dest="path", help="Path of dataset or directory of datasets")
parser.add_argument("-nbc", "--num_clusters", type=int, default = 0, dest="nbc", help="Number of clusters")
parser.add_argument("-v", "--verbose", dest="verbose", type=bool, default = False, help="Do we talk")
parser.add_argument("-b", "--blind", dest="blind", type=bool, default = True, help="Do we plot")
parser.add_argument("-n", "--num-repeats", dest="num_repeats", type=int, default = 100, help="Number of repeats")
parser.add_argument("-o", "--outfile", dest="opath", default="results.csv", help="Out file path")
parser.add_argument("--nbc-path", dest="custom_nbc_path", default=None, help="Path of file listing custom nbc values for each dataset")


parser.add_argument("-sd", "--seeding-depth", dest="seeding_depth", type=int, default=0, help="Seeding depth for recursive kmpp")
parser.add_argument("-sl", "--second-lap", dest="second_lap", type=int, default=0, help="Seeding depth for recursive kmpp")
parser.add_argument("-com", "--com-inertia", dest="com_inertia", default=False, help="Whether to use center of mass inertia")
parser.add_argument("-rv", "--reverse", dest="reverse", default=True, help="Whether perform selection in reverse order or not")
parser.add_argument("-nt", "--n-local-trials", dest="n_local_trials", type=int, default=0, help="Number of local trials in greedy kmpp")

options = parser.parse_args()
proj = Bench_kmpp(options)
proj.run()
