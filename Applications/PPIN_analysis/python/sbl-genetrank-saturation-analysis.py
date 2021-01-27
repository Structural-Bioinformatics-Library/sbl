#! /usr/bin/python
## https://pymotw.com/2/argparse/
## (https://docs.python.org/3/library/argparse.html)

## January 25: with cell fate demo: abandoned
# nb: had to (1)stop at r=0.71,  (2) adapt the values of k and tau to the num of sources and targets
# ../sbl-ppin-saturation-analysis.py -k 5 10 15 20 25 30 35 40 45 49  --tau 1 20 40 -P sat satk --ks 10 20 30 40 49 --rs 0.01 0.2 0.4 0.6 0.7 --rrange 0 0.8 --odir /home/fcazals/projects/proj-research/sc-cancer-omics/tex/fig-cell-fate-demo/maxLogScores-rmax0dot8--O00429 --rrange 0 0.71 -R

## January 22: with cell fate demo: abandoned
# nb: had to (1)stop at r=0.71,  (2) adapt the values of k and tau to the num of sources and targets
# ../sbl-ppin-saturation-analysis.py -k 5 10 15 20 25 30 35 40 45 49  --tau 1 20 40 -P sat satk --ks 10 20 30 40 49 --rs 0.01 0.2 0.4 0.6 0.7 --rrange 0 0.8 --odir /home/fcazals/projects/proj-research/sc-cancer-omics/tex/fig-cell-fate-demo/maxLogScores-rmax0dot8 --rrange 0 0.71 -R


## January 18

# ../sbl-ppin-saturation-analysis.py -k 5 10 15 20 25 30 35 40 45 50 --tau 1 20 41 -P sat satk --ks 10 20 30 40 50 --rs 0.01 0.2 0.4 0.6 0.8 --rrange 0 0.8 --odir /home/fcazals/projects/proj-research/sc-cancer-omics/tex/fig-saturation-v1/maxLogScores-rmax0dot8


## January 17
# ../sbl-ppin-saturation-analysis.py -k 5 10 15 20 25 30 35 40 45 50 --tau 1 20 39 -P sat satk --ks 10 20 30 40 --rs 0.1 0.2 0.3 0.4 0.5 --rrange 0 0.5 --odir /home/fcazals/projects/proj-research/sc-cancer-omics/tex/fig-saturation-v1/maxLogScores
# ../sbl-ppin-saturation-analysis.py -k 5 10 15 20 25 30 35 40 45 50 --tau 1 20 39 -P sat satk --ks 10 20 30 40 --rs 0.1 0.2 0.3 0.4 0.5 --rrange 0 0.5 --odir /home/fcazals/projects/proj-research/sc-cancer-omics/tex/fig-saturation-v1/maxLogScores -R


## January 10
## Tests
#./sbl-ppin-saturation-analysis.py -k 5 10 15 --tau  20  -P sat -t

## Genes, rvalues descending order
# ./sbl-ppin-saturation-analysis.py -k 30 --tau 20 -P satk -R --rrange .3 .5 --verbose 1


## Figs
# ../sbl-ppin-saturation-analysis.py -k 5 10 15 20 25 30 35 40 45 50 --tau 1 20 39 -P sat satk --ks 10 20 30 40 --rs 0.1 0.2 0.3 0.4 0.5
# ../sbl-ppin-saturation-analysis.py -k 5 10 15 20 25 30 35 40 45 50 --tau 1 20 39 -P sat satk --ks 10 20 30 40 --rs 0.1 0.2 0.3 0.4 0.5 -R


import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse
import math

import matplotlib.pyplot as plt
from matplotlib import cm

import numpy as np
from mpl_toolkits.mplot3d import Axes3D

## todo: move into SBL and rename file as SBL_PPIN_saturation.py ... will become a module

# map r to the list of topk pairs
# 0                                 2                                  4               6                              8                               10
# Source (Protein)  Source (Gene)   Target (Protein)  Target (Gene)   XP      PX      Ratio XP PX     Ratio PX XP     XP (logscale)   PX (logscale)   Ratio XP PX (logscale)  Ratio PX XP (logscale)
# Q969V5  MUL1    Q9NR28  DIABLO                                     0.71  2.15        0.33           3.02            -0.34           0.76            -0.44                   -2.25


#i################################################################################
##\sbl_add_package_main_class{PPIN_analysis,SBL::SBL_PPIN_saturation::Source_target_record,
## Short,
## Long
## }
#i################################################################################
class Source_target_record:

    def __init__(self, line):
        aux = re.split("\s+",line.rstrip())
        if (len(aux))!=8 and (len(aux))!=6:
            print(line)
            sys.exit("Format problem: 6 or 8 columns expected")

        # Source (Protein)	Source (Gene)	Target (Protein)	Target (Gene)	XP	PX	Ratio XP PX	Ratio PX XP
        # Q969V5	MUL1	Q9NR28	DIABLO	0.20711445970314146	4.443434614262395	0.046611344080174394	21.454004807926975
        score_xp = float(aux[4])
        if score_xp>0:
            logscore_xp = math.log(score_xp)
        else:
            logscore_xp = float('-inf')

        score_px = float(aux[5])
        if score_px>0:
            logscore_px = math.log(score_px)
        else:
            logscore_px = float('-inf')
        max_score = max(logscore_xp, logscore_px)


        # v0: the file output contained the log scores
        #Source (Protein)	Source (Gene)	Target (Protein)	Target (Gene)	XP	PX	Ratio XP PX	Ratio PX XP	XP (logscale)	PX (logscale)	Ratio XP PX (logscale)	Ratio PX XP (logscale)
        #Q969V5	MUL1	Q9NR28	DIABLO	0.21019511826247256	4.443434614262395	0.04730464978325437	21.139570942431867	-1.5597190450598175	1.4914276391702461	-1.045789285444358	-0.9562155722173975
        ### plain scores
        ###max_score = max(abs(float(aux[4])), abs(float(aux[5])))   # scores
        # scores, log scale
        #max_score = max(float(aux[8]), float(aux[9]))

        # ratios, log scale
        # max_score = max(abs(float(aux[10])), abs(float(aux[11]))) # max(  log(XP)/log(PX), log(PX)/log(XP))

        self.source = aux[0]
        self.target  = aux[2]
        self.score = max_score

#i################################################################################
##\sbl_add_package_main_class{PPIN_analysis,SBL::SBL_PPIN_saturation::Source_record,
## Short,
## Long
## }
#i################################################################################

class Source_record:
    tau = 1

    def __init__(self, source):
        # list of tuples with all targets
        self.source = source
        self.st_records = [] # all targets for that source
        self.ave_score = -1

    def get_num_st_records(self):
        return len(self.st_records)

    def process_line(self, line):
        record = Source_target_record(line)
        self.st_records.append(record)

    # score: ave of top p values
    def compute_ave_score(self):
        # sort in place, descending order
        self.st_records.sort(key=lambda x: x.score, reverse=True)

        sum = 0.
        #pdb.set_trace()
        #print("ave over num targets"+str(len(self.st_records)))
        for i in range(0, Source_record.tau):
            #print(Source_record.tau, i, len(self.st_records)) # debug
            sum += self.st_records[i].score
        self.ave_score = sum / Source_record.tau

        return self.ave_score

    def get_targets(self):
        targets = set()
        for r in self.st_records:
            targets.add( r.target )
        return targets

# Main class
#1. fill map of ST records
#2. compute the ave value for each of them
#3.sort the S_records

# X: 226 P:42
#i################################################################################

#i################################################################################
##\sbl_add_package_main_class{PPIN_analysis,SBL::SBL_PPIN_saturation::XP_PX_DB,
## Short,
## Long
## }
#i################################################################################

class XP_PX_DB:
    def __init__(self, rrange, verbose):
        if len(rrange)!=2 or rrange[0]>rrange[1] or rrange[0]<0 or rrange[1]>1:
            print(rrange)
            sys.exit("Range provided for values of r is not correct: 0 \leq lb < ub <= 1\n")
        self.rrange = rrange

        #self.dirs = []
        self.r_values = []
        self.r_to_s_records = {}  # all st records for one source
        self.num_sources_set = set()
        self.num_targets_set = set()
        self.verbose = verbose

        self.collect_results_for_each_r()

        # make sure we have the same number of sources and targets in all runs
        if len(self.num_sources_set) != 1:
            print(self.num_sources_set)
            sys.exit("Num sources should be the same for all values of r")

        if len(self.num_targets_set) != 1:
            print(self.num_targets_set)
            sys.exit("Num targets should be the same for all values of r")

    def get_num_sources(self):
        return list(self.num_sources_set)[0]
    def get_num_targets(self):
        return list(self.num_targets_set)[0]

    def get_num_r(self):
        return len(self.r_values)

    def get_rmin(self):
        return min(self.r_values)
    def get_rmax(self):
        return max(self.r_values)

    def get_and_filter_restart_rate(self, ifn):
        r_re = re.compile("r(\d.\d+)")
        dfn = os.path.split(ifn)
        r_rem = r_re.search(dfn[0])
        r = -1
        if r_rem:
            r = float(r_rem[1])

            # range has been passed: make sure the current r is in the range
            if r<self.rrange[0] or r>self.rrange[1]:
                r = -1
        return r

    # grab the list of topk pairs is all directories
    # computes the icnremental size for the union up to a given value of r
    def collect_results_for_each_r(self):

        # candidate directories are r*.*
        cmd = "ls -d r*.*/"
        lines = os.popen(cmd).readlines()
        dirs = []
        for line in lines:
            dirs.append(line.rstrip())

        # r must be in the range provided
        num_r = 1
        for dir in dirs:
            ifn = "%s/pairwise_scores.csv" % dir
            r = self.get_and_filter_restart_rate(ifn)
            if r>=0 and r<= 1.:
                self.process_file(ifn, r)
                #self.dirs.append(ifn) # nb: used by get_num_r()
                self.r_values.append(r)

    # todo: use numpy
    def process_file(self, ifn, r):
        msg = "Processing %s with restart rate %s" % (ifn,r)


        # 1. ascribe each line to its Source_record
        lines = open(ifn, "r").readlines()

        s_records = {}

        for i in range(1, len(lines)):
            line =  lines[i]
            aux = re.split("\s",line.rstrip())
            # largest value
            try:
                source = aux[0]
                if not source in s_records:
                    s_records[ source ] = Source_record(source)

                s_records[source].process_line(line)
            except ValueError:
                #print(ifn, "Line does not comply with the 12 fields format")
                continue

        # one pass on all sources to find all targets
        all_targets = set()
        for s in s_records.keys():
            all_targets = all_targets.union( s_records[s].get_targets() )

        num_sources = len(s_records); self.num_sources_set.add(num_sources)
        num_targets = len(all_targets); self.num_targets_set.add(num_targets)
        msg += "; num sources: %s; num targets: %s" % (num_sources, num_targets)
        print(msg)

        self.r_to_s_records[r] = s_records

    def check_each_source_has_tau_records(self, tau):
       for r in self.r_to_s_records.keys():
            s_records = self.r_to_s_records[r]
            for s in s_records:
                if s_records[s].get_num_st_records()<tau:
                    msg = "[r=%s] Source %s has %s st records, which is < %s to the tau value requested. aborting => lower tau." % \
                        (r, s,  s_records[s].get_num_st_records(), tau)
                    print(msg)
                    sys.exit()

    def sort_sources_using_tau_st_records(self, tau):
        Source_record.tau = tau

        r_to_complete_set = {}
        for r in self.r_to_s_records.keys():
            s_records = self.r_to_s_records[r]
            for s in s_records:
                s_records[s].compute_ave_score()

            # 2. sort source records
            s_sorted_recs = list(s_records.values())
            s_sorted_recs.sort(key=lambda x: x.ave_score, reverse=True)
            r_to_complete_set[r] = s_sorted_recs

            # debug: for each value of r, print top 5 sources

            if self.verbose==2:
                print("For r=",r,"  top 5 sources after sorting with p=",p)
                for i in range(0,6):
                    print(s_sorted_recs[i].source, s_sorted_recs[i].ave_score)

        return r_to_complete_set

# Sat_plotter
#i################################################################################

#i################################################################################
##\sbl_add_package_main_class{PPIN_analysis,SBL::SBL_PPIN_saturation::Saturation_plotter,
## Short,
## Long
## }
#i################################################################################

class Saturation_plotter:
    # a3: 3d array
    # indices in 3D arrays: prk

    #def __init__(self, a3, zlabel, tau_values, r_values, k_values, kslices_values, rslices_values, r_mode):
    def __init__(self, odir, a3, zlabel, options, r_values, r_mode):
        self.odir = odir
        self.a3 = a3

        self.r_values = r_values
        self.rmin = min(r_values)
        self.rmax = max(r_values)

        self.options = options

        for tau in self.options.tau_values:
            print("Current value of p:",tau)
            self.plot_surface_at_tau_value(tau, r_mode, zlabel)

            if self.options.kslices_values:
                self.plot_kslices(tau, r_mode, zlabel)
            if self.options.rslices_values:
                self.plot_rslices(tau, r_mode, zlabel)

    # https://www.pythoninformer.com/python-libraries/numpy/index-and-slice/
    # recall that the data matrix is index by (tau, r, k)
    def plot_surface_at_tau_value(self, tau, r_mode, zlabel):

        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

        m = self.a3[ self.options.tau_values.index(tau),:,:].transpose() # 2d matrix
        rvalues = np.array(self.r_values)
        kvalues = np.array(self.options.k_values)
        R,K = np.meshgrid(rvalues, kvalues)

        title = "r values %s, tau=%s" % (r_mode,tau)

        r_string = "r%s-rmin%s-rmax%s" % (r_mode, self.rmin, self.rmax)
        r_string = re.sub("\.", "dot", r_string)
        ofname = "%s/genetrank-%s-tau%s-%s--surface.png" % (self.odir, zlabel,tau,r_string)
        ofname = re.sub(' ','-', ofname)

        ax.set_title(title) # ("p=%s" % tau))

        ax.set_xlabel("r")
        ax.set_ylabel("k")
        ax.set_zlabel(zlabel) # "saturation")
        ax.plot_surface(R, K, m, cmap=cm.coolwarm)
        plt.savefig(ofname)
        if self.options.view:
            plt.show()

    # recall that the data matrix is index by (tau, r, k)
    def plot_kslices(self, tau, r_mode, zlabel):
        rvalues = np.array(self.r_values)
        fig,ax= plt.subplots()

        title = "r values %s order, tau=%s, slice(s) at k=cst" % (r_mode,tau)

        r_string = "r%s-rmin%s-rmax%s" % (r_mode, self.rmin, self.rmax)
        r_string = re.sub("\.", "dot", r_string)
        ofname = "%s/genetrank-%s-tau%s-%s--kslices.png" % (self.odir, zlabel,tau,r_string)
        ofname = re.sub(' ','-', ofname)

        ax.set_xlabel('r')
        ax.set_title(title)
        ax.set_ylabel(zlabel)

        # grid in background
        ax.set_axisbelow(True)
        ax.xaxis.grid(color='gray', linestyle='dashed')
        ax.yaxis.grid(color='gray', linestyle='dashed')
        #plt.rc('axes', axisbelow=True)

        markers = ["1", "2", "3", "4"]
        n = 1
        for ks in self.options.kslices_values:
            ks_index = self.options.k_values.index(ks)
            data = self.a3[ self.options.tau_values.index(tau),:,ks_index].transpose() # vector

            l = "k=%s" % ks
            ax.plot(rvalues, data, label=l,  marker = markers[n % 4])
            n += 1
        ax.legend()
        plt.savefig(ofname)
        if self.options.view:
            plt.show()

   # recall that the data matrix is index by (tau, r, k)
    def plot_rslices(self, tau, r_mode, zlabel):
        kvalues = np.array(self.options.k_values)
        fig,ax= plt.subplots()

        title = "r values %s order, tau=%s, slice(s) at r=cst" % (r_mode,tau)

        r_string = "r%s-rmin%s-rmax%s" % (r_mode, self.rmin, self.rmax)
        r_string = re.sub("\.", "dot", r_string)
        ofname = "%s/genetrank-%s-tau%s-%s--rslices.png" % (self.odir, zlabel,tau,r_string)
        ofname = re.sub(' ','-', ofname)

        ax.set_xlabel('k')
        ax.set_title(title)
        ax.set_ylabel(zlabel)

        # grid in background
        ax.set_axisbelow(True)
        ax.xaxis.grid(color='gray', linestyle='dashed')
        ax.yaxis.grid(color='gray', linestyle='dashed')
        #plt.rc('axes', axisbelow=True)

        markers = ["1", "2", "3", "4"]
        n = 1
        for rs in self.options.rslices_values:
            rs_index = self.r_values.index(rs)
            data = self.a3[ self.options.tau_values.index(tau),rs_index,:].transpose() # vector

            l = "r=%s" % rs
            ax.plot(kvalues, data, label=l,  marker = markers[n % 4])
            n += 1
        ax.legend()
        plt.savefig(ofname)
        if self.options.view:
            plt.show()



# Main class
#i################################################################################
#i################################################################################
##\sbl_add_package_main_class{PPIN_analysis,SBL::SBL_PPIN_saturation::Saturation_analyzer,
## Short,
## Long
## }
#i################################################################################
class PPI_saturation_analyzer:

    def __init__(self, options):
        self.options = options

        self.db = None # the DB to be created
        self.r_values = []
        self.num_X = 226 # todo: replace by stat from the DB

        self.r_to_complete_set = {} # Nb: retrieved from the DP for each value of tau
        self.ofp_stats = None # one output file for each value of tau
        self.ofp_genes = None # one output file for each value of tau
        self.ofp_scores = None

        # list of validated genes
        # genes_validated_list = ["O15304", "P78537", "P0CW18", "P53007", "Q9Y2X8", "Q6UW78", "O00429"]
        genes_validated_list = ["O15304", "P78537", "P0CW18", "P53007", "Q9Y2X8", "O00429", "DNM1L"]

        self.genes_validated = set(genes_validated_list)

    # Nb: the analysis is carried out for each k
    # 1. get the top k genes and their ave_score
    # 2. process r values (increasing or decreasing order), and compute the union of all genes
    def  process_for_k(self, k):

        # 1. trim self.r_to_complete_set to retain the top k only
        r_to_set = {}
        for r in self.r_to_complete_set.keys():
            aset = set()
            recs = self.r_to_complete_set[r]
            for i in range(0, k):
                aset.add( (recs[i].source, recs[i].ave_score) )
            r_to_set[r] = aset

        # one dir for each value of the restart rate r
        n = 1
        all = set()
        # cumulated_saturation = 0
        # cumulated_saturation_k = 0

        if self.options.verbose==1:
            print("\nAnalyzing results for k ", k)

        self.r_values = sorted(list(r_to_set.keys()), reverse=self.options.reverse)
        n = 1
        for r in self.r_values:
            if self.options.verbose ==1 :
                msg = "Saturations for r=%s" % r
                print(msg)
            r_to_set_genes = [x[0] for x in  r_to_set[r]]
            r_to_set_ave_scores = [x[1] for x in  r_to_set[r]]
            # all = all.union( r_to_set[r] ) r_to_set[r] -> r_to_set_genes
            all = all.union( r_to_set_genes )

            # to ease the identification of hits toto
            if self.options.verbose==1:
                print(self.genes_validated.intersection(r_to_set_genes))

            saturation = len(all)/self.db.get_num_sources() # self.num_X
            saturation_k = saturation / k
            saturation_r = saturation / (1 + self.r_values.index(r))

            # tau r k
            prk = (self.options.tau_values.index(Source_record.tau), self.r_values.index(r), self.options.k_values.index(k))
            self.arr_sat[ prk ]  = saturation
            self.arr_satk[ prk ]  = saturation_k

            self.arr_hits[ prk ] = len(self.genes_validated.intersection( r_to_set_genes ) )
            self.arr_cumhits[ prk ] = len(self.genes_validated.intersection(all))

            if self.options.verbose==1:
                msg = "[n:%s r:%s #sources:%s saturation:%f]" % ( n, r, len(all), saturation)
                print(msg)
            n += 1

            # scores
            if r == 0.3:
                msg = "\n\nAve scores for k=%s and r=%s" % (k,r)
                self.ofp_scores.write(msg)
                self.ofp_scores.write(str(r_to_set[r]))

        # dump
        msg = "%s %s %.5f %.5f" % (Source_record.tau,  k, saturation, saturation_k)
        print("Options tau k saturation saturation_k", msg)

        # write stats
        self.ofp_stats.write(msg + "\n")
        # write list of genes
        self.ofp_genes.write( ("k=%s \#genes=%s genes: " % (k,len(all))) + str(all) + "\n")

    def compute_saturations(self, r_mode):
        for tau in self.options.tau_values:
            Source_record.tau = tau

            r_string = "r%s-rmin%s-rmax%s" % (r_mode, self.db.get_rmin(), self.db.get_rmax())
            r_string = re.sub("\.", "dot", r_string)
            ofname_stats = "%s/genetrank-stats-%s-tau%s.txt" % (self.options.odir, r_string,Source_record.tau)
            self.ofp_stats = open(ofname_stats, "w")

            ofname_genes = "%s/genetrank-genes-%s-tau%s.txt" % (self.options.odir, r_string,Source_record.tau)
            self.ofp_genes = open(ofname_genes, "w")

            ofname_scores = "%s/genetrank-scores-%s-tau%s.txt" % (self.options.odir, r_string,Source_record.tau)
            self.ofp_scores = open(ofname_scores, "w")

            # 1. compute ave score for each, for the current value of tau
            self.r_to_complete_set = self.db.sort_sources_using_tau_st_records(tau)

            # 3. Analyze results for all values of k for the current value of tau
            header_stats = "## (#r:%s) tau k saturation saturation_k cumulated_saturation cumulated_saturation_k\n" % self.db.get_num_r()
            self.ofp_stats.write( header_stats )

            header_genes = "## (#r:%s) tau k genes\n" % self.db.get_num_r()
            self.ofp_genes.write( header_genes )

            for k in self.options.k_values:
                self.process_for_k(k)
            self.ofp_stats.close()
            self.ofp_genes.close()
            self.ofp_scores.close()

    def checks(self):
        # check 1: k \leq nu sources !
        for k in self.options.k_values:
            if k>self.db.get_num_sources():
                msg = "k=%s with %s sources: Top k sources cannot be defined. aborring => lower k" % (k, self.db.get_num_sources())
                print(msg)
                sys.exit()

        for tau in self.options.tau_values:
            self.db.check_each_source_has_tau_records(tau)

    def run(self):
        # load DB
        if self.options.test:
            self.options.rrange = [0, 0.01]
        self.db = XP_PX_DB(self.options.rrange, self.options.verbose)

        self.checks()

        self.arr_sat = np.zeros( (len(self.options.tau_values), self.db.get_num_r(), len(self.options.k_values)) )
        self.arr_satk = np.zeros( (len(self.options.tau_values), self.db.get_num_r(), len(self.options.k_values)) )

        self.arr_hits = np.zeros( (len(self.options.tau_values), self.db.get_num_r(), len(self.options.k_values)) )
        self.arr_cumhits = np.zeros( (len(self.options.tau_values), self.db.get_num_r(), len(self.options.k_values)) )

        # saturation for increasing and decreasing values of r
        r_mode = "increasing"
        if self.options.reverse:
            r_mode = "decreasing"

        # main calculation
        self.compute_saturations(r_mode)

        if not os.path.exists(self.options.odir):
            print( ("Output directory does not exits: %s" % self.options.odir) )

        for plot in self.options.plots:
            if plot == "sat":
                plotter = Saturation_plotter(self.options.odir, self.arr_sat, "Saturation", self.options, self.r_values, r_mode)
            elif plot == "satk":
                plotter = Saturation_plotter(self.options.odir, self.arr_satk, "Relative saturation", self.options, self.r_values, r_mode)


        # also plot number of hits, but no slices
        self.options.kslices_values = []
        self.options.rslices_values = []
        plotter_hits = Saturation_plotter(self.options.odir, self.arr_hits, "Hits at r and k", self.options, self.r_values, r_mode)
        plotter_hits = Saturation_plotter(self.options.odir, self.arr_cumhits, "Cumulated hits", self.options, self.r_values, r_mode)


#options
#i################################################################################

# ATT: % is the help="" must be double ie %%
parser = argparse.ArgumentParser(description='My parser')

parser.add_argument("--tau", dest="tau_values", type=int, nargs='+', help="For a source: compute ave score from top p record with targets")
parser.add_argument("-k", dest="k_values", type=int, nargs='+', help="Stability for the top k sources")

parser.add_argument("--rrange", dest="rrange", type=float, nargs='+', default=[0, 1], help="Range of r used to compute unions of top k genes")

parser.add_argument("--ks", dest="kslices_values", type=int, nargs='+', help="Slices at the defined values of k")
parser.add_argument("--rs", dest="rslices_values", type=float, nargs='+', help="Slices at the defined values of r")

parser.add_argument('--view', action="store_true", default=False, dest="view", help='Display plots interactively')
parser.add_argument('--odir', default=".", dest="odir", help="Output directory for png files")

parser.add_argument('-t', action="store_true", default=False, dest='test', help='Test ie use only 3 values of r')
parser.add_argument('--verbose', type=int, nargs='?',   default=0, const=1, dest='verbose', help="Verbose level")

parser.add_argument("-P", dest="plots", type=str, nargs='*', default=[], help="Plot type: sat satk")
parser.add_argument('-R', action="store_true", dest="reverse", default=False, help='Use r values in reverse order')

options = parser.parse_args()
proj   = PPI_saturation_analyzer(options)
proj.run()
