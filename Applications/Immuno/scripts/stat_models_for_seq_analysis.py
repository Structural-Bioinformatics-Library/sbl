#!/usr/bin/python

import sys
import os
import heapq
import numpy as np
import pylab as plt
import operator
import math
from itertools import chain
from bitstring import BitArray
from scipy.stats import scoreatpercentile

# needed to sort file names numerically
def get_first_number_from_file_name(fn):
    for s in os.path.splitext(fn)[0].split("_"):
        if s.isdigit():
            return int(s)

def is_file_code_length(fn):
    return ("txt" in fn and "pdf" not in fn and
            "Code" in fn)

def is_file_gain(fn):
    return ("txt" in fn and "pdf" not in fn and
            "Gain" in fn and get_first_number_from_file_name(fn) < 4)

# elt = (mask, score)
def update_best(nb_best_kept, best_kept, worst_indx, elt, comp1, comp2, comp_best):
    l = len(best_kept)
    if l == 0:
        best_kept.append(elt)
        worst_indx = 0
    elif l < nb_best_kept:
        best_kept.append(elt)
        if comp1(elt[1], best_kept[worst_indx][1]):
            worst_indx = l - 1
    else:
        if comp2(elt[1], best_kept[worst_indx][1]):
            best_kept[worst_indx] = elt
            worst_indx = best_kept.index(comp_best(best_kept, key=lambda x: x[1]))
    return worst_indx

def lt(a, b):
    return a < b

def gt(a, b):
    return a > b

def pp_cl(best):
    for elt in sorted(best, key=lambda x: x[1]):
        print("%s %f" % (elt[0].bin, elt[1]))

def pp_gain(best):
    for elt in sorted(best, key=lambda x: x[1], reverse=True):
        print("%s -> %s %f" % (elt[0][0].bin, elt[0][1].bin, elt[1]))

def make_and_save_hist(data, title, xlab, ylab, filename, ftype):
    # interquartile range
    iqr = scoreatpercentile(data, 75) - scoreatpercentile(data, 25)
    h = 2 * iqr / len(data)**(1/3)
    if h == 0:
        nb_bins = 1
    else:
        nb_bins = math.ceil((max(data) - min(data)) / h)

    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.xaxis.get_major_formatter().set_powerlimits((-2, 3))
    ax.yaxis.get_major_formatter().set_powerlimits((-2, 3))
    ax.hist(data, bins=nb_bins, color='0.80')
    ax.set_title(title)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    fig.savefig(filename, type=ftype)

def make_and_save_boxplot(data, title, xlab, ylab, filename, ftype):
    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.xaxis.get_major_formatter().set_powerlimits((-2, 3))
    ax.yaxis.get_major_formatter().set_powerlimits((-2, 3))
    ax.boxplot(data)
    ax.set_title(title)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    ax.set_xticklabels([str(x) for x in range(len(data))])
    fig.savefig(filename, type=type)
    


nb_best_kept = 5

#i################################################################################

best_kept_total = [] # best masks and associated scores
cl_total = [] # code length
ew_total = [] # effective width
worst_indx_total = 0

uflist = os.listdir('.')
fuflist = [f for f in uflist if is_file_code_length(f)]
flist = sorted(fuflist, key=lambda x: get_first_number_from_file_name(x))
for fname in flist:
    print(fname)

    best_kept_file = []
    cl_file = []
    worst_indx_file = 0
    cl_total.append([])

    fh = open(fname, 'r')    

    for line in fh:
        spl_line = line.strip().split(" ")
        score = float(spl_line[1])
        eff_width = int(spl_line[3])
        mask = BitArray(bin=spl_line[0])
        temp = (mask, score)
        
        worst_indx_file = update_best(nb_best_kept, best_kept_file, worst_indx_file, temp, gt, lt, max)
        worst_indx_total = update_best(nb_best_kept, best_kept_total, worst_indx_total, temp, gt, lt, max)

        cl_total[-1].append(score)
        cl_file.append(score)
        while len(ew_total) <= eff_width:
            ew_total.append([])
        ew_total[eff_width].append(score)

    fh.close()

    make_and_save_hist(cl_file, "Histogram of code lengths for file %s" % fname, 
                       "Codel length", "Number of masks", fname + ".pdf", "pdf")
    pp_cl(best_kept_file)


print("all")
pp_cl(best_kept_total)

make_and_save_hist([x for x in chain.from_iterable(cl_total)], "Histogram of code lengths for all files", 
                   "Codel length", "Number of masks", "Code_length_all.pdf", "pdf")

make_and_save_boxplot(cl_total, "Model order vs Code length", "Order", "Code length", 
                      "order_vs_code_length.pdf", "pdf")

make_and_save_boxplot(ew_total, "Effective width vs Code length", "Effective width", "Code length", 
                      "effective_width__vs_code_length.pdf", "pdf")

print("all")
pp_cl(best_kept_total)


#i################################################################################

best_kept_total = [] # best masks and associated scores
gain_total = [] # code length
nei_total = [] # effective width
worst_indx_total = 0

uflist = os.listdir('.')
fuflist = [f for f in uflist if is_file_gain(f)]
flist = sorted(fuflist, key=lambda x: get_first_number_from_file_name(x))
for fname in flist:
    print(fname)
    best_kept_file = []
    gain_file = []
    worst_indx_file = 0
    gain_total.append([])

    fh = open(fname, 'r')    

    for line in fh:
        spl_line = line.strip().split(" ")
        score = float(spl_line[1])
        nei = int(spl_line[2])
        masks = spl_line[0].split("->")
        transition = (BitArray(bin=masks[0]), BitArray(bin=masks[1]))
        temp = (transition, score)

        worst_indx_file = update_best(nb_best_kept, best_kept_file, worst_indx_file, temp, lt, gt, min)
        worst_indx_total = update_best(nb_best_kept, best_kept_total, worst_indx_total, temp, lt, gt, min)
        
        

        gain_total[-1].append(score)
        gain_file.append(score)
        while len(nei_total) <= nei:
            nei_total.append([])
        nei_total[nei].append(score)

    fh.close()

    make_and_save_hist(gain_file, "Histogram of gains for file %s" % fname, "Gain", 
                       "Number of masks", fname + ".pdf", "pdf")
    pp_gain(best_kept_file)


print("all")
pp_gain(best_kept_total)
    
make_and_save_hist([x for x in chain.from_iterable(gain_total)], "Histogram of gains for all files", 
                   "Gain", "Number of masks", "Gain_all.pdf", "pdf")

make_and_save_hist(nei_total[1], "Histogram of gains for all files (neighbours only)", 
                   "Gain", "Number of masks", "Gain_all_neihbours_only.pdf", "pdf")

make_and_save_boxplot(gain_total, "Starting order vs Gain", "Starting order", "Gain",
                   "order_vs_gain_boxplot.pdf", "pdf")

make_and_save_boxplot(nei_total, "Neighbours vs Gain", "0: not neighbours, 1: neighbours",
                      "Gain", "neighbours_vs_gain_boxplot.pdf", "pdf")


