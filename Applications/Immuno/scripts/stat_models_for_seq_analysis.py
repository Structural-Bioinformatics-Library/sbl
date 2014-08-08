#!/usr/bin/python

import sys
import os
import heapq
import numpy as np
import pylab as plt
import operator
import math
import colorsys
from itertools import chain
from bitstring import BitArray
from scipy.stats import scoreatpercentile
import mpl_toolkits.axisartist as AA
from mpl_toolkits.axes_grid1 import host_subplot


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
            #"Gain" in fn and get_first_number_from_file_name(fn) < 4)
            "Gain" in fn)


def update_best(nb_best_kept, best_kept, worst_indx, elt, comp1, comp2, comp_best):
    # here, elt = (mask, score)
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

def get_nb_bins(data):
    # interquartile range
    iqr = scoreatpercentile(data, 75) - scoreatpercentile(data, 25)
    h = 2.0 * iqr / len(data)**(1.0/3) # Freedman-Diaconis
    if h == 0:
        return  1
    else:
        return max(10, math.ceil((max(data) - min(data)) / h))

def make_and_save_hist(data, title, xlab, ylab, filename, ftype):
    nb_bins = get_nb_bins(data)
    fig = plt.figure()
    ax = host_subplot(111, axes_class=AA.Axes)
    ax.hist(data, bins=nb_bins, linewidth=0, color='0.50')
    ax.xaxis.get_major_formatter().set_powerlimits((-2, 3))
    ax.yaxis.get_major_formatter().set_powerlimits((-2, 3))
    ax.set_title(title)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    # little data: the histogram might be unreliable, so we overlay a dotplot
    # note: requires sorting the data which also explains the threshold.
    if (len(data) < 10000):
        x = np.linspace(min(data), max(data), len(data))
        par1 = ax.twinx()
        par1.plot(x, sorted(data), "r+", markersize=3)
        par1.yaxis.get_major_formatter().set_powerlimits((-2, 3))
        par1.set_ylabel(xlab + " (dotplot)")
    fig.savefig(filename, type=ftype)
    plt.close(fig)

def make_and_save_stacked_hist(data, title, xlab, ylab, filename, ftype):
    nb_pts = sum(len(x) for x in data)
    nb_bins = max(10, min(math.ceil(math.sqrt(nb_pts)), 100))
    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.hist(data, bins=nb_bins , histtype="barstacked", label=[str(x) for x in xrange(len(data))], 
            color=get_colors(len(data)), linewidth=0)
    ax.xaxis.get_major_formatter().set_powerlimits((-2, 3))
    ax.yaxis.get_major_formatter().set_powerlimits((-2, 3))
    ax.set_title(title)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    ax.legend(bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0.)
    plt.subplots_adjust(right=0.85)
    fig.savefig(filename, type=ftype)
    plt.close(fig)
    

def make_and_save_boxplot(data, title, xlab, ylab, filename, ftype):
    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.xaxis.get_major_formatter().set_powerlimits((-2, 3))
    ax.yaxis.get_major_formatter().set_powerlimits((-2, 3))
    ax.boxplot(data)
    ax.set_title(title)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    ax.set_xticklabels([str(x) for x in xrange(len(data))])
    fig.savefig(filename, type=type)
    plt.close(fig)

def get_colors(n):
    res = []
    for i in xrange(n):
        h = float(i) / n * 120
        s = i % 8.0 / 10 + 0.3
        v = i % 6.0 / 7 + 0.28
        res.append(colorsys.hsv_to_rgb(h/360, s, v))
    return res


def count_lines(filename):
    f = open(filename, "r")
    buf = mmap.mmap(f.fileno(), 0)
    lines = 0
    readline = buf.readline
    while readline():
        lines += 1
    return lines


nb_best_kept = 10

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
                       "Code length", "Number of masks", fname + ".pdf", "pdf")
    pp_cl(best_kept_file)

print("all")
pp_cl(best_kept_total)

# release reference for the garbage collector (will it free some memory?)
cl_file = None
best_kept_file = None
best_kept_total = None

make_and_save_boxplot(ew_total, "Effective width vs Code length", "Effective width", "Code length", 
                      "effective_width_vs_code_length.pdf", "pdf")

# release reference for the garbage collector (will it free some memory?)
ew_total = None

make_and_save_stacked_hist(cl_total, "Histogram of code lengths for all files", 
                   "Code length", "Number of masks", "Code_length_all.pdf", "pdf")

make_and_save_boxplot(cl_total, "Model order vs Code length", "Order", "Code length", 
                      "order_vs_code_length.pdf", "pdf")

# release reference for the garbage collector (will it free some memory?)
cl_total = None

"""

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

# release reference for the garbage collector (will it free some memory?)
gain_file = None
best_kept_file = None
best_kept_total = None

    
make_and_save_hist(nei_total[1], "Histogram of gains for all files (neighbours only)", 
                   "Gain", "Number of masks", "Gain_all_neighbours_only.pdf", "pdf")

make_and_save_boxplot(nei_total, "Neighbours vs Gain", "0: not neighbours, 1: neighbours",
                      "Gain", "neighbours_vs_gain_boxplot.pdf", "pdf")
nei_total = None

make_and_save_boxplot(gain_total, "Starting order vs Gain", "Starting order", "Gain",
                   "starting_order_vs_gain_boxplot.pdf", "pdf")

make_and_save_stacked_hist(gain_total, "Histogram of gains for all files", 
                   "Gain", "Number of masks", "Gain_all.pdf", "pdf")



"""
