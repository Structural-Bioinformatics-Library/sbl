#! /usr/bin/python

from __future__ import division
import matplotlib as mpl
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import igag_analysis as igag
import time
import math
import numpy as np
from operator import mul, add, div
import sys
import scipy.stats as stat

"""
mpl.rcParams["axes.labelsize"] = 20
mpl.rcParams["xtick.labelsize"] = "large"
"""
font = {'size': 20}
mpl.rc('font', **font)

RND_CONST = 1
RND_PRCT_CONST = 1
UNIT_FIG_WIDTH = 10
UNIT_FIG_HEIGHT = 8

def prepare_scatterplot(x, y, title, xlab, ylab, figure, w=1, h=1, pos=1, pax=None, symbol='o', col='r', lab=""):
    ax = None
    if (not pax):
        ax = figure.add_subplot(h, w, pos)
    else:
        ax = pax
    ax.plot(x, y, marker=symbol, color=col, alpha=0.6, linestyle="None", label=lab, clip_on=False)
    if (not pax):
        ax.set_xlabel(xlab)
        ax.set_ylabel(ylab)
        ax.set_title(title)
    return ax

def prepare_3D_scatterplot(x, y, z, title, xlab, ylab, zlab, figure, w=1, h=1, pos=1, pax=None, symbol='o', col='r', lab=""):
    ax = None
    if (not pax):
        ax = fig.add_subplot(h, w, pos, projection='3d')
    else:
        ax = pax
    ax.plot(x, y, z, marker=symbol, color=col, alpha=0.6, linestyle="None", label=lab, clip_on=False)
    if (not pax):
        ax.set_xlabel(xlab)
        ax.set_ylabel(ylab)
        ax.set_zlabel(zlab)
        ax.set_title(title)
    return ax

def prepare_hist(x, title, xlab, figure, w=1, h=1, pos=1):
    ax = figure.add_subplot(h, w, pos)
    ax.hist(x, color="gray", alpha = 0.6)
    ax.set_xlabel(xlab)
    ax.set_title(title)
    return ax

def prepare_label_boxplots(data, labels, title, figure, w=1, h=1, pos=1):
    cols = ["white", "gray", "#FED2DD", "#C80000", "#FFA900", "#9C41D7", "gray", "gray", "gray", "gray", "gray", \
            "gray", "gray", "#D7FEF9", "#6060E4", "#46D500", "#3F9D3F", "gray", "gray", "gray", "gray", "gray", "gray"]
    ax = figure.add_subplot(h, w, pos)
    box = ax.boxplot(data, notch = False, patch_artist=True)
    # color the boxes
    for patch, color in zip(box['boxes'], cols):
        patch.set_facecolor(color)
    ax.set_title("%s" % title)
    ax.set_xticklabels(labels, rotation="vertical")
    return ax

def prepare_boxplots(data, labels, title, figure, w=1, h=1, pos=1):
    ax = figure.add_subplot(h, w, pos)
    box = ax.boxplot(data)
    ax.set_title("%s" % title)
    ax.set_xticklabels(labels, rotation="vertical")
    return ax

def get_stats_summary(data = []):
    if data == []:
        return "min average median max"
    minval = round(min(data), RND_CONST)
    avg = round(np.mean(data), RND_CONST)
    median = round(np.median(data), RND_CONST)
    maxval = round(max(data), RND_CONST)
    return "%s %s %s %s" % (minval, avg, median, maxval)

# From a dictionary containing the data indexed by key consisting
# of several elements, computes the number of plots that will be 
# displayed in each figure.
# Example: data = {("Mouse", "Peptide"): [123, 34, 5], 
#                  ("Mouse", "Protein"): [456, 2345, 35],
#                  ("Human", "Peptide"): [333, 73, 35],
#                  ("Human", "Protein"): [34, 45, 45],
#                  ("Human", "DNA"): [477, 245, 346]}
# return value:
# dims = {"Mouse": (2, 1), "Human": (2, 2), "Peptide": (2, 1), 
#        "Protein": (2, 1), "DNA": (1, 1)}
def get_figure_dimensions_from_data_with_composed_keys(data):
    nb_plots = {}
    dims = {}
    # count the number of keys in which every element occurs
    for key in data:
        for k in key:
            if k not in nb_plots:
                nb_plots[k] = 0
            nb_plots[k] += 1
    # compute balanced width and height
    for key in nb_plots:
        width = math.ceil(math.sqrt(nb_plots[key]))
        height = math.ceil(nb_plots[key] / width)
        dims[key] = (width, height)
    return dims

# From a dictionary containing the data indexed by key consisting
# of single elements, computes the number of plots that will be 
# displayed in each figure.
# Example: data = {"Mouse": [1, 2, 3], "Human": [3, 4, 5], "Other": [6, 7, 8]}
# return value:
# dim = (2, 2) 
def get_figure_dimensions_from_data_with_single_keys(data):
    nb_plots = len(data)
    # compute balanced width and height
    width = math.ceil(math.sqrt(nb_plots))
    height = math.ceil(nb_plots / width)
    dim = (width, height)
    return dim

# for a 3D plot, makes a "brochette" along the z-axis :).
# note: a set is used to avoid making several brochettes at the same location
def make_brochette_coordinates(d1, d2, d3):
    res = []
    coords = set()
    minval = min(d3)
    maxval = max(d3)
    for i in range(len(d1)):
        coords.add((d1[i], d2[i], minval, maxval))
    for elt in coords:
        res.append( ((elt[0], elt[0]), (elt[1], elt[1]), (elt[2], elt[3])) )
    return res

def safediv(x, y):
    if y == 0:
        return 0
    return x / y

start = time.clock()

# Gathering data
#i################################################################################
col = igag.Igag_data_collector()#rsp="results_IMGT-1A")
#col = igag.Igag_data_collector(rdn="IGAg_data_manager_results")
col.fill_dataset()

# infos about the data
meta = {}

# for the scatterplot of H area vs L area by species and Ag type
h_area = {}
l_area = {}

# distribution of Ag sizes by type
ag_size_distrib = {}

# boxplot of area for all labels by species
area_bxp = {}
labels = []

# H/LCDR1 vs H/LCDR2 vs H/LCDR3 length by species
hcdr1_size = {}
hcdr2_size = {}
hcdr3_size = {}
lcdr1_size = {}
lcdr2_size = {}
lcdr3_size = {}

# H/LCDR1 vs H/LCDR2 vs H/LCDR3 area by species
hcdr1_area = {}
hcdr2_area = {}
hcdr3_area = {}
lcdr1_area = {}
lcdr2_area = {}
lcdr3_area = {}

# correlation area vs atom number
total_area = []
total_atom_nb = []

# side chain proportions
sidechain_props = {}

print (time.clock() - start)
start = time.clock()

for entry in col.dataset.entries:
    
    # meta data
    key = (entry.categories["species"], entry.categories["ag_type"])
    if key not in meta:
        meta[key] = 0
    meta[key] += 1        

    # H vs L
    key = (entry.categories["species"], entry.categories["ag_type"])
    # only one check because they are updated together
    if key not in h_area:
        h_area[key] = []
        l_area[key] = []
    h_area[key].append(entry.hierarchical_data_area["AgH"])
    l_area[key].append(entry.hierarchical_data_area["AgL"])

    # Ag size
    key = entry.categories["ag_type"]
    if key not in ag_size_distrib:
        ag_size_distrib[key] = []
    ag_size_distrib[key].append(entry.global_data["ag_size"])
    

    # boxplot for all labels by species
    key = (entry.categories["species"], entry.categories["ag_type"])
    if key not in area_bxp:
        area_bxp[key] = []
        for i in range(len(entry.hierarchical_labels)):
            area_bxp[key].append([])
    i = 0
    for lab in entry.hierarchical_labels:
        area_bxp[key][i].append(entry.hierarchical_data_area[lab])
        i += 1

labels = entry.hierarchical_labels

  
# For Alix
# data for 2 sample test between the histograms of tyhe data 
# types for HUman and Mouse
# NB: directories data_alix/Mouse and data_alix/Human should already exist
for key in area_bxp:
    if key[0] not in ["Mouse", "Human"]:
        continue
    dir_name = "data_alix/%s" % key[0]
    fh = open(dir_name + "/%s.txt" % key[1], "w")
    res = []
    # reorder the data
    for i in range(len(labels)):
    #for elt in area_bxp[key]:
        # only primitive labels
        if (not ("1" in labels[i] or \
                 "2" in labels[i] or \
                 "3" in labels[i] or \
                 "4" in labels[i] or \
                 "OTHER" in labels[i])):
             continue
        res.append([])
        for value in area_bxp[key][i]:
            res[-1].append(value)
    for elt in zip(*res):
        for x in elt:
            fh.write(str(x) + " ")
        fh.write("\n")
    fh.close()
    
    
