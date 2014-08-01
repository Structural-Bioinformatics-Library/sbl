#! /usr/bin/python

from __future__ import division
import sys
import time
import math

from operator import mul, add, div

import matplotlib as mpl
from mpl_toolkits.mplot3d import Axes3D
from mpl_toolkits.axes_grid1 import make_axes_locatable
import matplotlib.pyplot as plt

import numpy as np

import scipy.stats as stat

import igag_analysis as igag


"""
mpl.rcParams["axes.labelsize"] = 20
mpl.rcParams["xtick.labelsize"] = "large"
"""
font = {'size': 20}
mpl.rc('font', **font)

RND_CONST = 1
RND_PRCT_CONST = 1
# size for figures with one plot
UNIT_FIG_WIDTH = 11
UNIT_FIG_HEIGHT = 9
# base proportions for figures with multiple plots
MUL_FIG_WIDTH = 9
MUL_FIG_HEIGHT = 7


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
    cols = ["white", "white", "gray", "#FED2DD", "#C80000", "#FFA900", "#9C41D7", "gray", "gray", "gray", "gray", "gray", \
            "gray", "gray", "#D7FEF9", "#6060E4", "#46D500", "#3F9D3F", "gray", "gray", "gray", "gray", "gray", "gray"]
    if len(cols) != len(data):
        sys.exit("Error: prepare_label_boxplots(): %s labels for %s colors" % (len(data), len(cols)))
    means = [np.mean(x) for x in data]
    ax = figure.add_subplot(h, w, pos)
    box = ax.boxplot(data, notch = False, patch_artist=True)
    # color the boxes
    for patch, color in zip(box['boxes'], cols):
        patch.set_facecolor(color)
    ax.scatter(range(1, len(means) + 1), means)
    ax.set_title("%s" % title)
    ax.set_xticklabels(labels, rotation="vertical")
    return ax

def prepare_boxplots(data, labels, title, figure, w=1, h=1, pos=1):
    means = [np.mean(x) for x in data]
    ax = figure.add_subplot(h, w, pos)
    box = ax.boxplot(data)
    ax.scatter(range(1, len(means) + 1), means)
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

# used by make_heatmap_counts()
def cmap_discretize(cmap, N):
    """Return a discrete colormap from the continuous colormap cmap.
    
    cmap: colormap instance, eg. cm.jet. 
    N: number of colors.
    
    Example
    x = resize(arange(100), (5,100))
    djet = cmap_discretize(cm.jet, 5)
    imshow(x, cmap=djet)
    """   
    if type(cmap) == str:
        cmap = plt.cm.get_cmap(cmap)
    colors_i = np.concatenate((np.linspace(0, 1., N), (0.,0.,0.,0.)))
    colors_rgba = cmap(colors_i)
    indices = np.linspace(0, 1., N+1)
    cdict = {}
    for ki,key in enumerate(('red','green','blue')):
        cdict[key] = [ (indices[i], colors_rgba[i-1,ki], colors_rgba[i,ki]) for i in xrange(N+1) ]
    # Return colormap object.
    return mpl.colors.LinearSegmentedColormap(cmap.name + "_%d"%N, cdict, 1024)

# makes a heatmap of [a,b] against c by number of occurences of their combinations
def make_heatmap_counts(a, b, c, fig, chain_str):
    tuples = [(a[i], b[i], c[i]) for i in range(len(a))]
    #DEBUG
    # print(tuples)
    # range of the values
    li = max(a) - min(a) + 1
    lj = max(b) - min(b) + 1
    lk = max(c) - min(c) + 1
    # initialize the heatmap
    l = np.zeros((li * lj, lk), dtype=np.int)
    # prepare the labels
    ylab = []
    for v1 in range(min(a), max(a) + 1):
        for v2 in range(min(b), max(b) + 1):
            ylab.append("[%s.%s]" % (v1, v2))
    xlab = [str(x) for x in range(min(c), max(c) + 1)]
    # update/filling of the heatmap
    for elt in tuples:
        # x and y possibly interchanged but you get the idea here
        x_indx = (elt[0] - min(a) ) * lj + elt[1] - min(b)
        y_indx = elt[2] - min(c)
        l[x_indx][y_indx] += 1
    # 
    # actual plotting
    # override figure size to fit the data better
    w = max(UNIT_FIG_WIDTH, UNIT_FIG_WIDTH * (lk / 22))
    h = max(UNIT_FIG_HEIGHT, UNIT_FIG_HEIGHT * li * lj / 27)
    dims = (w, h) 
    fig.set_size_inches(dims)
    ax = fig.add_subplot("111")
    nbcol = np.max(l) - np.min(l) + 1
    colmap = cmap_discretize(plt.cm.binary, nbcol)
    # create the plot
    handle = ax.pcolorfast(l, cmap=colmap)
    # fit the color bar to the plot
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="5%", pad=0.15)
    mappable = plt.cm.ScalarMappable(cmap = colmap)
    mappable.set_array([])
    mappable.set_clim(-0.5, nbcol + 0.5)
    cb = fig.colorbar(mappable, cax=cax)
    # display a maximum of 10 ticks. Awful fiddling to avoid an of-by-one error
    if nbcol > 11:
        ticksa = list(np.linspace(0, nbcol, nbcol))
        indxs = list(np.arange(0, nbcol, int(math.ceil(nbcol/10))))
        ticks = [ticksa[x] for x in indxs]
        # add largest value if needed
        if ticksa[-1] not in ticks:
            ticks.append(ticksa[-1])
        cb.set_ticks(ticks)
        ticksla = list(np.arange(np.min(l), np.max(l) + 1, 1))
        ticksl = [ticksla[x] for x in indxs]
        # add largest value if needed
        if ticksla[-1] not in ticksl:
            ticksl.append(ticksla[-1])
        cb.set_ticklabels(ticksl)
    else:
        cb.set_ticks(np.linspace(0, nbcol, nbcol))
        cb.set_ticklabels(range(np.min(l), np.max(l) + 1, 1))
    cb.set_label("Number of occurences")
    ax.set_xticks(np.arange(l.shape[1]) + 0.5, minor=False)
    ax.set_yticks(np.arange(l.shape[0]) + 0.5, minor=False)
    ax.set_xticklabels(xlab, rotation="horizontal")
    ax.set_yticklabels(ylab)
    ax.set_ylabel("Lengths in amino acid: [CDR1.CDR2]")
    ax.set_xlabel("Length in amino acid of CDR3")
    ax.set_title("Counts of the various combinations \nof CDR1/CDR2 against CDR3 for %s" % chain_str)
    ax.invert_yaxis()
        
def safediv(x, y):
    if y == 0:
        return 0
    return x / y


# Gathering data
#i################################################################################
col = igag.Igag_data_collector()#rsp="IMGT-1A3L")
col.fill_dataset()
if (len(col.dataset.entries) == 0):
    sys.exit("No files found")

# infos about the data
meta = {}

# for the scatterplot of H area vs L area by species and Ag type
h_area = {}
l_area = {}
# outliers for the H vs L area
outliers_l_gt_h = []
outliers_h_gt_l = []

# distribution of Ag sizes by type
ag_size_distrib = {}

# boxplot of area for all labels by species
area_bxp = {}
labels = []

# H/LCDR1 vs H/LCDR2 vs H/LCDR3 length by species
hcdr1_size = {}
hcdr2_size = {}
hcdr3_size = {}
#
lcdr1_size = {}
lcdr2_size = {}
lcdr3_size = {}

# H/LCDR1 vs H/LCDR2 vs H/LCDR3 area by species and ligand type
hcdr1_area = {}
hcdr2_area = {}
hcdr3_area = {}
lcdr1_area = {}
lcdr2_area = {}
lcdr3_area = {}

# outliers for the CDR1+2 vs CDR3 area
outliers_h_12_gt_3 = []
outliers_h_3_gt_12 = []
outliers_l_12_gt_3 = []
outliers_l_3_gt_12 = []

# correlation area vs atom number
total_area = []
total_atom_nb = []

# side chain proportions
sidechain_props = {}

# outliers for sidechain props
sp_outliers_bb = [] # many backbone contacts

# ligand names cout and overlap between Mouse and Human
lname_count = {}

# for the correlation between CDR length and BSA
all_cdr_bsa = []
all_cdr_len = []

# hirerachical labels
labels = []

print("Number of complexes: %s" % len(col.dataset.entries))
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
    h_area[key].append(entry.hierarchical_data_area["H"])
    l_area[key].append(entry.hierarchical_data_area["L"])
    if l_area[key][-1] > 1.5 * h_area[key][-1]:
        outliers_l_gt_h.append(entry.pdb_id)
    elif h_area[key][-1] > 10 * l_area[key][-1]:
        outliers_h_gt_l.append(entry.pdb_id)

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

    # H/LCDR{1,2,3} vs each other. lengths
    key = entry.categories["species"]
    # only one check because they are updated together
    if key not in hcdr1_size:
        hcdr1_size[key] = []
        hcdr2_size[key] = []
        hcdr3_size[key] = []
        lcdr1_size[key] = []
        lcdr2_size[key] = []
        lcdr3_size[key] = []
    hcdr1_size[key].append(entry.global_data["hcdr1_length"])
    hcdr2_size[key].append(entry.global_data["hcdr2_length"])
    hcdr3_size[key].append(entry.global_data["hcdr3_length"])
    lcdr1_size[key].append(entry.global_data["lcdr1_length"])
    lcdr2_size[key].append(entry.global_data["lcdr2_length"])
    lcdr3_size[key].append(entry.global_data["lcdr3_length"])

    # H/LCDR{1,2,3} vs each other. areas
    key = (entry.categories["species"], entry.categories["ag_type"])
    # only one check because they are updated together
    if key not in hcdr1_area:
        hcdr1_area[key] = []
        hcdr2_area[key] = []
        hcdr3_area[key] = []
        lcdr1_area[key] = []
        lcdr2_area[key] = []
        lcdr3_area[key] = []
    hcdr1_area[key].append(entry.hierarchical_data_area["H_CDR1"])
    hcdr2_area[key].append(entry.hierarchical_data_area["H_CDR2"])
    hcdr3_area[key].append(entry.hierarchical_data_area["H_CDR3"])
    lcdr1_area[key].append(entry.hierarchical_data_area["L_CDR1"])
    lcdr2_area[key].append(entry.hierarchical_data_area["L_CDR2"])
    lcdr3_area[key].append(entry.hierarchical_data_area["L_CDR3"])
    
    if hcdr1_area[key][-1] + hcdr2_area[key][-1] > 4 * hcdr3_area[key][-1]:
        outliers_h_12_gt_3.append(entry.pdb_id)
    elif hcdr3_area[key][-1] >  4 * hcdr1_area[key][-1] + hcdr2_area[key][-1]:
        outliers_h_3_gt_12.append(entry.pdb_id)
    if lcdr1_area[key][-1] + lcdr2_area[key][-1] > 4 * lcdr3_area[key][-1]:
        outliers_l_12_gt_3.append(entry.pdb_id)
    elif lcdr3_area[key][-1] > 4 * lcdr1_area[key][-1] + lcdr2_area[key][-1]:
        outliers_l_3_gt_12.append(entry.pdb_id)    

    # area vs atom number correlation
    total_area.append(entry.hierarchical_data_area["IG"])
    total_atom_nb.append(entry.hierarchical_data_atom_nb["IG"])

    # side chain props
    key = (entry.categories["species"], entry.categories["ag_type"])
    if key not in sidechain_props:
        sidechain_props[key] = []
    sidechain_props[key].append(entry.global_data["sidechain_proportion"])

    if sidechain_props[key][-1] < 0.5:
        sp_outliers_bb.append(entry.pdb_id)

    # ligand names cout and overlap between Mouse and Human
    key1 = entry.categories["ag_type"]
    key2 = entry.categories["species"]
    if key1 not in lname_count:
        lname_count[key1] = {}
    if key2 not in  lname_count[key1]:
        lname_count[key1][key2] = set()
    lname_count[key1][key2].add(entry.global_data["ag_names"])

    # correlation between cdr length and BSA (beware of the ordering)
    all_cdr_bsa.append(entry.hierarchical_data_area["H_CDR1"])
    all_cdr_bsa.append(entry.hierarchical_data_area["H_CDR2"])
    all_cdr_bsa.append(entry.hierarchical_data_area["H_CDR3"])
    all_cdr_bsa.append(entry.hierarchical_data_area["L_CDR1"])
    all_cdr_bsa.append(entry.hierarchical_data_area["L_CDR2"])
    all_cdr_bsa.append(entry.hierarchical_data_area["L_CDR3"])
    #
    all_cdr_len.append(entry.global_data["hcdr1_length"])
    all_cdr_len.append(entry.global_data["hcdr2_length"])
    all_cdr_len.append(entry.global_data["hcdr3_length"])
    all_cdr_len.append(entry.global_data["lcdr1_length"])
    all_cdr_len.append(entry.global_data["lcdr2_length"])
    all_cdr_len.append(entry.global_data["lcdr3_length"])

    if not labels:
        labels = entry.hierarchical_labels


# output
#i################################################################################
# total number of complexes
print("Total number of complexes included")
print(len(col.dataset.entries))

# meta data
meta_spec = {}
meta_type = {}
print "Species / ligand types count: "
for key in meta:
    print "    %s: %s" % (key, meta[key])
    if not key[0] in meta_spec:
        meta_spec[key[0]] = 0
    meta_spec[key[0]] += meta[key]
    if not key[1] in meta_type:
        meta_type[key[1]] = 0
    meta_type[key[1]] += meta[key]
print("By species")
for key in meta_spec:
    print("    %s: %s" % (key, meta_spec[key]))
print("By ligand")
for key in meta_type:
    print("    %s: %s" % (key, meta_type[key]))


# H vs L scatterplots
# the plots are grouped for each possible value of every element of the key
figs = {}
lgd = {}
dims = get_figure_dimensions_from_data_with_composed_keys(h_area)
# one figure for each value of each element of the key
for key in h_area: # or l_area, same stuff
    for i in range(len(key)):
        if key[i] not in figs:
            figs[key[i]] = plt.figure(figsize=(dims[key[i]][0]*MUL_FIG_WIDTH, dims[key[i]][1]*MUL_FIG_HEIGHT))
        ax = prepare_scatterplot(h_area[key], l_area[key],
                                 "Species: %s, Ag type: %s (%s structures)" % \
                                 (key[0], key[1], len(l_area[key])),
                                 "BSA of VH", "BSA of VL", 
                                 figs[key[i]], dims[key[i]][0], dims[key[i]][1],
                                 len(figs[key[i]].axes) + 1) # number of graphs already in the figure
        top = min(max(h_area[key]), max(l_area[key]))
        ax.plot((0, top), (0, top), alpha=0.6, label="x = y")
        lgd = ax.legend(loc='best', fancybox=True)
        lgd.get_frame().set_alpha(0.3)
    #ax.legend(bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0, numpoints=1)
for f in figs:
    figs[f].tight_layout()
    figs[f].savefig("%s__area_h_vs_l_scatterplot.pdf" % f, type="pdf")

"""
# pale1
for key in h_area: # or l_area, same stuff
    # individual figures
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = prepare_scatterplot(h_area[key], l_area[key],
                             "Species: %s, Ag type: %s (%s structures)" % \
                             (key[0], key[1], len(l_area[key])),
                        "BSA of VH", "BSA of VL", fig)
    # add x = y line
    top = min(max(h_area[key]), max(l_area[key]))
    ax.plot((0, top), (0, top), alpha=0.6, label = "x = y")
    lgd = ax.legend(loc='best', fancybox=True)
    lgd.get_frame().set_alpha(0.3)
    fig.tight_layout()
    fig.savefig("%s_%s__area_h_vs_l_scatterplot.pdf" % key,
                type="pdf")
# pale2
"""

# Ag size
dim = get_figure_dimensions_from_data_with_single_keys(ag_size_distrib)
fig = plt.figure(figsize=(dim[0]*MUL_FIG_WIDTH, dim[1]*MUL_FIG_HEIGHT))
# hack to order as we wish
keys = ["Chemical", "Peptide", "Protein"]
for key in ag_size_distrib:
    if key not in keys:
        keys.append(key)
for key in keys:
# for key in ag_size_distrib:
    if key in ag_size_distrib:
        prepare_hist(ag_size_distrib[key], "Ag size distribution for %s (%s structures)" % \
                     (key, len(ag_size_distrib[key])), 
                     "Number of atoms", fig, dim[0], dim[1], len(fig.axes) + 1)
fig.tight_layout()
fig.savefig("all__ag_size_hist.pdf", type="pdf")

"""
# pale1
# individual figures
for key in ag_size_distrib:
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    prepare_hist(ag_size_distrib[key], "Ag size distribution for %s (%s structures)" % \
                 (key, len(ag_size_distrib[key])), 
                 "Number of amino-acid", fig)
    fig.tight_layout()
    fig.savefig("%s__ag_size_hist.pdf" % key, type="pdf")

# pale2
"""

# Boxplots for all labels by species
# the plots are grouped for each possible value of every element of the key
figs = {}
dims = get_figure_dimensions_from_data_with_composed_keys(area_bxp)
# one figure for each value of each element of the key
for key in area_bxp:
    for i in range(len(key)):
        if key[i] not in figs:
            figs[key[i]] = plt.figure(figsize=(dims[key[i]][0]*MUL_FIG_WIDTH, dims[key[i]][1]*MUL_FIG_HEIGHT))
        prepare_label_boxplots(area_bxp[key], labels,  
                         "Area by label. Species: %s, \nAg type: %s (%s structures)" % \
                         (key[0], key[1], len(area_bxp[key][0])), figs[key[i]], dims[key[i]][0], dims[key[i]][1],
                         len(figs[key[i]].axes) + 1) # number of graphs already in the figure
for f in figs:
    figs[f].tight_layout()
    figs[f].savefig("%s__area_by_label_boxplot.pdf" % f, type="pdf")

"""
# pale1

# individual figures + extra stats
for key in area_bxp:
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    prepare_label_boxplots(area_bxp[key], labels, "Area by label. Species: %s, \nAg type: %s (%s structures)" % \
                     (key[0], key[1], len(area_bxp[key][0])), fig)
    fig.tight_layout()
    fig.savefig("%s_%s__area_by_label_boxplot.pdf" % key, type="pdf")
    # written stats
    print ("%s %s (%s structures) " % (key[0], key[1],  len(area_bxp[key][0])))
    print get_stats_summary()
    for i in range(len(area_bxp[key])):
        print ("%s: %s" % (labels[i], get_stats_summary(area_bxp[key][i])))
    print("")

# pale2
"""

# HCDR
# heatmap for the combinations [hcdr1.hcd2] vs hcdr3
for key in hcdr1_size: # or other cdrs same stuff
    fig = plt.figure()
    make_heatmap_counts(hcdr1_size[key], hcdr2_size[key], hcdr3_size[key], fig, "VH")
    fig.tight_layout()
    fig.savefig("%s__hcdr1_vs_hcdr2_vs_hcdr3_size_heatmap.pdf" % key,
                type="pdf")

# LCDR
# heatmap for the combinations [lcdr1.lcdr2] vs lcdr3
for key in lcdr1_size: # or other cdrs same stuff
    fig = plt.figure()
    make_heatmap_counts(lcdr1_size[key], lcdr2_size[key], lcdr3_size[key], fig, "VL")
    fig.tight_layout()
    fig.savefig("%s__lcdr1_vs_lcdr2_vs_lcdr3_size_heatmap.pdf" % key,
                type="pdf")


# H/LCDR{1,2,3} vs each other. area
# HCDR
# combined figures
axs = [None] * 5
top = [0, 0, 0, 0, 0]
for key in hcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(3*MUL_FIG_WIDTH, 2*MUL_FIG_HEIGHT))
    axs[0] = prepare_scatterplot(hcdr1_area[key], hcdr2_area[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_area[key])),
                        "HCDR1 area in Angstrom^2", "HCDR2 area in Angstrom^2", 
                        fig, 3, 2, 1)
    axs[1] = prepare_scatterplot(hcdr1_area[key], hcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_area[key])),
                        "HCDR1 area in Angstrom^2", "HCDR3 area in Angstrom^2", 
                        fig, 3, 2, 2)
    axs[2] = prepare_scatterplot(hcdr2_area[key], hcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(hcdr2_area[key])),
                        "HCDR2 area in Angstrom^2", "HCDR3 area in Angstrom^2", 
                        fig, 3, 2, 3)
    axs[3] = prepare_3D_scatterplot(hcdr1_area[key], hcdr2_area[key], hcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_area[key])),
                        "HCDR1 area in Angstrom^2", "HCDR2 area in Angstrom^2", "HCDR3 area in Angstrom^2", 
                        fig, 3, 2, 4)
    hcdr12 = map(add, hcdr1_area[key], hcdr2_area[key])
    axs[4] = prepare_scatterplot(hcdr12, hcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_area[key])),
                        "HCDR1 + HCDR2 areas in Aa", "HCDR3 area in Angstrom^2", 
                        fig, 3, 2, 5)
    top[0] = min(max(hcdr1_area[key]), max(hcdr2_area[key]))
    top[1] = min(max(hcdr1_area[key]), max(hcdr3_area[key]))
    top[2] = min(max(hcdr2_area[key]), max(hcdr3_area[key]))
    top[4] = min(max(hcdr12), max(hcdr3_area[key]))
    for i in (0,1,2,4):
        axs[i].plot((0, top[i]), (0, top[i]), alpha=0.6, label="x = y")
    axs[4].legend(bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0, numpoints=1)
    fig.tight_layout()
    fig.savefig("%s_%s__hcdr1_vs_hcdr2_vs_hcdr3_area_scatterplot.pdf" % key,
                type="pdf")
"""
# pale1
# individual figures
for key in hcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = prepare_scatterplot(hcdr1_area[key], hcdr2_area[key],
                        "Species: %s, Ag type: %s (%s structures)" % \
                        (key[0], key[1], len(hcdr1_area[key])),
                        "HCDR1 area in Angstrom^2", "HCDR2 area in Angstrom^2", 
                        fig)
    top = min(max(hcdr1_area[key]), max(hcdr2_area[key]))
    ax.plot((0, top), (0, top), alpha=0.6, label = "x = y")
    lgd = ax.legend(loc='best', fancybox=True)
    lgd.get_frame().set_alpha(0.3)
    fig.tight_layout()
    fig.savefig("%s_%s__hcdr1_vs_hcdr2_area_scatterplot.pdf" % key,
                type="pdf")

for key in hcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = prepare_scatterplot(hcdr1_area[key], hcdr3_area[key],
                        "Species: %s, Ag type: %s (%s structures)" % \
                        (key[0], key[1], len(hcdr1_area[key])),
                        "HCDR1 area in Angstrom^2", "HCDR3 area in Angstrom^2", 
                        fig)
    top = min(max(hcdr1_area[key]), max(hcdr3_area[key]))
    ax.plot((0, top), (0, top), alpha=0.6, label = "x = y")
    lgd = ax.legend(loc='best', fancybox=True)
    lgd.get_frame().set_alpha(0.3)    
    fig.tight_layout()
    fig.savefig("%s_%s__hcdr1_vs_hcdr3_area_scatterplot.pdf" % key,
                type="pdf")

for key in hcdr2_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = prepare_scatterplot(hcdr2_area[key], hcdr3_area[key],
                        "Species: %s, Ag type: %s (%s structures)" % \
                        (key[0], key[1], len(hcdr2_area[key])),
                        "HCDR2 area in Angstrom^2", "HCDR3 area in Angstrom^2", 
                        fig)
    top = min(max(hcdr2_area[key]), max(hcdr3_area[key]))
    ax.plot((0, top), (0, top), alpha=0.6, label = "x = y")
    lgd = ax.legend(loc='best', fancybox=True)
    lgd.get_frame().set_alpha(0.3)
    fig.tight_layout()
    fig.savefig("%s_%s__hcdr2_vs_hcdr3_area_scatterplot.pdf" % key,
                type="pdf")

# HCDR 3D
for key in hcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = prepare_3D_scatterplot(hcdr1_area[key], hcdr2_area[key], hcdr3_area[key],
                        "Species: %s, Ag type: %s (%s structures)" % \
                        (key[0], key[1], len(hcdr1_area[key])),
                        "HCDR1 area in Angstrom^2", "HCDR2 area in Angstrom^2", "HCDR3 area in Angstrom^2", 
                        fig)
    fig.savefig("%s_%s__hcdr1_vs_hcdr2_vs_hcdr3_area_3Dscatterplot.pdf" % key,
                type="pdf")

# HCDR1 + HCDR2 vs HCDR3
for key in hcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    hcdr12 = map(add, hcdr1_area[key], hcdr2_area[key])
    ax = prepare_scatterplot(hcdr12, hcdr3_area[key],
                        "Species: %s, Ag type: %s (%s structures)" % \
                        (key[0], key[1], len(hcdr1_area[key])),
                        "HCDR1 + HCDR2 areas in Aa", "HCDR3 area in Angstrom^2", 
                        fig)
    top = min(max(hcdr12), max(hcdr3_area[key]))
    ax.plot((0, top), (0, top), alpha=0.6, label="x = y")
    lgd = ax.legend(loc='best', fancybox=True)
    lgd.get_frame().set_alpha(0.3)
    fig.tight_layout()
    fig.savefig("%s_%s__hcdr1+hcdr2_vs_hcdr3_area_scatterplot.pdf" % key,
                type="pdf")
# pale2
"""

# LCDR
# combined figures
axs = [None] * 5
top = [0, 0, 0, 0, 0]
for key in lcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(3*MUL_FIG_WIDTH, 2*MUL_FIG_HEIGHT))
    axs[0] = prepare_scatterplot(lcdr1_area[key], lcdr2_area[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_area[key])),
                        "LCDR1 area in Angstrom^2", "LCDR2 area in Angstrom^2", 
                        fig, 3, 2, 1)
    axs[1] = prepare_scatterplot(lcdr1_area[key], lcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_area[key])),
                        "LCDR1 area in Angstrom^2", "LCDR3 area in Angstrom^2", 
                        fig, 3, 2, 2)
    axs[2] = prepare_scatterplot(lcdr2_area[key], lcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(lcdr2_area[key])),
                        "LCDR2 area in Angstrom^2", "LCDR3 area in Angstrom^2", 
                        fig, 3, 2, 3)
    axs[3] = prepare_3D_scatterplot(lcdr1_area[key], lcdr2_area[key], lcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_area[key])),
                        "LCDR1 area in Angstrom^2", "LCDR2 area in Angstrom^2", "LCDR3 area in Angstrom^2", 
                        fig, 3, 2, 4)
    lcdr12 = map(add, lcdr1_area[key], lcdr2_area[key])
    axs[4] = prepare_scatterplot(lcdr12, lcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_area[key])),
                        "LCDR1 + LCDR2 areas in Aa", "LCDR3 area in Angstrom^2", 
                        fig, 3, 2, 5)
    top[0] = min(max(lcdr1_area[key]), max(lcdr2_area[key]))
    top[1] = min(max(lcdr1_area[key]), max(lcdr3_area[key]))
    top[2] = min(max(lcdr2_area[key]), max(lcdr3_area[key]))
    top[4] = min(max(lcdr12), max(lcdr3_area[key]))
    for i in (0,1,2,4):
        axs[i].plot((0, top[i]), (0, top[i]), alpha=0.6, label="x = y")
    axs[4].legend(bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0, numpoints=1)
    fig.tight_layout()
    fig.savefig("%s_%s__lcdr1_vs_lcdr2_vs_lcdr3_area_scatterplot.pdf" % key,
                type="pdf")

"""
# pale1
# individual figures
for key in lcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = prepare_scatterplot(lcdr1_area[key], lcdr2_area[key],
                        "Species: %s, Ag type: %s (%s structures)" % \
                        (key[0], key[1], len(lcdr1_area[key])),
                        "LCDR1 area in Angstrom^2", "LCDR2 area in Angstrom^2", 
                        fig)
    top = min(max(lcdr1_area[key]), max(lcdr2_area[key]))
    ax.plot((0, top), (0, top), alpha=0.6, label = "x = y")
    lgd = ax.legend(loc='best', fancybox=True)
    lgd.get_frame().set_alpha(0.3)
    fig.tight_layout()
    fig.savefig("%s_%s__lcdr1_vs_lcdr2_area_scatterplot.pdf" % key,
                type="pdf")

for key in lcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = prepare_scatterplot(lcdr1_area[key], lcdr3_area[key],
                        "Species: %s, Ag type: %s (%s structures)" % \
                        (key[0], key[1], len(lcdr1_area[key])),
                        "LCDR1 area in Angstrom^2", "LCDR3 area in Angstrom^2", 
                        fig)
    top = min(max(lcdr1_area[key]), max(lcdr3_area[key]))
    ax.plot((0, top), (0, top), alpha=0.6, label = "x = y")
    lgd = ax.legend(loc='best', fancybox=True)
    lgd.get_frame().set_alpha(0.3)
    fig.tight_layout()
    fig.savefig("%s_%s__lcdr1_vs_lcdr3_area_scatterplot.pdf" % key,
                type="pdf")

for key in lcdr2_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = prepare_scatterplot(lcdr2_area[key], lcdr3_area[key],
                        "Species: %s, Ag type: %s (%s structures)" % \
                        (key[0], key[1], len(lcdr2_area[key])),
                        "LCDR2 area in Angstrom^2", "LCDR3 area in Angstrom^2", 
                        fig)
    top = min(max(lcdr2_area[key]), max(lcdr3_area[key]))
    ax.plot((0, top), (0, top), alpha=0.6, label = "x = y")
    lgd = ax.legend(loc='best', fancybox=True)
    lgd.get_frame().set_alpha(0.3)
    fig.tight_layout()
    fig.savefig("%s_%s__lcdr2_vs_lcdr3_area_scatterplot.pdf" % key,
                type="pdf")

# LCDR 3D
for key in lcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = prepare_3D_scatterplot(lcdr1_area[key], lcdr2_area[key], lcdr3_area[key],
                        "Species: %s, Ag type: %s (%s structures)" % \
                        (key[0], key[1], len(lcdr1_area[key])),
                        "LCDR1 area in Angstrom^2", "LCDR2 area in Angstrom^2", "LCDR3 area in Angstrom^2", 
                        fig)
    fig.savefig("%s_%s__lcdr1_vs_lcdr2_vs_lcdr3_area_3Dscatterplot.pdf" % key,
                type="pdf")

# LCDR1 + LCDR2 vs LCDR3
for key in lcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    lcdr12 = map(add, lcdr1_area[key], lcdr2_area[key] )
    ax = prepare_scatterplot(lcdr12, lcdr3_area[key],
                        "Species: %s, Ag type: %s (%s structures)" % \
                        (key[0], key[1], len(lcdr1_area[key])),
                        "LCDR1 + LCDR2 areas in Aa", "LCDR3 area in Angstrom^2", 
                        fig)
    top = min(max(lcdr12), max(lcdr3_area[key]))
    ax.plot((0, top), (0, top), alpha=0.6, label="x = y")
    lgd = ax.legend(loc='best', fancybox=True)
    lgd.get_frame().set_alpha(0.3)
    # ax.legend(bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0, numpoints=1)
    fig.tight_layout()
    fig.savefig("%s_%s__lcdr1+lcdr2_vs_lcdr3_area_scatterplot.pdf" % key,
                type="pdf")
# pale2
"""


# all plots in one figure
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

markers = {"Mouse":"o", "Human":"s", "Other":"^"}
colors = {"Protein":"r", "Peptide":"b", "Chemical":"g"}

# HCDR1 vs HCDR2 vs HCDR3 area
fig = plt.figure(figsize=(3*MUL_FIG_WIDTH, 2*MUL_FIG_HEIGHT))
axs = [None]*5
# used for the correlation coef
all_hcdr12 = []
all_hcdr3 = []
# used to draw the x = y line until the right limit
topx = [0, 0, 0, 0, 0]
topy = [0, 0, 0, 0, 0]
# to count the number of complexes for which
#  hcdr1 + hcdr2 > hcdr3 area-wise
hcdr12_gt_hcdr3 = 0
tot = 0
# If False, the label will be (<specie>, other), if True, _nolegend_ 
# hack to avoid duplicated itams in the legend
other_plotted = False
for key in hcdr1_area: # or other cdrs same stuff
    marker = markers[key[0]]
    try:
        color = colors[key[1]]
        plot_label = "%s + %s" % key
    except KeyError:
        color = "k"
        plot_label = "_nolegend_" if other_plotted else "%s + %s" % (key[0], "Other")
        other_plotted = True
    axs[0] = prepare_scatterplot(hcdr1_area[key], hcdr2_area[key],
                                 "VH", "CDR1 area in Angstrom^2", "CDR2 area in Angstrom^2", 
                                 fig, 3, 2, 1, axs[0], marker, color, plot_label)
    axs[1] = prepare_scatterplot(hcdr1_area[key], hcdr3_area[key],
                                 "VH", "CDR1 area in Angstrom^2", "CDR3 area in Angstrom^2", 
                                 fig, 3, 2, 2, axs[1], marker, color, plot_label)
    axs[2] = prepare_scatterplot(hcdr2_area[key], hcdr3_area[key],
                                 "VH", "CDR2 area in Angstrom^2", "CDR3 area in Angstrom^2", 
                        fig, 3, 2, 3, axs[2], marker, color, plot_label)
    axs[3] = prepare_3D_scatterplot(hcdr1_area[key], hcdr2_area[key], hcdr3_area[key],
                                    "VH", "CDR1 area in Angstrom^2", "CDR2 area in Angstrom^2", 
                                    "CDR3 area in Angstrom^2", 
                                    fig, 3, 2, 4, axs[3], marker, color, plot_label)
    hcdr12 = map(add, hcdr1_area[key], hcdr2_area[key])
    all_hcdr12.extend(hcdr12)
    all_hcdr3.extend(hcdr3_area[key])
    axs[4] = prepare_scatterplot(hcdr12, hcdr3_area[key],
                                 "VH", "CDR1 + CDR2 areas in Angstrom^2", "CDR3 area in Angstrom^2", 
                                 fig, 3, 2, 5, axs[4], marker, color, plot_label)
    for i in range(len(hcdr12)):
        if hcdr12[i] > hcdr3_area[key][i]:
            hcdr12_gt_hcdr3 += 1
        tot += 1
    topx[0] = max(topx[0], max(hcdr1_area[key]))
    topy[0] = max(topy[0], max(hcdr2_area[key]))
    topx[1] = max(topx[1], max(hcdr1_area[key]))
    topy[1] = max(topy[1], max(hcdr3_area[key]))
    topx[2] = max(topx[2], max(hcdr2_area[key]))
    topy[2] = max(topy[2], max(hcdr3_area[key]))
    topx[4] = max(topx[4], max(hcdr12))
    topy[4] = max(topy[4], max(hcdr3_area[key]))
for i in (0,1,2,4):
    top = min(topx[i], topy[i])
    axs[i].plot((0, top), (0, top), alpha=0.6, label="x = y")
axs[4].legend(bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0, numpoints=1)
fig.tight_layout()
fig.savefig("all__hcdr1_vs_hcdr2_vs_hcdr3_area_scatterplot.pdf",
            type="pdf")
print("Number of complexes for which HCDR1 + HCDR2 > HCDR3 area-wise: %d out of %d (%f%%)" % \
      (hcdr12_gt_hcdr3, tot, 100 * hcdr12_gt_hcdr3 / tot))
print("Outliers with HCDR1+2 > 4 * HCDR3: %s" % outliers_h_12_gt_3)
print("Outliers with HCDR3 > 4 * HCDR1+2: %s" % outliers_h_3_gt_12)


# LCDR1 vs LCDR2 vs LCDR3 area
fig = plt.figure(figsize=(3*MUL_FIG_WIDTH, 2*MUL_FIG_HEIGHT))
axs = [None] * 5
# used for the correlation coef
all_lcdr12 = []
all_lcdr3 = []
# used to draw the x = y line until the right limit
topx = [0, 0, 0, 0, 0]
topy = [0, 0, 0, 0, 0]
# to count the number of complexes for which
#  hcdr1 + hcdr2 > hcdr3 area-wise
lcdr12_gt_lcdr3 = 0
tot = 0
# If False, the label will be (<specie>, other), if True, _nolegend_ 
# hack to avoid duplicated itams in the legend
other_plotted = False
for key in lcdr1_area: # or other cdrs same stuff
    marker = markers[key[0]]
    try:
        color = colors[key[1]]
        plot_label = "%s + %s" % key
    except KeyError:
        color = "k"
        plot_label = "_nolegend_" if other_plotted else "%s + %s" % (key[0], "Other")
        other_plotted = True
    axs[0] = prepare_scatterplot(lcdr1_area[key], lcdr2_area[key],
                                 "VL", "CDR1 area in Angstrom^2", "CDR2 area in Angstrom^2", 
                                 fig, 3, 2, 1, axs[0], marker, color, plot_label)
    axs[1] = prepare_scatterplot(lcdr1_area[key], lcdr3_area[key],
                                 "VL", "CDR1 area in Angstrom^2", "CDR3 area in Angstrom^2", 
                                 fig, 3, 2, 2, axs[1], marker, color, plot_label)
    axs[2] = prepare_scatterplot(lcdr2_area[key], lcdr3_area[key],
                                 "VL", "CDR2 area in Angstrom^2", "CDR3 area in Angstrom^2", 
                        fig, 3, 2, 3, axs[2], marker, color, plot_label)
    axs[3] = prepare_3D_scatterplot(lcdr1_area[key], lcdr2_area[key], lcdr3_area[key],
                                    "VL", "CDR1 area in Angstrom^2", "CDR2 area in Angstrom^2", 
                                    "CDR3 area in Angstrom^2", 
                                    fig, 3, 2, 4, axs[3], marker, color, plot_label)
    lcdr12 = map(add, lcdr1_area[key], lcdr2_area[key])
    topx = max(topx, max(lcdr12))
    topy = max(topy, max(lcdr3_area[key]))
    all_lcdr12.extend(lcdr12)
    all_lcdr3.extend(lcdr3_area[key])
    axs[4] = prepare_scatterplot(lcdr12, lcdr3_area[key],
                                 "VL", "CDR1 + CDR2 areas in Angstrom^2", "CDR3 area in Angstrom^2", 
                                 fig, 3, 2, 5, axs[4], marker, color, plot_label)
    for i in range(len(lcdr12)):
        if lcdr12[i] > lcdr3_area[key][i]:
            lcdr12_gt_lcdr3 += 1
        tot += 1
    topx[0] = max(topx[0], max(lcdr1_area[key]))
    topy[0] = max(topy[0], max(lcdr2_area[key]))
    topx[1] = max(topx[1], max(lcdr1_area[key]))
    topy[1] = max(topy[1], max(lcdr3_area[key]))
    topx[2] = max(topx[2], max(lcdr2_area[key]))
    topy[2] = max(topy[2], max(lcdr3_area[key]))
    topx[4] = max(topx[4], max(lcdr12))
    topy[4] = max(topy[4], max(lcdr3_area[key]))
for i in (0,1,2,4):
    top = min(topx[i], topy[i])
    axs[i].plot((0, top), (0, top), alpha=0.6, label="x = y")
axs[4].legend(bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0, numpoints=1)
fig.tight_layout()
fig.savefig("all__lcdr1_vs_lcdr2_vs_lcdr3_area_scatterplot.pdf",
            type="pdf")
print("Number of complexes for which LCDR1 + LCDR2 > LCDR3 area-wise: %d out of %d (%f%%)" % \
      (lcdr12_gt_lcdr3, tot, 100 * lcdr12_gt_lcdr3 / tot))
print("Outliers with LCDR1+2 > 4 * LCDR3: %s" % outliers_l_12_gt_3)
print("Outliers with LCDR3 > 4 * LCDR1+2: %s" % outliers_l_3_gt_12)


# heatmap for the combinations [hcdr1.hcdr2] vs hcdr3
hcdr1_size_all = []
hcdr2_size_all = []
hcdr3_size_all = []
for key in hcdr1_size: # or other cdrs same stuff
    hcdr1_size_all.extend(hcdr1_size[key])
    hcdr2_size_all.extend(hcdr2_size[key])
    hcdr3_size_all.extend(hcdr3_size[key])
fig = plt.figure()
make_heatmap_counts(hcdr1_size_all, hcdr2_size_all, hcdr3_size_all, fig, "VH")
fig.tight_layout()
fig.savefig("all__hcdr1_vs_hcdr2_vs_hcdr3_size_heatmap.pdf",
                type="pdf")
fig.savefig("all__hcdr1_vs_hcdr2_vs_hcdr3_size_heatmap.png",
                type="png")

# heatmap for the combinations [lcdr1.lcdr2] vs lcdr3
lcdr1_size_all = []
lcdr2_size_all = []
lcdr3_size_all = []
for key in lcdr1_size: # or other cdrs same stuff
    lcdr1_size_all.extend(lcdr1_size[key])
    lcdr2_size_all.extend(lcdr2_size[key])
    lcdr3_size_all.extend(lcdr3_size[key])
fig = plt.figure()
make_heatmap_counts(lcdr1_size_all, lcdr2_size_all, lcdr3_size_all, fig, "VL")
fig.tight_layout()
fig.savefig("all__lcdr1_vs_lcdr2_vs_lcdr3_size_heatmap.pdf",
                type="pdf")
fig.savefig("all__lcdr1_vs_lcdr2_vs_lcdr3_size_heatmap.png",
                type="png")


# H vs L scatterplots
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = None
# number of complexes for which BSA(H) > BSA(L)
h_gt_l = 0
total_cpx = 0
# used to draw the x = y line until the right limit
topx = 0
topy = 0
# If False, the label will be (<specie>, other), if True, _nolegend_ 
# hack to avoid duplicated itams in the legend
other_plotted = False
for key in h_area: # or l_area, same stuff
    marker = markers[key[0]]
    try:
        color = colors[key[1]]
        plot_label = "%s + %s" % key
    # we don't consider this ligand type
    except KeyError:
        color = "k"
        plot_label = "_nolegend_" if other_plotted else "%s + %s" % (key[0], "Other")
        other_plotted = True
    topx = max(topx, max(h_area[key]))
    topy = max(topy, max(l_area[key]))
    h_gt_l += sum(map(lambda x,y: (1 if x > y else 0), h_area[key], l_area[key]))
    total_cpx += len(h_area[key])
    ax = prepare_scatterplot(h_area[key], l_area[key], "",                                 
                             "BSA of VH", "BSA of VL", 
                             fig, 1, 1, 1, ax, marker, color, plot_label)            
top = min(topx, topy)
ax.plot((0, top), (0, top), alpha=0.6, label="x = y")
box = ax.get_position()
ax.set_position([box.x0, box.y0, box.width * 0.9, box.height])
lgd = ax.legend(loc='best', fancybox=True,  numpoints=1, prop={'size':15})
lgd.get_frame().set_alpha(0.5)
fig.tight_layout()
fig.savefig("all__area_h_vs_l_scatterplot.pdf", type="pdf")#, 
#            bbox_extra_artists=(lgd,), bbox_inches='tight')
print("Number of complexes with H area strictly greater than L area: %d / %d (%f%%)" % (h_gt_l, total_cpx, 100 * h_gt_l / total_cpx))
print("Outliers with BSA(L) > 1.5 * BSA(H): %s" % outliers_l_gt_h)
print("Outliers with BSA(H) > 10 * BSA(L): %s" % outliers_h_gt_l)


# side chain proportions
bxp_lab = []
sc_data = []
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
# order by label's aphabetical order
# b[0]: original key, b[1]: as string, b[2]: value
b = []
for key in sidechain_props:
    b.append((key, ", ".join(key), sidechain_props[key]))
b.sort(key=lambda x: x[1])
for elt in b:
    if elt[0][1] not in ["Protein", "Peptide", "Chemical"]:
        continue
    bxp_lab.append(elt[1])
    sc_data.append(elt[2])
prepare_boxplots(sc_data, bxp_lab, "Relative number of side chain atoms at interface", fig)
fig.tight_layout()
fig.savefig("all__side_chain_proportion.pdf", type="pdf")
print("Outliers with less than 50%%  side-chain atoms at interface: %s" % sp_outliers_bb)

# correlation between CDR length and BSA
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
prepare_scatterplot(all_cdr_bsa, all_cdr_len, "CDR lengths versus BSA", "BSA in Angstrom^2", "Length in residues", fig, col=color)
fig.tight_layout()
fig.savefig("all__cdr_length_vs_bsa.pdf", type="pdf")
print("Correlation coefficients for CDR length vs BSA:")
print("    Pearson: " + str(stat.pearsonr(all_cdr_bsa, all_cdr_len)))
print("    Spearman: " + str(stat.spearmanr(all_cdr_bsa, all_cdr_len)))



# Tables and other stats
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

# table of relative and absolute contributions of hierarchical labels
print("Contribution of labels by species / ligand type")
col_nb = len(area_bxp)
col_spec = " c |"*col_nb
print("\\begin{tabular}{| %s}" % col_spec)
print("\\hline")
table = [[] for x in range(len(labels) + 1)]
table[0].append("")
for j in range(1, len(labels) + 1):
    table[j].append(labels[j - 1].replace("_", "\_"))
i = 1

spec_list = ["Human", "Mouse", "Other"]
ltype_list = ["Protein", "Peptide", "Chemical"]
for spec in spec_list:
    for ltype in ltype_list:
        key = (spec, ltype)
        if not key in area_bxp:
            continue
        table[0].append("%s - %s" % (spec, ltype))
        for j in range(1, len(labels) + 1):
            median = np.median(area_bxp[key][j - 1])
            relative = map(safediv, area_bxp[key][j - 1], area_bxp[key][0])
            percent = np.median(map(lambda x: 100*x, relative))
            table[j].append(str(round(median, RND_CONST)) + " (" + \
                            str(round(percent, RND_PRCT_CONST)) + "\\%)" )
for row in table:
    line = []
    for cell in row:
        line.append(cell)
    print(" & ".join(line) + " \\\\")
print("\\hline")
print("\\end{tabular}")

# correlation of area vs atom number
print("Pearson coefficient for interface area vs atom number: %s (p = %s)" % stat.pearsonr(total_area, total_atom_nb))

# Common ligand names between Mouse and Human
for key in lname_count:
    print(key)
    try:
        names = lname_count[key]["Mouse"] & lname_count[key]["Human"]
        print("Human and Mouse common ligands:")
        for elt in (names):
            print("    " + elt)
        names = lname_count[key]["Mouse"] - lname_count[key]["Human"]
        print("Mouse only:")
        for elt in (names):
            print("    " + elt)
        names = lname_count[key]["Human"] - lname_count[key]["Mouse"]
        print("Human only:")
        for elt in (names):
            print("    " + elt)
        print("")
    except KeyError:
        print("")

sys.exit()

"""
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

# For Alix
# data for 2 sample test between the histograms of type data 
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
    
# Unused    
#i################################################################################

# HCDR{1,2,3} vs each other. length
# combined figures
for key in hcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(3*10, 2*8))
    prepare_scatterplot(hcdr1_size[key], hcdr2_size[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_size[key])),
                        "HCDR1 size in Aa", "HCDR2 size in Aa", 
                        fig, 3, 2, 1)
    prepare_scatterplot(hcdr1_size[key], hcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_size[key])),
                        "HCDR1 size in Aa", "HCDR3 size in Aa", 
                        fig, 3, 2, 2)
    prepare_scatterplot(hcdr2_size[key], hcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(hcdr2_size[key])),
                        "HCDR2 size in Aa", "HCDR3 size in Aa", 
                        fig, 3, 2, 3)
    ax = prepare_3D_scatterplot(hcdr1_size[key], hcdr2_size[key], hcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_size[key])),
                        "HCDR1 size in Aa", "HCDR2 size in Aa", "HCDR3 size in Aa", 
                        fig, 3, 2, 4)
    bro = make_brochette_coordinates(hcdr1_size[key], hcdr2_size[key], hcdr3_size[key])
    for elt in bro:
        ax.plot(elt[0], elt[1], elt[2], color="black", alpha=0.5)
    #
    hcdr12 = map(add, hcdr1_size[key], hcdr2_size[key] )
    ax = prepare_scatterplot(hcdr12, hcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_size[key])),
                        "HCDR1 + HCDR2 sizes in Aa", "HCDR3 size in Aa", 
                        fig, 3, 2, 5)
    fig.tight_layout()
    fig.savefig("%s__hcdr1_vs_hcdr2_vs_hcdr3_size_scatterplot.pdf" % key,
                type="pdf")


### individual figures
for key in hcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(hcdr1_size[key], hcdr2_size[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_size[key])),
                        "HCDR1 size in Aa", "HCDR2 size in Aa", 
                        fig)
    fig.savefig("%s__hcdr1_vs_hcdr2_size_scatterplot.pdf" % key,
                type="pdf")

for key in hcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(hcdr1_size[key], hcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_size[key])),
                        "HCDR1 size in Aa", "HCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__hcdr1_vs_hcdr3_size_scatterplot.pdf" % key,
                type="pdf")

for key in hcdr2_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(hcdr2_size[key], hcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(hcdr2_size[key])),
                        "HCDR2 size in Aa", "HCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__hcdr2_vs_hcdr3_size_scatterplot.pdf" % key,
                type="pdf")

# HCDR 3D
for key in hcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    ax = prepare_3D_scatterplot(hcdr1_size[key], hcdr2_size[key], hcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_size[key])),
                        "HCDR1 size in Aa", "HCDR2 size in Aa", "HCDR3 size in Aa", 
                        fig)
    bro = make_brochette_coordinates(hcdr1_size[key], hcdr2_size[key], hcdr3_size[key])
    for elt in bro:
        ax.plot(elt[0], elt[1], elt[2], color="black", alpha=0.5)
    #
    fig.savefig("%s__hcdr1_vs_hcdr2_vs_hcdr3_size_3Dscatterplot.pdf" % key,
                type="pdf")

# HCDR1 + HCDR2 vs HCDR3
for key in hcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    hcdr12 = map(add, hcdr1_size[key], hcdr2_size[key] )
    ax = prepare_scatterplot(hcdr12, hcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_size[key])),
                        "HCDR1 + HCDR2 sizes in Aa", "HCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__hcdr1+hcdr2_vs_hcdr3_size_scatterplot.pdf" % key,
                type="pdf")


# LCDR{1,2,3} vs each other. length
# combined figures
for key in lcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(3*10, 2*8))
    prepare_scatterplot(lcdr1_size[key], lcdr2_size[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_size[key])),
                        "LCDR1 size in Aa", "LCDR2 size in Aa", 
                        fig, 3, 2, 1)
    prepare_scatterplot(lcdr1_size[key], lcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_size[key])),
                        "LCDR1 size in Aa", "LCDR3 size in Aa", 
                        fig, 3, 2, 2)
    prepare_scatterplot(lcdr2_size[key], lcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(lcdr2_size[key])),
                        "LCDR2 size in Aa", "LCDR3 size in Aa", 
                        fig, 3, 2, 3)
    ax = prepare_3D_scatterplot(lcdr1_size[key], lcdr2_size[key], lcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_size[key])),
                        "LCDR1 size in Aa", "LCDR2 size in Aa", "LCDR3 size in Aa", 
                        fig, 3, 2, 4)
    bro = make_brochette_coordinates(lcdr1_size[key], lcdr2_size[key], lcdr3_size[key])
    for elt in bro:
        ax.plot(elt[0], elt[1], elt[2], color="black", alpha=0.5)
    #
    lcdr12 = map(add, lcdr1_size[key], lcdr2_size[key] )
    prepare_scatterplot(lcdr12, lcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_size[key])),
                        "LCDR1 + LCDR2 sizes in Aa", "LCDR3 size in Aa", 
                        fig, 3, 2, 5)
    fig.tight_layout()
    fig.savefig("%s__lcdr1_vs_lcdr2_vs_lcdr3_size_scatterplot.pdf" % key,
                type="pdf")

# individual figures
for key in lcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(lcdr1_size[key], lcdr2_size[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_size[key])),
                        "LCDR1 size in Aa", "LCDR2 size in Aa", 
                        fig)
    fig.savefig("%s__lcdr1_vs_lcdr2_size_scatterplot.pdf" % key,
                type="pdf")

for key in lcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(lcdr1_size[key], lcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_size[key])),
                        "LCDR1 size in Aa", "LCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__lcdr1_vs_lcdr3_size_scatterplot.pdf" % key,
                type="pdf")

for key in lcdr2_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(lcdr2_size[key], lcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(lcdr2_size[key])),
                        "LCDR2 size in Aa", "LCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__lcdr2_vs_lcdr3_size_scatterplot.pdf" % key,
                type="pdf")

# LCDR 3D
for key in lcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    ax = prepare_3D_scatterplot(lcdr1_size[key], lcdr2_size[key], lcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_size[key])),
                        "LCDR1 size in Aa", "LCDR2 size in Aa", "LCDR3 size in Aa", 
                        fig)
    bro = make_brochette_coordinates(lcdr1_size[key], lcdr2_size[key], lcdr3_size[key])
    for elt in bro:
        ax.plot(elt[0], elt[1], elt[2], color="black", alpha=0.5)
    #
    fig.savefig("%s__lcdr1_vs_lcdr2_vs_lcdr3_size_3Dscatterplot.pdf" % key,
                type="pdf")

# LCDR1 + LCDR2 vs LCDR3
for key in lcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    lcdr12 = map(add, lcdr1_size[key], lcdr2_size[key] )
    prepare_scatterplot(lcdr12, lcdr3_size[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_size[key])),
                        "LCDR1 + LCDR2 sizes in Aa", "LCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__lcdr1+lcdr2_vs_lcdr3_size_scatterplot.pdf" % key,
                type="pdf")

# all plots in one figure
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
# HCDR1 vs HCDR2 vs HCDR3 length
fig = plt.figure(figsize=(3*10, 2*8))
axs = [None]*5
for key in hcdr1_size:
    min_hcdr3 = min(hcdr3_size[key])
    max_hcdr3 = max(hcdr3_size[key])
hcdr3_lims = (min_hcdr3, max_hcdr3)
for key in hcdr1_size: # or other cdrs same stuff
    try:
        marker = markers[key]
        color = "r"
    except KeyError:
        continue
    plot_label = "%s" % key
    axs[0] = prepare_scatterplot(hcdr1_size[key], hcdr2_size[key],
                                 "", "HCDR1 size in Aa", "HCDR2 size in Aa", 
                                 fig, 3, 2, 1, axs[0], marker, color, plot_label)
    axs[1] = prepare_scatterplot(hcdr1_size[key], hcdr3_size[key],
                                 "", "HCDR1 size in Aa", "HCDR3 size in Aa", 
                                 fig, 3, 2, 2, axs[1], marker, color, plot_label)
    axs[2] = prepare_scatterplot(hcdr2_size[key], hcdr3_size[key],
                                 "", "HCDR2 size in Aa", "HCDR3 size in Aa", 
                        fig, 3, 2, 3, axs[2], marker, color, plot_label)
    axs[3] = prepare_3D_scatterplot(hcdr1_size[key], hcdr2_size[key], hcdr3_size[key],
                                    "", "HCDR1 size in Aa", "HCDR2 size in Aa", 
                                    "HCDR3 size in Aa", 
                                    fig, 3, 2, 4, axs[3], marker, color, plot_label)
    bro = make_brochette_coordinates(hcdr1_size[key], hcdr2_size[key], hcdr3_lims)
    for elt in bro:
        axs[3].plot(elt[0], elt[1], elt[2], color="black", alpha=0.3)
    hcdr12 = map(add, hcdr1_size[key], hcdr2_size[key])
    axs[4] = prepare_scatterplot(hcdr12, hcdr3_size[key],
                                 "", "HCDR1 + HCDR2 sizes in Aa", "HCDR3 size in Aa", 
                                 fig, 3, 2, 5, axs[4], marker, color, plot_label)
axs[4].legend(bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0, numpoints=1)
fig.tight_layout()
fig.savefig("all__hcdr1_vs_hcdr2_vs_hcdr3_size_scatterplot.pdf",
            type="pdf")


# LCDR1 vs LCDR2 vs LCDR3 length
fig = plt.figure(figsize=(3*10, 2*8))
axs = [None]*5
# bounds for brochette stuff
for key in lcdr1_size:
    min_lcdr3 = min(lcdr3_size[key])
    max_lcdr3 = max(lcdr3_size[key])
lcdr3_lims = (min_lcdr3, max_lcdr3)
for key in lcdr1_size: # or other cdrs same stuff
    try:
        marker = markers[key]
        color = "r"
    except KeyError:
        continue
    plot_label = "%s" % key
    axs[0] = prepare_scatterplot(lcdr1_size[key], lcdr2_size[key],
                                 "", "LCDR1 size in Aa", "LCDR2 size in Aa", 
                                 fig, 3, 2, 1, axs[0], marker, color, plot_label)
    axs[1] = prepare_scatterplot(lcdr1_size[key], lcdr3_size[key],
                                 "", "LCDR1 size in Aa", "LCDR3 size in Aa", 
                                 fig, 3, 2, 2, axs[1], marker, color, plot_label)
    axs[2] = prepare_scatterplot(lcdr2_size[key], lcdr3_size[key],
                                 "", "LCDR2 size in Aa", "LCDR3 size in Aa", 
                        fig, 3, 2, 3, axs[2], marker, color, plot_label)
    axs[3] = prepare_3D_scatterplot(lcdr1_size[key], lcdr2_size[key], lcdr3_size[key],
                                    "", "LCDR1 size in Aa", "LCDR2 size in Aa", 
                                    "LCDR3 size in Aa", 
                                    fig, 3, 2, 4, axs[3], marker, color, plot_label)
    bro = make_brochette_coordinates(lcdr1_size[key], lcdr2_size[key], lcdr3_lims)
    for elt in bro:
        axs[3].plot(elt[0], elt[1], elt[2], color="black", alpha=0.3)
    lcdr12 = map(add, lcdr1_size[key], lcdr2_size[key] )
    axs[4] = prepare_scatterplot(lcdr12, lcdr3_size[key],
                                 "", "LCDR1 + LCDR2 sizes in Aa", "LCDR3 size in Aa", 
                                 fig, 3, 2, 5, axs[4], marker, color, plot_label)
axs[4].legend(bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0, numpoints=1)
fig.tight_layout()
fig.savefig("all__lcdr1_vs_lcdr2_vs_lcdr3_size_scatterplot.pdf",
            type="pdf")
"""
