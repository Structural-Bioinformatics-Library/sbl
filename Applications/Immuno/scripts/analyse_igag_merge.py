#! /usr/bin/python

from __future__ import division
import sys
import time
import math

from operator import mul, add, div

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import scipy.stats as stat

import igag_analysis as igag
import plot_utils as plots
import analysis_utils as utils

RND_CONST = 1
RND_PRCT_CONST = 1

"""
mpl.rcParams["axes.labelsize"] = 20
mpl.rcParams["xtick.labelsize"] = "large"
"""
font = {'size': 20}
mpl.rc('font', **font)

# size for figures with one plot
UNIT_FIG_WIDTH = 11
UNIT_FIG_HEIGHT = 9
# base proportions for figures with multiple plots
MUL_FIG_WIDTH = 9
MUL_FIG_HEIGHT = 7


# Gathering data
#i################################################################################

# Filling the dataset
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

col = igag.Igag_data_collector(iaairfn = "sbl-intervor-IGAgW-fine-grained-atomic_atoms_at_interface_ratio.xml", rsp="IMGT-1A")#, aid=True)
col.fill_dataset()
if (len(col.dataset.entries) == 0):
    sys.exit("No files (or complete files) found")
print("Number of complexes: %s" % len(col.dataset.entries))

# data containers
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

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

# hierarchical labels in the plots
hierarchical_labels = []

# restrict to the ligand types that were mostly found
allowed_ligands = ("Protein", "Peptide", "Chemical")

# shelling order per atom
atoms_shelling = []
# packing properties per atom
atoms_packing = []

# one vector containing the packing information for each shelling
# order
atoms_shelling_vs_packing_boxplot = []
# internal path length = sum_SO (SO * #atoms_with_that_SO)
ipl =  []

# number of atoms with a given label and a given sheling order
shelling_order_by_cdr_at_interface = {}

# frontiers between cdrs
frontiers_lengths_at_interface = {}
frontiers_lengths = {}

# proportion of atoms at interface
atoms_at_interface_ratio = {}

# number of connected conmponents
nb_cc = {}

isotypes = []
vh_family = []
vl_family = []

# global statistics
area_IG = []
atoms_IG = []
area_Ag = []
atoms_Ag = []
curvature_Ag = []
curvature_IG = []
ag_size = []

# colors for plotting
colors = []

# check if nan or inf values were found
inf_or_nan = set()

# filling the containers
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

for entry in col.dataset.entries:
    # meta data
    key = (entry.categories["species"], entry.categories["ag_type"])
    if key not in meta:
        meta[key] = 0
    meta[key] += 1        

    # H vs L area indexed by species, ag type, and lambda/kappa
    # key = (entry.categories["species"], entry.categories["ag_type"])
    key = (entry.categories["species"], entry.categories["ag_type"], 
           utils.get_kappa_lambda(entry.categories["vl_gene"]))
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

    # Ag size (number of atoms)
    key = entry.categories["ag_type"]
    if key not in ag_size_distrib:
        ag_size_distrib[key] = []
    ag_size_distrib[key].append(entry.global_data["ag_size"])
    

    # boxplot of BSA for all labels by species, ligand type and and
    # lambda/kappa
    key = (entry.categories["species"], entry.categories["ag_type"], 
           utils.get_kappa_lambda(entry.categories["vl_gene"]))
    if key not in area_bxp:
        area_bxp[key] = []
        for i in range(len(entry.hierarchical_labels)):
            area_bxp[key].append([])
    i = 0
    for lab in entry.hierarchical_labels:
        area_bxp[key][i].append(entry.hierarchical_data_area[lab])
        i += 1

    # H/LCDR{1,2,3} vs each other. lengths
    # key = entry.categories["species"]
    key = (entry.categories["species"], entry.categories["ag_type"], 
           utils.get_kappa_lambda(entry.categories["vl_gene"]))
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
    # key = (entry.categories["species"], entry.categories["ag_type"])
    key = (entry.categories["species"], entry.categories["ag_type"], 
           utils.get_kappa_lambda(entry.categories["vl_gene"]))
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

    # BSA vs atom number correlation
    total_area.append(entry.hierarchical_data_area["IG"])
    total_atom_nb.append(entry.hierarchical_data_atom_nb["IG"])

    # side chain proportions (vs backbone)
    # key = (entry.categories["species"], entry.categories["ag_type"])
    key = (entry.categories["species"], entry.categories["ag_type"], 
           utils.get_kappa_lambda(entry.categories["vl_gene"]))
    if key not in sidechain_props:
        sidechain_props[key] = []
    sidechain_props[key].append(entry.global_data["sidechain_proportion"])

    if sidechain_props[key][-1] < 0.5:
        sp_outliers_bb.append(entry.pdb_id)

    # ligand names counts and overlap between Mouse and Human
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

    ###

    # lig_type = entry.categories["ag_type"]
    lig_type = (entry.categories["species"], entry.categories["ag_type"], 
                utils.get_kappa_lambda(entry.categories["vl_gene"]))
    # packing vs shelling order for individual atoms, all complexes
    cpx_ipl = 0
    for atom in entry.packing_shelling_by_atom:
        atoms_shelling.append(atom[0])
        atoms_packing.append(atom[1])
        cpx_ipl += atom[0]
        # offset because their is no shelling order 0
        shelling_to_indx = atom[0] - 1
        if shelling_to_indx >= 0:
            while shelling_to_indx >= len(atoms_shelling_vs_packing_boxplot):
                atoms_shelling_vs_packing_boxplot.append([])
            atoms_shelling_vs_packing_boxplot[shelling_to_indx].append(atom[1])
    # add ipl of the complex
    ipl.append(cpx_ipl)

    # shelling order distribution by CDR for atoms at interface
    # As a function of ligand type
    if not lig_type in shelling_order_by_cdr_at_interface:
        shelling_order_by_cdr_at_interface[lig_type] = {}
    for key in entry.cdr_shelling_order_at_interface:
        if key in shelling_order_by_cdr_at_interface[lig_type]:
            # in case the current CDR has the largest maximum SO found so far, extend the list 
            # of possible SOs and fill it with 0 for the previous entries
            while len(shelling_order_by_cdr_at_interface[lig_type][key]) < len(entry.cdr_shelling_order_at_interface[key]):
                shelling_order_by_cdr_at_interface[lig_type][key].append(
                    [0 for x in range(len(shelling_order_by_cdr_at_interface[lig_type][key][0]))])
        # check that the current CDR doesn't have an empty list (i.e. no SO)
        elif entry.cdr_shelling_order_at_interface[key] :
            shelling_order_by_cdr_at_interface[lig_type][key] = [[] for x in range(len(entry.cdr_shelling_order_at_interface[key]))]
        else:
            continue
        # for each SO of the current entry, add the number of atoms in the corresponding list
        # DEBUG
        # print(key, entry.cdr_shelling_order_at_interface[key])
        for i in range(len(entry.cdr_shelling_order_at_interface[key])):
            shelling_order_by_cdr_at_interface[lig_type][key][i].append(entry.cdr_shelling_order_at_interface[key][i])
        # fill the remaining with 0 if necessary
        for i in range(len(entry.cdr_shelling_order_at_interface[key]), len(shelling_order_by_cdr_at_interface[lig_type][key])):
            shelling_order_by_cdr_at_interface[lig_type][key][i].append(0)
    
    # ratio of atoms at interface
    if not lig_type in atoms_at_interface_ratio:
        atoms_at_interface_ratio[lig_type] = [[] for x in entry.hierarchical_labels]
    i = 0
    for key in entry.hierarchical_labels:
        atoms_at_interface_ratio[lig_type][i].append(entry.hierarchical_data_atoms_at_interface_ratio[key])
        i += 1

    # frontiers by ligand type
    if not lig_type in frontiers_lengths_at_interface: # or frontiers_lengths, same stuff
        frontiers_lengths_at_interface[lig_type] = {}
        frontiers_lengths[lig_type] = {}
    for key in entry.frontiers_between_cdr_lengths_at_interface:
        if key not in frontiers_lengths_at_interface[lig_type]:
            frontiers_lengths_at_interface[lig_type][key] = []
            frontiers_lengths[lig_type][key] = []
        frontiers_lengths_at_interface[lig_type][key].append(
            entry.frontiers_between_cdr_lengths_at_interface[key])
        frontiers_lengths[lig_type][key].append(
            entry.frontiers_between_cdr_lengths[key])

    # number of connected components per interface. By ligand type
    if not lig_type in nb_cc:
        nb_cc[lig_type] = []
    nb_cc[lig_type].append(entry.global_data["number_of_connected_components"])

    ###

    # Isotypes and familly representation in the whole dataset
    isotypes.append(utils.get_isotype(entry.categories["class"]))
    vh_family.append(utils.get_family(entry.categories["vh_gene"]))
    vl_family.append(utils.get_family(entry.categories["vl_gene"]))

    ### 
    
    # curvature vs BSA/#atoms for all complexes
    cag = entry.global_data["signed_curvature_IG_binding_patch"]
    cig = entry.global_data["signed_curvature_Ag_binding_patch"]
    if math.isinf(cag) or math.isnan(cag) or math.isinf(cig) or math.isnan(cig):
        print "INFINITY or NAN"
        print cig, cag, entry.pdb_id
        inf_or_nan.add(entry.pdb_id)
        continue

    curvature_Ag.append(cag)
    curvature_IG.append(cig)

    area_Ag.append(entry.hierarchical_data_area["Ag"])
    atoms_Ag.append(entry.hierarchical_data_atom_nb["Ag"])
    ag_size.append(entry.global_data["ag_size"])

    area_IG.append(entry.hierarchical_data_area["IG"])
    atoms_IG.append(entry.hierarchical_data_atom_nb["IG"])
    ag_type = entry.categories["ag_type"]
    if ag_type == "Protein":
        colors.append("r")
    elif ag_type == "Peptide":
        colors.append("b")
    elif ag_type == "Chemical":
        colors.append("g")
    else:
        colors.append("k")

    ###
    print(lig_type)

    if not hierarchical_labels:
        hierarchical_labels = entry.hierarchical_labels


#i################################################################################
#i################################################################################
#i################################################################################
#i################################################################################
#i################################################################################
#i################################################################################
#i################################################################################
#i################################################################################
#i################################################################################
# BIG CHANGE
#i################################################################################
#i################################################################################
#i################################################################################
#i################################################################################
#i################################################################################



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

"""
# Ag size
dim = plots.get_figure_dimensions_from_data_with_single_keys(ag_size_distrib)
fig = plt.figure(figsize=(dim[0]*MUL_FIG_WIDTH, dim[1]*MUL_FIG_HEIGHT))
# hack to order as we wish
keys = ["Chemical", "Peptide", "Protein"]
for key in ag_size_distrib:
    if key not in keys:
        keys.append(key)
for key in keys:
# for key in ag_size_distrib:
    if key in ag_size_distrib:
        plots.prepare_hist(ag_size_distrib[key], "Ag size distribution for %s (%s structures)" % \
                     (key, len(ag_size_distrib[key])), 
                     "Number of atoms", fig, dim[0], dim[1], len(fig.axes) + 1)
fig.tight_layout()
fig.savefig("all__ag_size_hist.pdf", type="pdf")
"""

# Ag size restricted to Protein, Peptide, Chemical
dim = plots.get_figure_dimensions_from_data_with_single_keys(ag_size_distrib)
fig = plt.figure(figsize=(dim[0]*MUL_FIG_WIDTH, dim[1]*MUL_FIG_HEIGHT))
# keys = ["Chemical", "Peptide", "Protein"]
keys = allowed_ligands
for key in keys:
    if key in ag_size_distrib:
        plots.prepare_hist(ag_size_distrib[key], "Ag size distribution for %s (%s structures)" % \
                     (key, len(ag_size_distrib[key])), 
                     "Number of atoms", fig, dim[0], dim[1], len(fig.axes) + 1)
fig.tight_layout()
fig.savefig("all__ag_size_hist.pdf", type="pdf")


"""
# Boxplots of BSA for all labels (e.g. HCDR, LFR, ...) by species
# the plots are grouped for each possible value of every element of the key
# i.e. Species and ligand types
figs = {}
dims = plots.get_figure_dimensions_from_data_with_composed_keys(area_bxp)
# one figure for each value of each element of the key
for key in area_bxp:
    for i in range(len(key)):
        if key[i] not in figs:
            figs[key[i]] = plt.figure(figsize=(dims[key[i]][0]*MUL_FIG_WIDTH, dims[key[i]][1]*MUL_FIG_HEIGHT))
        plots.prepare_label_boxplots(area_bxp[key], hierarchical_labels,  
                         "Area by label. Species: %s, \nAg type: %s (%s structures)" % \
                         (key[0], key[1], len(area_bxp[key][0])), figs[key[i]], dims[key[i]][0], dims[key[i]][1],
                         len(figs[key[i]].axes) + 1) # number of graphs already in the figure
for f in figs:
    figs[f].tight_layout()
    figs[f].savefig("%s__area_by_label_boxplot.pdf" % f, type="pdf")
"""
# Boxplots of BSA for all labels (e.g. HCDR, LFR, ...) by species
# the plots are grouped for each possible value of every element of the key
# i.e. Species and ligand types
figs = {}
# one figure for each value of each element of the key
for i in range(len(area_bxp.keys()[0])):
    marginalized_data = utils.marginalize_dict_of_lists_of_lists_on_key(area_bxp, i)
    for key in marginalized_data:        
        figs[key] = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
        plots.prepare_label_boxplots(marginalized_data[key], hierarchical_labels,  
                         "Area by label. %s (%s structures)" % \
                                     (key, len(marginalized_data[key][0])), figs[key])
for f in figs:
    figs[f].tight_layout()
    figs[f].savefig("%s__area_by_label_boxplot.pdf" % f, type="pdf")

sys.exit()

# HCDR
# heatmap for the combinations [hcdr1.hcd2] vs hcdr3
for key in hcdr1_size: # or other cdrs same stuff
    fig = plt.figure()
    plots.make_heatmap_counts(hcdr1_size[key], hcdr2_size[key], hcdr3_size[key], fig, "VH")
    fig.tight_layout()
    fig.savefig("%s__hcdr1_vs_hcdr2_vs_hcdr3_size_heatmap.pdf" % key,
                type="pdf")

# LCDR
# heatmap for the combinations [lcdr1.lcdr2] vs lcdr3
for key in lcdr1_size: # or other cdrs same stuff
    fig = plt.figure()
    plots.make_heatmap_counts(lcdr1_size[key], lcdr2_size[key], lcdr3_size[key], fig, "VL")
    fig.tight_layout()
    fig.savefig("%s__lcdr1_vs_lcdr2_vs_lcdr3_size_heatmap.pdf" % key,
                type="pdf")

# H/LCDR{1,2,3} vs each other. BSA
# HCDR
# combined figures
axs = [None] * 5
top = [0, 0, 0, 0, 0]
for key in hcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(3*MUL_FIG_WIDTH, 2*MUL_FIG_HEIGHT))
    axs[0] = plots.prepare_scatterplot(hcdr1_area[key], hcdr2_area[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_area[key])),
                        "HCDR1 area in Angstrom^2", "HCDR2 area in Angstrom^2", 
                        fig, 3, 2, 1)
    axs[1] = plots.prepare_scatterplot(hcdr1_area[key], hcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_area[key])),
                        "HCDR1 area in Angstrom^2", "HCDR3 area in Angstrom^2", 
                        fig, 3, 2, 2)
    axs[2] = plots.prepare_scatterplot(hcdr2_area[key], hcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(hcdr2_area[key])),
                        "HCDR2 area in Angstrom^2", "HCDR3 area in Angstrom^2", 
                        fig, 3, 2, 3)
    axs[3] = plots.prepare_3D_scatterplot(hcdr1_area[key], hcdr2_area[key], hcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(hcdr1_area[key])),
                        "HCDR1 area in Angstrom^2", "HCDR2 area in Angstrom^2", "HCDR3 area in Angstrom^2", 
                        fig, 3, 2, 4)
    hcdr12 = map(add, hcdr1_area[key], hcdr2_area[key])
    axs[4] = plots.prepare_scatterplot(hcdr12, hcdr3_area[key],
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

# LCDR
# combined figures
axs = [None] * 5
top = [0, 0, 0, 0, 0]
for key in lcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(3*MUL_FIG_WIDTH, 2*MUL_FIG_HEIGHT))
    axs[0] = plots.prepare_scatterplot(lcdr1_area[key], lcdr2_area[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_area[key])),
                        "LCDR1 area in Angstrom^2", "LCDR2 area in Angstrom^2", 
                        fig, 3, 2, 1)
    axs[1] = plots.prepare_scatterplot(lcdr1_area[key], lcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_area[key])),
                        "LCDR1 area in Angstrom^2", "LCDR3 area in Angstrom^2", 
                        fig, 3, 2, 2)
    axs[2] = plots.prepare_scatterplot(lcdr2_area[key], lcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(lcdr2_area[key])),
                        "LCDR2 area in Angstrom^2", "LCDR3 area in Angstrom^2", 
                        fig, 3, 2, 3)
    axs[3] = plots.prepare_3D_scatterplot(lcdr1_area[key], lcdr2_area[key], lcdr3_area[key],
                        "Species: %s (%s structures)" % (key, len(lcdr1_area[key])),
                        "LCDR1 area in Angstrom^2", "LCDR2 area in Angstrom^2", "LCDR3 area in Angstrom^2", 
                        fig, 3, 2, 4)
    lcdr12 = map(add, lcdr1_area[key], lcdr2_area[key])
    axs[4] = plots.prepare_scatterplot(lcdr12, lcdr3_area[key],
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

# all plots in one figure
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

markers = {"Mouse":"o", "Human":"s", "Other":"^"}
colors_map = {"Protein":"r", "Peptide":"b", "Chemical":"g"}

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
        color = colors_map[key[1]]
        plot_label = "%s + %s" % key
    except KeyError:
        color = "k"
        plot_label = "_nolegend_" if other_plotted else "%s + %s" % (key[0], "Other")
        other_plotted = True
    axs[0] = plots.prepare_scatterplot(hcdr1_area[key], hcdr2_area[key],
                                 "VH", "CDR1 area in Angstrom^2", "CDR2 area in Angstrom^2", 
                                 fig, 3, 2, 1, axs[0], marker, color, plot_label)
    axs[1] = plots.prepare_scatterplot(hcdr1_area[key], hcdr3_area[key],
                                 "VH", "CDR1 area in Angstrom^2", "CDR3 area in Angstrom^2", 
                                 fig, 3, 2, 2, axs[1], marker, color, plot_label)
    axs[2] = plots.prepare_scatterplot(hcdr2_area[key], hcdr3_area[key],
                                 "VH", "CDR2 area in Angstrom^2", "CDR3 area in Angstrom^2", 
                        fig, 3, 2, 3, axs[2], marker, color, plot_label)
    axs[3] = plots.prepare_3D_scatterplot(hcdr1_area[key], hcdr2_area[key], hcdr3_area[key],
                                    "VH", "CDR1 area in Angstrom^2", "CDR2 area in Angstrom^2", 
                                    "CDR3 area in Angstrom^2", 
                                    fig, 3, 2, 4, axs[3], marker, color, plot_label)
    hcdr12 = map(add, hcdr1_area[key], hcdr2_area[key])
    all_hcdr12.extend(hcdr12)
    all_hcdr3.extend(hcdr3_area[key])
    axs[4] = plots.prepare_scatterplot(hcdr12, hcdr3_area[key],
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
        color = colors_map[key[1]]
        plot_label = "%s + %s" % key
    except KeyError:
        color = "k"
        plot_label = "_nolegend_" if other_plotted else "%s + %s" % (key[0], "Other")
        other_plotted = True
    axs[0] = plots.prepare_scatterplot(lcdr1_area[key], lcdr2_area[key],
                                 "VL", "CDR1 area in Angstrom^2", "CDR2 area in Angstrom^2", 
                                 fig, 3, 2, 1, axs[0], marker, color, plot_label)
    axs[1] = plots.prepare_scatterplot(lcdr1_area[key], lcdr3_area[key],
                                 "VL", "CDR1 area in Angstrom^2", "CDR3 area in Angstrom^2", 
                                 fig, 3, 2, 2, axs[1], marker, color, plot_label)
    axs[2] = plots.prepare_scatterplot(lcdr2_area[key], lcdr3_area[key],
                                 "VL", "CDR2 area in Angstrom^2", "CDR3 area in Angstrom^2", 
                        fig, 3, 2, 3, axs[2], marker, color, plot_label)
    axs[3] = plots.prepare_3D_scatterplot(lcdr1_area[key], lcdr2_area[key], lcdr3_area[key],
                                    "VL", "CDR1 area in Angstrom^2", "CDR2 area in Angstrom^2", 
                                    "CDR3 area in Angstrom^2", 
                                    fig, 3, 2, 4, axs[3], marker, color, plot_label)
    lcdr12 = map(add, lcdr1_area[key], lcdr2_area[key])
    topx = max(topx, max(lcdr12))
    topy = max(topy, max(lcdr3_area[key]))
    all_lcdr12.extend(lcdr12)
    all_lcdr3.extend(lcdr3_area[key])
    axs[4] = plots.prepare_scatterplot(lcdr12, lcdr3_area[key],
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
plots.make_heatmap_counts(hcdr1_size_all, hcdr2_size_all, hcdr3_size_all, fig, "VH")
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
plots.make_heatmap_counts(lcdr1_size_all, lcdr2_size_all, lcdr3_size_all, fig, "VL")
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
        color = colors_map[key[1]]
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
    ax = plots.prepare_scatterplot(h_area[key], l_area[key], "",                                 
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

# H vs L scatterplots
# the plots are grouped for each possible value of every element of the key
# i.e. Species and ligand types
figs = {}
lgd = {}
dims = plots.get_figure_dimensions_from_data_with_composed_keys(h_area)
# one figure for each value of each element of the key
for key in h_area: # or l_area, same stuff
    for i in range(len(key)):
        if key[i] not in figs:
            figs[key[i]] = plt.figure(figsize=(dims[key[i]][0]*MUL_FIG_WIDTH, dims[key[i]][1]*MUL_FIG_HEIGHT))
        ax = plots.prepare_scatterplot(h_area[key], l_area[key],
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
plots.prepare_boxplots(sc_data, fig, bxp_lab, "", "Relative number of side chain atoms at interface", rotate_labels=True)
fig.tight_layout()
fig.savefig("all__side_chain_proportion.pdf", type="pdf")
print("Outliers with less than 50%%  side-chain atoms at interface: %s" % sp_outliers_bb)

# correlation between CDR length and BSA
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
plots.prepare_scatterplot(all_cdr_bsa, all_cdr_len, "CDR lengths versus BSA", "BSA in Angstrom^2", "Length in residues", fig, col=color)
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
table = [[] for x in range(len(hierarchical_labels) + 1)]
table[0].append("")
for j in range(1, len(hierarchical_labels) + 1):
    table[j].append(hierarchical_labels[j - 1].replace("_", "\_"))
i = 1

spec_list = ["Human", "Mouse", "Other"]
ltype_list = ["Protein", "Peptide", "Chemical"]
for spec in spec_list:
    for ltype in ltype_list:
        key = (spec, ltype)
        if not key in area_bxp:
            continue
        table[0].append("%s - %s" % (spec, ltype))
        for j in range(1, len(hierarchical_labels) + 1):
            median = np.median(area_bxp[key][j - 1])
            relative = map(utils.safediv, area_bxp[key][j - 1], area_bxp[key][0])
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

#i################################################################################

# fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
# ax = fig.add_subplot("111")
# ax.scatter(atoms_shelling, atoms_packing, alpha=0.4, c='r', lw=0)
# ax.set_xlabel("Shelling order of atom")
# ax.set_ylabel("Volume ratio of atom")
# fig.tight_layout()
# fig.savefig("all__shelling_vs_packing_scatter.pdf", type="pdf")

#means = [np.mean(x) for x in atoms_shelling_vs_packing_boxplot]
#fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
#ax = fig.add_subplot("111")
#ax.boxplot(atoms_shelling_vs_packing_boxplot)
#ax.scatter(range(1, len(means) + 1), means)
#ax.set_xlabel("Shelling_order_of_atom")
#ax.set_ylabel("Volume ratio of atom")
#fig.tight_layout()
#fig.savefig("all__shelling_vs_packing_boxplot.pdf", type="pdf")

# distribution of internal path length across all complexes
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_hist(ipl, "Distribution of internal path length", 
                  "Internal path length", fig)
fig.tight_layout()
fig.savefig("all__internal_path_length_hist.pdf", type="pdf")


# Shelling order by CDR by ligand (atoms at_interface).
# One figure per ligand type, one subplot per CDR, one boxplot per shelling order
for sup_key in shelling_order_by_cdr_at_interface:
    fig = plt.figure(figsize=(MUL_FIG_WIDTH * 3, MUL_FIG_HEIGHT  * 2))
    for key in sorted(shelling_order_by_cdr_at_interface[sup_key].keys()):
        # NB: we remove shelling order 0 (always 0 atoms anyway)
        ax = plots.prepare_boxplots(shelling_order_by_cdr_at_interface[sup_key][key][1:], fig,
                                    range(1, len(shelling_order_by_cdr_at_interface[sup_key][key][1:]) + 1), 
                                    "Shelling_order", "Number of atoms", w=3, h=2, pos=len(fig.axes) + 1)
    fig.tight_layout()
    fig.savefig("%s__shelling_order_by_cdr_at_interface.pdf" %  sup_key, type="pdf")

fig = plt.figure(figsize=(MUL_FIG_WIDTH*2, MUL_FIG_HEIGHT*2))
for sup_key in allowed_ligands:
    if sup_key not in atoms_at_interface_ratio:
        continue
    ax = plots.prepare_label_boxplots(atoms_at_interface_ratio[sup_key], hierarchical_labels, 
                                "Ag type: %s" % sup_key, fig, 2, 2, 
                                len(fig.axes) + 1)    
fig.tight_layout()
fig.savefig("all__atoms_at_interface_ratio.pdf", type="pdf")

# Length of the frontier between all pairs of CDRs by ligand (atom at interface only)
# One figure per ligand type, one subplot per CDR, one boxplot per shelling order
# reorder by labels before plotting
print("\n################ Length of frontiers between CDRs")
print("### Atoms at interface")
for sup_key in frontiers_lengths_at_interface:
    frontiers_list = sorted([(key, frontiers_lengths_at_interface[sup_key][key]) \
                             for key in frontiers_lengths_at_interface[sup_key]], key=lambda x: x[0])
    frontiers_values = [x[1] for x in frontiers_list]
    frontiers_keys = ["%s - %s" % x[0] for x in frontiers_list]
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = plots.prepare_boxplots(frontiers_values, fig, frontiers_keys, "", 
                                "Cumulative length of edges at frontier", rotate_labels=True)
    fig.tight_layout()
    fig.savefig("%s__frontiers_between_cdr_at_interface.pdf" % sup_key, type="pdf")

    if sup_key in allowed_ligands:
        print(sup_key)
        for i in range(len(frontiers_values)):
            print("%s: %s, %s" % 
                  (frontiers_keys[i], np.mean(frontiers_values[i]), 
                   np.median(frontiers_values[i])))
        print("")

# Length the frontier between all pairs of CDRs by ligand
# One figure per ligand type, one subplot per CDR, one boxplot per shelling order
# reorder by labels before plotting
print("### All atoms")
for sup_key in frontiers_lengths:
    frontiers_list = sorted([(key, frontiers_lengths[sup_key][key])  \
                             for key in frontiers_lengths[sup_key]], key=lambda x: x[0])
    frontiers_values = [x[1] for x in frontiers_list]
    frontiers_keys = ["%s - %s" % x[0] for x in frontiers_list]
    means = [np.mean(x) for x in frontiers_values]
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = plots.prepare_boxplots(frontiers_values, fig, frontiers_keys, "", 
                                "Cumulative length of edges at frontier", rotate_labels=True)
    fig.tight_layout()
    fig.savefig("%s__frontiers_between_cdr.pdf" % sup_key, type="pdf")

    if sup_key in allowed_ligands:
        print(sup_key)
        for i in range(len(frontiers_values)):
            print("%s: %s, %s" % 
                  (frontiers_keys[i], np.mean(frontiers_values[i]), 
                   np.median(frontiers_values[i])))
        print("")

fig = plt.figure(figsize=(MUL_FIG_WIDTH*2, MUL_FIG_HEIGHT*2))
for sup_key in allowed_ligands:
    if sup_key not in nb_cc:
        continue
    ax = plots.prepare_hist(nb_cc[sup_key], "Ag type: %s" % sup_key, "Number of connected components", 
                    fig, 2, 2, len(fig.axes) + 1)
fig.tight_layout()
fig.savefig("all__number_of_connected_components.pdf", type="pdf")
    

#i################################################################################

print("")
print("Isotypes:")
isotypes_counts = dict(zip(isotypes, map(isotypes.count, isotypes)))
for elt in utils.to_list_sorted_by_key(isotypes_counts):
    print("    %s: %s" % elt)

print("VH families:")
vh_family_counts = dict(zip(vh_family, map(vh_family.count, vh_family)))
for elt in utils.to_list_sorted_by_key(vh_family_counts):
    print("    %s: %s" % elt)

print("LH families:")
vl_family_counts = dict(zip(vl_family, map(vl_family.count, vl_family)))
for elt in utils.to_list_sorted_by_key(vl_family_counts):
    print("    %s: %s" % elt)


#i################################################################################


# area per atom
ratio_IG = map(utils.safediv, area_IG, atoms_IG)
ratio_Ag = map(utils.safediv, area_Ag, atoms_Ag)

# identify the outlier
print("Outlier (having the highest average area per atom on the Ag side)")
print(col.dataset.entries[ratio_Ag.index(max(ratio_Ag))].pdb_id)

# scatterplot of average BSA per atom on each side, colored by ag type
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(ratio_IG, ratio_Ag, "", "BSA per atom, IG binding patch", 
                               "BSA per atom, Ag binding patch", fig, symbol='o', col=colors, lab="")
fig.tight_layout()
fig.savefig("all__area_per_atom_IGside_vs_Agside.pdf", type="pdf")
print("Average BSA per atom for IG vs Ag:")
print("    Pearson: " + str(stat.pearsonr(ratio_IG, ratio_Ag)))
print("    Spearman: " + str(stat.spearmanr(ratio_IG, ratio_Ag)))
# ouput for MIC correlation
#print("IG, Ag")
#for i in range(len(ratio_IG)):
#    print("%s, %s" % (ratio_IG[i], ratio_Ag[i]))

# scatterplot of average BSA per atom on each side, colored by ag size
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
minval = min(ag_size)
maxval = max(ag_size)
heat_colors = [plots.get_rgba(math.log(minval), math.log(maxval), math.log(x)) for x in ag_size]
ax = plots.prepare_scatterplot(ratio_IG, ratio_Ag, "", "BSA per atom, IG binding patch", 
                               "BSA per atom, Ag binding patch", fig, symbol='o', col=heat_colors, lab="")
fig.tight_layout()
fig.savefig("all__area_per_atom_IGside_vs_Agside_heatmap.pdf", type="pdf")

# scatterplot of average BSA per atom on each side, in 3D.
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_3D_scatterplot(ratio_IG, ratio_Ag, ag_size, "", "BSA per atom, IG binding patch", 
                               "BSA per atom, Ag binding patch", "Antigene size (umber of atoms)", 
                                fig)
fig.tight_layout()
fig.savefig("all__area_per_atom_IGside_vs_Agside_3D.pdf", type="pdf")

# scatterplots of BSA vs atom_number 
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(area_IG, atoms_IG, "", "BSA (Angstrom^2)", "number of atoms", fig, 
                               col=colors)
fig.tight_layout()
fig.savefig("all__area_vs_atoms_IG_side.pdf", type="pdf")
print("BSA vs atom number. IG side:")
print("    Pearson: " + str(stat.pearsonr(area_IG, atoms_IG)))
print("    Spearman: " + str(stat.spearmanr(area_IG, atoms_IG)))

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(area_Ag, atoms_Ag, "", "BSA (Angstrom^2)", "number of atoms", fig, 
                               col=colors)
fig.tight_layout()
fig.savefig("all__area_vs_atoms_Ag_side.pdf", type="pdf")
print("BSA vs atom number. Ag side:")
print("    Pearson: " + str(stat.pearsonr(area_Ag, atoms_Ag)))
print("    Spearman: " + str(stat.spearmanr(area_Ag, atoms_Ag)))

area_both = map(add, area_IG, area_Ag)
atoms_both = map(add, atoms_IG, atoms_Ag)

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(area_both, atoms_both, "", "BSA (Angstrom^2)", "number of atoms", fig, 
                               col=colors)
fig.tight_layout()
fig.savefig("all__area_vs_atoms_both_sides.pdf", type="pdf")
print("BSA vs atom number. Both sides:")
print("    Pearson: " + str(stat.pearsonr(area_both, atoms_both)))
print("    Spearman: " + str(stat.spearmanr(area_both, atoms_both)))

# ligand size vs atom number (IG + Ag side)
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(ag_size, atoms_both, "", "Ag size (in atoms)", 
                               "Number of atoms at interface (IG + Ag)", fig, 
                               col=colors)
fig.tight_layout()
fig.savefig("extra_all__ligand_size_vs_atoms_both_sides.pdf", type="pdf")
print("Atom number (IG +  Ag) vs antigen size:")
print("    Pearson: " + str(stat.pearsonr(ag_size, atoms_both)))
print("    Spearman: " + str(stat.spearmanr(ag_size, atoms_both)))

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(ag_size, atoms_IG, "", "Ag size (in atoms)", 
                               "Number of atoms at interface (IG side)", fig, 
                               col=colors)
fig.tight_layout()
fig.savefig("extra_all__ligand_size_vs_atoms_IG_side.pdf", type="pdf")
print("Atom number (IG side) vs antigen size:")
print("    Pearson: " + str(stat.pearsonr(ag_size, atoms_IG)))
print("    Spearman: " + str(stat.spearmanr(ag_size, atoms_IG)))

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(ag_size, atoms_Ag, "", "Ag size (in atoms)", 
                               "Number of atoms at interface (Ag side)", fig,
                               col=colors)
fig.tight_layout()
fig.savefig("extra_all__ligand_size_vs_atoms_Ag_side.pdf", type="pdf")
print("Atom number (Ag side) vs antigen size:")
print("    Pearson: " + str(stat.pearsonr(ag_size, atoms_Ag)))
print("    Spearman: " + str(stat.spearmanr(ag_size, atoms_Ag)))

# BSA vs ligand size
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(ag_size, area_both, "", "Ag size (in atoms)", 
                               "BSA (IG + Ag)", fig, col=colors)
fig.tight_layout()
fig.savefig("extra_all__ligand_size_vs_bsa_both_sides.pdf", type="pdf")
print("BSA (IG + Ag) vs antigen size:")
print("    Pearson: " + str(stat.pearsonr(ag_size, area_both)))
print("    Spearman: " + str(stat.spearmanr(ag_size, area_both)))

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(ag_size, area_IG, "", "Ag size (in atoms)", 
                               "BSA (IG side)", fig, col=colors)
fig.tight_layout()
fig.savefig("extra_all__ligand_size_vs_bsa_IG_side.pdf", type="pdf")
print("BSA (IG side) vs antigen size:")
print("    Pearson: " + str(stat.pearsonr(ag_size, area_IG)))
print("    Spearman: " + str(stat.spearmanr(ag_size, area_IG)))

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(ag_size, area_Ag, "", "Ag size (in atoms)", 
                               "BSA (Ag side)", fig, col=colors)
fig.tight_layout()
fig.savefig("extra_all__ligand_size_vs_bsa_Ag_side.pdf", type="pdf")
print("BSA (Ag side) vs antigen size:")
print("    Pearson: " + str(stat.pearsonr(ag_size, area_Ag)))
print("    Spearman: " + str(stat.spearmanr(ag_size, area_Ag)))

# output for R and classification trees
print("\ndata.frame:")
print("avg_BSA_Ag_side Avg_BSA_IG_side ligand_type")

# Proof of comcept for classification
# Chemical, Peptide, Protein, Other
confusion_matrix = [[0] * 4 for x in range(4)]
for i in range(len(ratio_IG)):
    # chemical
    if ratio_Ag[i] >= 16 and ratio_IG[i] <= 5:
        indx_pred = 0
    # peptide
    elif ratio_Ag[i] < 16 and ratio_Ag[i] >= 9.5 and ratio_IG[i] <= 6:
        indx_pred = 1
    # protein
    elif ratio_IG[i] > 6 or (ratio_Ag[i] < 9.5 and ratio_IG[i] <= 6):
        indx_pred = 2
    # other
    else:
        indx_pred = 3
    
    # chemical
    if colors[i] == "g":
        indx_truth = 0
        ligtype = "Chemical"
    # peptide
    elif colors[i] == "b":
        indx_truth = 1
        ligtype = "Peptide"
    # protein
    elif colors[i] == "r":
        indx_truth = 2
        ligtype = "Protein"
    # other
    else:
        indx_truth = 3
        ligtype = "Other"
    confusion_matrix[indx_pred][indx_truth] += 1

    # output for R and classification trees
    print("%f %f %s" % (round(ratio_Ag[i], 3), round(ratio_IG[i], 3), ligtype))
print("")

print("           Truth")
print("        Ch Pe Pr Ot ")
print("P | Ch %s" % confusion_matrix[0])
print("r | Pe %s"% confusion_matrix[1])
print("e | Pr %s" % confusion_matrix[2])
print("d | Ot %s" % confusion_matrix[3])



#i################################################################################

# scatterplot of BSA per atoms vs curvature
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(ratio_Ag, curvature_Ag, "", "BSA (Angstrom^2)", 
                               "Average signed curvature", fig, col=colors)
fig.tight_layout()
fig.savefig("all__area_vs_curvature_Ag_side.pdf", type="pdf")

print("Average BSA per atom vs average signed curvature. Ag side:")
print("    Pearson: " + str(stat.pearsonr(ratio_Ag, curvature_Ag)))
print("    Spearman: " + str(stat.spearmanr(ratio_Ag, curvature_Ag)))

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = plots.prepare_scatterplot(ratio_IG, curvature_IG, "", "BSA (Angstrom^2)", 
                               "Average signed curvature", fig, col=colors)
fig.tight_layout()
fig.savefig("all__area_vs_curvature_IG_side.pdf", type="pdf")

print("Average BSA per atom vs average signed curvature. IG side:")
print("    Pearson: " + str(stat.pearsonr(ratio_IG, curvature_IG)))
print("    Spearman: " + str(stat.spearmanr(ratio_IG, curvature_IG)))

# print curvature_IG
# print curvature_Ag
