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

# restrict to the ligand types that were mostly found
allowed_ligands = ("Protein", "Peptide", "Chemical")
allowed_species = ("Human", "Mouse", "Other")
kappa_lambda = ("kappa", "lambda")
all_allowed_keys = allowed_ligands + allowed_species + kappa_lambda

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

    # entries will be split by species, ligand types and type of L chain (kappa or lambda)
    entry_key = (entry.categories["species"], entry.categories["ag_type"], 
                 utils.get_kappa_lambda(entry.categories["vl_gene"]))
    
    # meta data
    if entry_key not in meta:
        meta[entry_key] = 0
    meta[entry_key] += 1        

    # H vs L area 
    # only one check because they are updated together
    if entry_key not in h_area:
        h_area[entry_key] = []
        l_area[entry_key] = []
    h_area[entry_key].append(entry.hierarchical_data_area["H"])
    l_area[entry_key].append(entry.hierarchical_data_area["L"])
    if l_area[entry_key][-1] > 1.5 * h_area[entry_key][-1]:
        outliers_l_gt_h.append(entry.pdb_id)
    elif h_area[entry_key][-1] > 10 * l_area[entry_key][-1]:
        outliers_h_gt_l.append(entry.pdb_id)

    # Ag size (number of atoms)
    ag_key = entry.categories["ag_type"]
    if ag_key not in ag_size_distrib:
        ag_size_distrib[ag_key] = []
    ag_size_distrib[ag_key].append(entry.global_data["ag_size"])
    

    # boxplot of BSA for all labels
    if entry_key not in area_bxp:
        area_bxp[entry_key] = []
        for i in range(len(entry.hierarchical_labels)):
            area_bxp[entry_key].append([])
    i = 0
    for lab in entry.hierarchical_labels:
        area_bxp[entry_key][i].append(entry.hierarchical_data_area[lab])
        i += 1

    # H/LCDR{1,2,3} vs each other. lengths
    # only one check because they are updated together
    if entry_key not in hcdr1_size:
        hcdr1_size[entry_key] = []
        hcdr2_size[entry_key] = []
        hcdr3_size[entry_key] = []
        lcdr1_size[entry_key] = []
        lcdr2_size[entry_key] = []
        lcdr3_size[entry_key] = []
    hcdr1_size[entry_key].append(entry.global_data["hcdr1_length"])
    hcdr2_size[entry_key].append(entry.global_data["hcdr2_length"])
    hcdr3_size[entry_key].append(entry.global_data["hcdr3_length"])
    lcdr1_size[entry_key].append(entry.global_data["lcdr1_length"])
    lcdr2_size[entry_key].append(entry.global_data["lcdr2_length"])
    lcdr3_size[entry_key].append(entry.global_data["lcdr3_length"])

    # H/LCDR{1,2,3} vs each other. areas
    # only one check because they are updated together
    if entry_key not in hcdr1_area:
        hcdr1_area[entry_key] = []
        hcdr2_area[entry_key] = []
        hcdr3_area[entry_key] = []
        lcdr1_area[entry_key] = []
        lcdr2_area[entry_key] = []
        lcdr3_area[entry_key] = []
    hcdr1_area[entry_key].append(entry.hierarchical_data_area["H_CDR1"])
    hcdr2_area[entry_key].append(entry.hierarchical_data_area["H_CDR2"])
    hcdr3_area[entry_key].append(entry.hierarchical_data_area["H_CDR3"])
    lcdr1_area[entry_key].append(entry.hierarchical_data_area["L_CDR1"])
    lcdr2_area[entry_key].append(entry.hierarchical_data_area["L_CDR2"])
    lcdr3_area[entry_key].append(entry.hierarchical_data_area["L_CDR3"])
    
    if hcdr1_area[entry_key][-1] + hcdr2_area[entry_key][-1] > 4 * hcdr3_area[entry_key][-1]:
        outliers_h_12_gt_3.append(entry.pdb_id)
    elif hcdr3_area[entry_key][-1] >  4 * hcdr1_area[entry_key][-1] + hcdr2_area[entry_key][-1]:
        outliers_h_3_gt_12.append(entry.pdb_id)
    if lcdr1_area[entry_key][-1] + lcdr2_area[entry_key][-1] > 4 * lcdr3_area[entry_key][-1]:
        outliers_l_12_gt_3.append(entry.pdb_id)
    elif lcdr3_area[entry_key][-1] > 4 * lcdr1_area[entry_key][-1] + lcdr2_area[entry_key][-1]:
        outliers_l_3_gt_12.append(entry.pdb_id)    

    # BSA vs atom number correlation
    total_area.append(entry.hierarchical_data_area["IG"])
    total_atom_nb.append(entry.hierarchical_data_atom_nb["IG"])

    # side chain proportions (vs backbone)
    if entry_key not in sidechain_props:
        sidechain_props[entry_key] = []
    sidechain_props[entry_key].append(entry.global_data["sidechain_proportion"])

    if sidechain_props[entry_key][-1] < 0.5:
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
    if not entry_key in shelling_order_by_cdr_at_interface:
        shelling_order_by_cdr_at_interface[entry_key] = {}
    for key in entry.cdr_shelling_order_at_interface:
        if key in shelling_order_by_cdr_at_interface[entry_key]:
            # in case the current CDR has the largest maximum SO found so far, extend the list 
            # of possible SOs and fill it with 0 for the previous entries
            while len(shelling_order_by_cdr_at_interface[entry_key][key]) < len(entry.cdr_shelling_order_at_interface[key]):
                shelling_order_by_cdr_at_interface[entry_key][key].append(
                    [0 for x in range(len(shelling_order_by_cdr_at_interface[entry_key][key][0]))])
        # check that the current CDR doesn't have an empty list (i.e. no SO)
        elif entry.cdr_shelling_order_at_interface[key] :
            shelling_order_by_cdr_at_interface[entry_key][key] = [[] for x in range(len(entry.cdr_shelling_order_at_interface[key]))]
        else:
            continue
        # for each SO of the current entry, add the number of atoms in the corresponding list
        # DEBUG
        # print(key, entry.cdr_shelling_order_at_interface[key])
        for i in range(len(entry.cdr_shelling_order_at_interface[key])):
            shelling_order_by_cdr_at_interface[entry_key][key][i].append(entry.cdr_shelling_order_at_interface[key][i])
        # fill the remaining with 0 if necessary
        for i in range(len(entry.cdr_shelling_order_at_interface[key]), len(shelling_order_by_cdr_at_interface[entry_key][key])):
            shelling_order_by_cdr_at_interface[entry_key][key][i].append(0)
    
    # ratio of atoms at interface
    if not entry_key in atoms_at_interface_ratio:
        atoms_at_interface_ratio[entry_key] = [[] for x in entry.hierarchical_labels]
    i = 0
    for key in entry.hierarchical_labels:
        atoms_at_interface_ratio[entry_key][i].append(entry.hierarchical_data_atoms_at_interface_ratio[key])
        i += 1

    # frontiers by ligand type
    if not entry_key in frontiers_lengths_at_interface: # or frontiers_lengths, same stuff
        frontiers_lengths_at_interface[entry_key] = {}
        frontiers_lengths[entry_key] = {}
    for key in entry.frontiers_between_cdr_lengths_at_interface:
        if key not in frontiers_lengths_at_interface[entry_key]:
            frontiers_lengths_at_interface[entry_key][key] = []
            frontiers_lengths[entry_key][key] = []
        frontiers_lengths_at_interface[entry_key][key].append(
            entry.frontiers_between_cdr_lengths_at_interface[key])
        frontiers_lengths[entry_key][key].append(
            entry.frontiers_between_cdr_lengths[key])

    # number of connected components per interface. By ligand type
    if not entry_key in nb_cc:
        nb_cc[entry_key] = []
    nb_cc[entry_key].append(entry.global_data["number_of_connected_components"])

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
    print(entry_key)

    if not hierarchical_labels:
        hierarchical_labels = entry.hierarchical_labels


# output
#i################################################################################
# total number of complexes
print("Total number of complexes included")
print(len(col.dataset.entries))

#TODO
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

#TODO
# Ag size restricted to Protein, Peptide, Chemical
dim = plots.get_figure_dimensions_from_data_with_single_keys(ag_size_distrib)
fig = plt.figure(figsize=(dim[0]*MUL_FIG_WIDTH, dim[1]*MUL_FIG_HEIGHT))
# keys = ["Chemical", "Peptide", "Protein"]
keys = allowed_ligands
# for key in ag_size_distrib:
for key in keys:
    if key in ag_size_distrib:
        plots.prepare_hist(ag_size_distrib[key], "Ag size distribution for %s (%s structures)" % \
                     (key, len(ag_size_distrib[key])), 
                     "Number of atoms", fig, dim[0], dim[1], len(fig.axes) + 1)
fig.tight_layout()
fig.savefig("all__ag_size_hist.pdf", type="pdf")

# TODO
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

plots.make_fig_cdr_area_vs_each_others_marginalized_over_the_key(hcdr1_area, hcdr2_area, hcdr3_area, "H")
plots.make_fig_cdr_area_vs_each_others_marginalized_over_the_key(lcdr1_area, lcdr2_area, lcdr3_area, "L")

plots.make_fig_and_print_stats_cdr_area_vs_each_others_all_in_one_figure(hcdr1_area, hcdr2_area, hcdr3_area, "H")
plots.make_fig_and_print_stats_cdr_area_vs_each_others_all_in_one_figure(lcdr1_area, lcdr2_area, lcdr3_area, "L")

plots.make_fig_2d_heatmap_cdr_length_combinations_all_in_one_figure(hcdr1_size, hcdr2_size, hcdr3_size, "H")
plots.make_fig_2d_heatmap_cdr_length_combinations_all_in_one_figure(lcdr1_size, lcdr2_size, lcdr3_size, "L")

plots.make_fig_and_print_stats_area_h_vs_l_scatterplot_all_in_one_figure(h_area, l_area)

plots.make_fig_area_h_vs_l_marginalized_over_the_key(h_area, l_area)

plots.make_fig_and_print_stats_sidechain_proportion_marginalized_over_the_keys(sidechain_props, all_allowed_keys)


plots.make_fig_and_stats_general_correlations(all_cdr_bsa, all_cdr_len, "BSA in Angstrom^2", 
                                              "Length in residues",
                                              "area_per_atom_IGside_vs_Agside", 
                                              colors)

# Tables and other stats
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

#TODO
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

#TODO
# Common ligand names between Mouse and Human
for key in lname_count:
    print(key)
    try:
        names = lname_count[key]["Mouse"] & lname_count[key]["Human"]
        print("Human and Mouse common ligands:")
        for elt in (names):
            print("    " + elt)
        """
        names = lname_count[key]["Mouse"] - lname_count[key]["Human"]
        print("Mouse only:")
        for elt in (names):
            print("    " + elt)
        names = lname_count[key]["Human"] - lname_count[key]["Mouse"]
        print("Human only:")
        for elt in (names):
            print("    " + elt)
        print("")
        """
    except KeyError:
        print("")

#i################################################################################

# waiting for vorpack to be ready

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


plots.make_fig_shelling_order_by_cdr_marginalized_over_the_keys(shelling_order_by_cdr_at_interface)
plots.make_fig_proportion_of_atoms_at_interface_marginalized_over_the_keys(atoms_at_interface_ratio, hierarchical_labels, all_allowed_keys)

plots.make_fig_and_print_stats_frontier_length_marginalized_over_the_keys(frontiers_lengths_at_interface, 
                                                                    all_allowed_keys, "_at_interface")
plots.make_fig_and_print_stats_frontier_length_marginalized_over_the_keys(frontiers_lengths, all_allowed_keys, "")

#TODO
# FIXME
# number of connected components of interface
# fig = plt.figure(figsize=(MUL_FIG_WIDTH*2, MUL_FIG_HEIGHT*2))
# for sup_key in allowed_ligands:
#    if sup_key not in nb_cc:
#        continue
#    ax = plots.prepare_hist(nb_cc[sup_key], "Ag type: %s" % sup_key, "Number of connected components", 
#                    fig, 2, 2, len(fig.axes) + 1)
#fig.tight_layout()
#fig.savefig("all__number_of_connected_components.pdf", type="pdf")
    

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

plots.make_fig_and_stats_general_correlations(ratio_IG, ratio_Ag, "BSA per atom, IG binding patch", 
                                              "BSA per atom, Ag binding patch", 
                                              "area_per_atom_IGside_vs_Agside", 
                                              colors)

plots.make_fig_and_stats_general_correlations(area_IG, atoms_IG, "BSA (Angstrom^2)", 
                                              "number of atoms", "area_vs_atoms_IG_side", 
                                              colors)
plots.make_fig_and_stats_general_correlations(area_Ag, atoms_Ag, "BSA (Angstrom^2)", 
                                              "number of atoms", "area_vs_atoms_Ag_side", 
                                              colors)
area_both = map(add, area_IG, area_Ag)
atoms_both = map(add, atoms_IG, atoms_Ag)
plots.make_fig_and_stats_general_correlations(area_both, atoms_both,  "BSA (Angstrom^2)", 
                                              "number of atoms", "area_vs_atoms_both_sides", 
                                              colors)


plots.make_fig_and_stats_general_correlations(ag_size, atoms_both, "Ag size (in atoms)", 
                                              "Number of atoms at interface (IG + Ag)", 
                                              "ligand_size_vs_atoms_both_sides", 
                                              colors)
plots.make_fig_and_stats_general_correlations(ag_size, atoms_IG, "Ag size (in atoms)", 
                                              "Number of atoms at interface (IG side)", 
                                              "ligand_size_vs_atoms_IG_side", 
                                              colors)
plots.make_fig_and_stats_general_correlations(ag_size, atoms_Ag, "Ag size (in atoms)", 
                                              "Number of atoms at interface (Ag side)", 
                                              "ligand_size_vs_atoms_Ag_side", 
                                              colors)


plots.make_fig_and_stats_general_correlations(ag_size, area_both, "Ag size (in atoms)", 
                                              "BSA (IG + Ag)", 
                                              "ligand_size_vs_area_both_sides", 
                                              colors)
plots.make_fig_and_stats_general_correlations(ag_size, area_IG, "Ag size (in atoms)", 
                                              "BSA (IG side)", 
                                              "ligand_size_vs_area_IG_side", 
                                              colors)
plots.make_fig_and_stats_general_correlations(ag_size, area_Ag, "Ag size (in atoms)", 
                                              "BSA (Ag side)", 
                                              "ligand_size_vs_area_Ag_side", 
                                              colors)

plots.make_fig_and_stats_general_correlations(ratio_Ag, curvature_Ag, "BSA (Angstrom^2)", 
                                              "Average signed curvature", 
                                              "area_vs_curvature_Ag_side", 
                                              colors)
plots.make_fig_and_stats_general_correlations(ratio_IG, curvature_IG, "BSA (Angstrom^2)", 
                                              "Average signed curvature", 
                                              "area_vs_curvature_IG_side", 
                                              colors)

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

