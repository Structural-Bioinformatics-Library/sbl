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

font = {'size': 20}
mpl.rc('font', **font)

# NB: all stats are made on the Ig side if not specified otherwise

# Gathering data
#i################################################################################

# Filling the dataset
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

col = igag.Igag_data_collector()#res_cut=2.5)# rsp="IMGT-4")#, aid=True)
col.fill_dataset()
if (len(col.dataset.entries) == 0):
    sys.exit("No files (or complete files) found")
print("Number of complexes: %s" % len(col.dataset.entries))

# data containers
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

# restrict to the ligand types that were mostly found
key_names = ("Species", "Ligand_types", "lambda-kappa")
allowed_ligands = ("Protein", "Peptide", "Chemical")
allowed_species = ("Human", "Mouse", "Other")
kappa_lambda = ("kappa", "lambda")
all_allowed_keys = allowed_ligands + allowed_species + kappa_lambda

# colors for plotting
# colors = []
colors_map = {"Protein":"r", "Peptide":"b", "Chemical":"g"}
# markers = []
# (6,2,0) = asterisk
markers_map = {"Protein":"x", "Peptide":"+", "Chemical":(6,2,0)}

ag_type_list = []

# infos about the data
meta = {}
nb_complexes_filtered = 0

# for the scatterplot of H bsa vs L bsa by species and Ag type
h_bsa = {}
l_bsa = {}
# outliers for the H vs L bsa
outliers_l_gt_h = []
outliers_h_gt_l = []

# distribution of Ag sizes by type
ag_size_distrib = {}

# boxplot of bsa for all labels by species
bsa_bxp = {}

# H/LCDR1 vs H/LCDR2 vs H/LCDR3 length by species
hcdr1_size = {}
hcdr2_size = {}
hcdr3_size = {}
#
lcdr1_size = {}
lcdr2_size = {}
lcdr3_size = {}

# H/LCDR1 vs H/LCDR2 vs H/LCDR3 bsa by species and ligand type
hcdr1_bsa = {}
hcdr2_bsa = {}
hcdr3_bsa = {}
lcdr1_bsa = {}
lcdr2_bsa = {}
lcdr3_bsa = {}

# outliers for the CDR1+2 vs CDR3 bsa
outliers_h_12_gt_3 = []
outliers_h_3_gt_12 = []
outliers_l_12_gt_3 = []
outliers_l_3_gt_12 = []

# correlation bsa vs atom number
total_bsa = []
total_atom_nb = []

# side chain proportions
sidechain_props = {}

# outliers for sidechain props
sp_outliers_bb = [] # many backbone contacts

# ligand names count and overlap between Mouse and Human
lname_count = {}

# for the correlation between CDR length and BSA
all_cdr_bsa = []
all_cdr_len = []

# hierarchical labels in the plots
hierarchical_labels = []

# shelling order per atom
atoms_shelling_ig_side = []
# packing properties per atom
atoms_packing_ig_side = []

# packing of atoms at interface of the IG without Ag
packing_without_ag = []

# one vector containing the packing information for each shelling
# order
atoms_shelling_vs_packing_boxplot_ig_side = []

# number of atoms with a given label and a given sheling order
shelling_order_by_cdr_at_interface = {}

# frontiers between cdrs
frontiers_lengths_at_interface = {}
frontiers_lengths = {}
frontiers_lengths_ratio = {}
# not dependent on entry_key
frontiers_lengths_at_interface_all = {}
frontiers_lengths_all = {}


# number of connected conmponents
nb_cc = {}

isotypes = []
vh_family = []
vl_family = []

# global statistics
bsa_IG = []
atoms_IG = []
bsa_Ag = []
atoms_Ag = []
curvature_Ag = []
curvature_IG = []
ag_size = []
resolutions = []

ratio_cdr_atoms_at_interface = {}


# filling the containers
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

# output for affinity prediction
# print("entry.pdb_id ipl avg_shelling avg_packing sum_packing avg_shelling_weighted_by_packing avg_shelling_weighted_by_opposite_packing avg_shelling_weighted_by_inverse_packing sum_shelling_weighted_by_packing sum_shelling_weighted_by_opposite_packing sum_shelling_weighted_by_inverse_packing")

for entry in col.dataset.entries:

    # for each complex
    this_atoms_shelling_ig_side = []
    this_atoms_packing_ig_side = []

    # print(entry.categories["species"], entry.categories["ag_type"], 
    #                 utils.get_kappa_lambda(entry.categories["vl_gene"]))
    # entries will be split by species, ligand types and type of L chain (kappa or lambda)
    if entry.categories["species"] not in allowed_species or \
       entry.categories["ag_type"] not in allowed_ligands:
        continue
    entry_key = (entry.categories["species"], entry.categories["ag_type"], 
                 utils.get_kappa_lambda(entry.categories["vl_gene"]))
    nb_complexes_filtered += 1
   
    # meta data
    if entry_key not in meta:
        meta[entry_key] = 0
    meta[entry_key] += 1        

    # H vs L bsa 
    # only one check because they are updated together
    if entry_key not in h_bsa:
        h_bsa[entry_key] = []
        l_bsa[entry_key] = []
    h_bsa[entry_key].append(entry.hierarchical_data_bsa["H"])
    l_bsa[entry_key].append(entry.hierarchical_data_bsa["L"])
    if l_bsa[entry_key][-1] > 1.5 * h_bsa[entry_key][-1]:
        outliers_l_gt_h.append(entry.pdb_id)
    elif h_bsa[entry_key][-1] > 10 * l_bsa[entry_key][-1]:
        outliers_h_gt_l.append(entry.pdb_id)

    # Ag size (number of atoms)
    ag_key = entry.categories["ag_type"]
    if ag_key not in ag_size_distrib:
        ag_size_distrib[ag_key] = []
    ag_size_distrib[ag_key].append(entry.global_data["ag_size"])
    
    # boxplot of BSA per label
    if entry_key not in bsa_bxp:
        bsa_bxp[entry_key] = []
        for i in range(len(entry.hierarchical_labels)):
            bsa_bxp[entry_key].append([])
    i = 0
    for lab in entry.hierarchical_labels:
        bsa_bxp[entry_key][i].append(entry.hierarchical_data_bsa[lab])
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

    # H/LCDR{1,2,3} vs each other. bsas
    # only one check because they are updated together
    if entry_key not in hcdr1_bsa:
        hcdr1_bsa[entry_key] = []
        hcdr2_bsa[entry_key] = []
        hcdr3_bsa[entry_key] = []
        lcdr1_bsa[entry_key] = []
        lcdr2_bsa[entry_key] = []
        lcdr3_bsa[entry_key] = []
    hcdr1_bsa[entry_key].append(entry.hierarchical_data_bsa["H_CDR1"])
    hcdr2_bsa[entry_key].append(entry.hierarchical_data_bsa["H_CDR2"])
    hcdr3_bsa[entry_key].append(entry.hierarchical_data_bsa["H_CDR3"])
    lcdr1_bsa[entry_key].append(entry.hierarchical_data_bsa["L_CDR1"])
    lcdr2_bsa[entry_key].append(entry.hierarchical_data_bsa["L_CDR2"])
    lcdr3_bsa[entry_key].append(entry.hierarchical_data_bsa["L_CDR3"])
    
    if hcdr1_bsa[entry_key][-1] + hcdr2_bsa[entry_key][-1] > 4 * hcdr3_bsa[entry_key][-1]:
        outliers_h_12_gt_3.append(entry.pdb_id)
    elif hcdr3_bsa[entry_key][-1] >  4 * hcdr1_bsa[entry_key][-1] + hcdr2_bsa[entry_key][-1]:
        outliers_h_3_gt_12.append(entry.pdb_id)
    if lcdr1_bsa[entry_key][-1] + lcdr2_bsa[entry_key][-1] > 4 * lcdr3_bsa[entry_key][-1]:
        outliers_l_12_gt_3.append(entry.pdb_id)
    elif lcdr3_bsa[entry_key][-1] > 4 * lcdr1_bsa[entry_key][-1] + lcdr2_bsa[entry_key][-1]:
        outliers_l_3_gt_12.append(entry.pdb_id)    

    # BSA vs atom number correlation
    total_bsa.append(entry.hierarchical_data_bsa["IG"])
    total_atom_nb.append(entry.hierarchical_data_nb_atoms_at_interface["IG"])

    # side chain proportions (vs backbone)
    if entry_key not in sidechain_props:
        sidechain_props[entry_key] = []
    sidechain_props[entry_key].append(entry.global_data["sidechain_proportion"])

    if sidechain_props[entry_key][-1] < 0.5:
        sp_outliers_bb.append(entry.pdb_id)

    # ligand names counts and overlap between species
    key1 = entry.categories["ag_type"]
    key2 = entry.categories["species"]
    if key1 not in lname_count:
        lname_count[key1] = {}
    if key2 not in  lname_count[key1]:
        lname_count[key1][key2] = set()
    lname_count[key1][key2].add(entry.global_data["ag_names"])

    # correlation between cdr length and BSA (beware of the ordering)
    all_cdr_bsa.append(entry.hierarchical_data_bsa["H_CDR1"])
    all_cdr_bsa.append(entry.hierarchical_data_bsa["H_CDR2"])
    all_cdr_bsa.append(entry.hierarchical_data_bsa["H_CDR3"])
    all_cdr_bsa.append(entry.hierarchical_data_bsa["L_CDR1"])
    all_cdr_bsa.append(entry.hierarchical_data_bsa["L_CDR2"])
    all_cdr_bsa.append(entry.hierarchical_data_bsa["L_CDR3"])
    #
    all_cdr_len.append(entry.global_data["hcdr1_length"])
    all_cdr_len.append(entry.global_data["hcdr2_length"])
    all_cdr_len.append(entry.global_data["hcdr3_length"])
    all_cdr_len.append(entry.global_data["lcdr1_length"])
    all_cdr_len.append(entry.global_data["lcdr2_length"])
    all_cdr_len.append(entry.global_data["lcdr3_length"])

    ###

    # packing vs shelling order for individual atoms, all complexes
    for atom in entry.packing_shelling_volume_by_atom_ig_side:
        atoms_shelling_ig_side.append(atom[0])
        atoms_packing_ig_side.append(atom[1])
        this_atoms_shelling_ig_side.append(atom[0])
        this_atoms_packing_ig_side.append(atom[1])
        # offset because their is no shelling order 0
        shelling_to_indx = atom[0] - 1
        if shelling_to_indx >= 0:
            while shelling_to_indx >= len(atoms_shelling_vs_packing_boxplot_ig_side):
                atoms_shelling_vs_packing_boxplot_ig_side.append([])
            atoms_shelling_vs_packing_boxplot_ig_side[shelling_to_indx].append(atom[1])
    # add the ag_side if we want the stats for both sides
    #for atom in entry.packing_shelling_by_atom_ag_side:
    #    this_atoms_shelling_both_sides.append(atom[0])
    #    this_atoms_packing_both_sides.append(atom[1])

    # compute the ratio of the volume of interface atoms on the ig side when the 
    # ag is there and when it has been removed
    # NB: atoms are ordered by serial number. If not this would not make sense
    for atom_vol in entry.volume_by_atom_ig_side:
        packing_without_ag.append(atom_vol)

    # shelling order distribution by CDR for atoms at interface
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
  
    # frontiers
    if not entry_key in frontiers_lengths_at_interface: # or frontiers_lengths, same stuff
        frontiers_lengths_at_interface[entry_key] = {}
        frontiers_lengths[entry_key] = {}
        frontiers_lengths_ratio[entry_key] = {}
    for key in entry.frontiers_between_cdr_lengths_at_interface:
        if key not in frontiers_lengths_at_interface[entry_key]:
            frontiers_lengths_at_interface[entry_key][key] = []
            frontiers_lengths[entry_key][key] = []
            frontiers_lengths_ratio[entry_key][key] = []
        frontiers_lengths_at_interface[entry_key][key].append(
            entry.frontiers_between_cdr_lengths_at_interface[key])
        frontiers_lengths[entry_key][key].append(
            entry.frontiers_between_cdr_lengths[key])
        
        #
        if key not in frontiers_lengths_at_interface_all:
            frontiers_lengths_at_interface_all[key] = []
            frontiers_lengths_all[key] = []
        frontiers_lengths_at_interface_all[key].append(entry.frontiers_between_cdr_lengths_at_interface[key])
        frontiers_lengths_all[key].append(entry.frontiers_between_cdr_lengths[key])

        # only compute the ratio if there are frontiers
        if entry.frontiers_between_cdr_lengths[key] != 0:
            frontiers_lengths_ratio[entry_key][key].append(
                (entry.frontiers_between_cdr_lengths[key] - entry.frontiers_between_cdr_lengths_at_interface[key]) / \
                entry.frontiers_between_cdr_lengths[key])

    # number of connected components per interface.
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
        continue

    curvature_Ag.append(cag)
    curvature_IG.append(cig)
    

    bsa_Ag.append(entry.hierarchical_data_bsa["Ag"])
    atoms_Ag.append(entry.hierarchical_data_nb_atoms_at_interface["Ag"])
    ag_size.append(entry.global_data["ag_size"])
    resolutions.append(entry.global_data["resolution"])

    bsa_IG.append(entry.hierarchical_data_bsa["IG"])
    atoms_IG.append(entry.hierarchical_data_nb_atoms_at_interface["IG"])
    ag_type = entry.categories["ag_type"]
    ag_type_list.append(ag_type)

    for cdr_label in entry.cdr_labels:
        nb_interface_cdr_atoms = entry.hierarchical_data_nb_atoms_at_interface[cdr_label]
        nb_cdr_atoms = entry.hierarchical_data_nb_atoms_by_cdr[cdr_label]
        if cdr_label not in ratio_cdr_atoms_at_interface:
            ratio_cdr_atoms_at_interface[cdr_label] = []
        ratio_cdr_atoms_at_interface[cdr_label].append(utils.safediv(nb_interface_cdr_atoms, nb_cdr_atoms))

    ###

    if not hierarchical_labels:
        hierarchical_labels = entry.hierarchical_labels

    # output for affinity prediction
    # ipl = sum(this_atoms_shelling_ig_side)
    # avg_shelling = np.mean(this_atoms_shelling_ig_side)
    # avg_packing = np.mean(this_atoms_packing_ig_side)
    # sum_packing = sum(this_atoms_packing_ig_side)
    # shelling_weighted_by_packing = []
    # shelling_weighted_by_opposite_packing = []
    # shelling_weighted_by_inverse_packing = []
    # for i in range(len(this_atoms_shelling_ig_side)):
    #     shelling_weighted_by_packing.append(this_atoms_shelling_ig_side[i] * this_atoms_packing_ig_side[i])
    #     shelling_weighted_by_opposite_packing.append(this_atoms_shelling_ig_side[i] * (1 - this_atoms_packing_ig_side[i]))
    #     shelling_weighted_by_inverse_packing.append(this_atoms_shelling_ig_side[i] * utils.safediv(1, this_atoms_packing_ig_side[i]))
    # avg_shelling_weighted_by_packing = np.mean(shelling_weighted_by_packing)
    # avg_shelling_weighted_by_opposite_packing = np.mean(shelling_weighted_by_opposite_packing)
    # avg_shelling_weighted_by_inverse_packing = np.mean(shelling_weighted_by_inverse_packing)
    # sum_shelling_weighted_by_packing = sum(shelling_weighted_by_packing)
    # sum_shelling_weighted_by_opposite_packing = sum(shelling_weighted_by_opposite_packing)
    # sum_shelling_weighted_by_inverse_packing = sum(shelling_weighted_by_inverse_packing)

    # print("%s %s %s %s %s %s %s %s %s %s %s" % 
    #       (entry.pdb_id, ipl, avg_shelling, avg_packing, sum_packing, avg_shelling_weighted_by_packing, avg_shelling_weighted_by_opposite_packing, avg_shelling_weighted_by_inverse_packing, sum_shelling_weighted_by_packing, sum_shelling_weighted_by_opposite_packing, sum_shelling_weighted_by_inverse_packing))


# output
#i################################################################################
# total number of complexes
print("# Total number of complexes included")
print(len(col.dataset.entries))

print("# Total number of complexes filtered on species/ligand_type")
print(nb_complexes_filtered)

# stats and figures about the meta-data
plots.make_stats_on_keys(meta, key_names)

plots.make_stats_isotypes_families(isotypes, "Isotypes")
plots.make_stats_isotypes_families(vh_family, "VH families")
plots.make_stats_isotypes_families(vl_family, "VL families")

plots.make_fig_ligands_size(ag_size_distrib)

fig = plt.figure(figsize=(plots.UNIT_FIG_WIDTH, plots.UNIT_FIG_HEIGHT))
plots.prepare_hist(resolutions, "", r"Resolution ($\AA$)", fig)
fig.tight_layout()
fig.savefig("all_resolution_hist.pdf", type="pdf")
print("Number of complexes with resolution <= 2.5 A: %s" % sum([x <= 2.5 for x in resolutions]))


plots.make_stats_common_ligand_names_between_species(lname_count, allowed_species)

# bsa = bsa, stats and figures
plots.make_stats_table_of_labels_contributions_to_bsa(bsa_bxp, hierarchical_labels)

plots.make_fig_bsa_per_label_marginalized_over_the_keys(bsa_bxp, hierarchical_labels, key_names)

plots.make_fig_bsa_per_label(bsa_bxp, hierarchical_labels)

plots.make_fig_cdr_bsa_vs_each_others_marginalized_over_the_key(hcdr1_bsa, hcdr2_bsa, hcdr3_bsa, "H")
plots.make_fig_cdr_bsa_vs_each_others_marginalized_over_the_key(lcdr1_bsa, lcdr2_bsa, lcdr3_bsa, "L")

plots.make_fig_and_print_stats_cdr_bsa_vs_each_others_all_in_one_figure(hcdr1_bsa, hcdr2_bsa, hcdr3_bsa, "H", markers_map)
plots.make_fig_and_print_stats_cdr_bsa_vs_each_others_all_in_one_figure(lcdr1_bsa, lcdr2_bsa, lcdr3_bsa, "L", markers_map)

plots.make_fig_and_print_stats_bsa_h_vs_l_scatterplot_all_in_one_figure(h_bsa, l_bsa, markers_map)
plots.make_fig_bsa_h_vs_l_marginalized_over_the_keys(h_bsa, l_bsa, key_names)

# cdr lengths stats
plots.make_fig_2d_heatmap_cdr_length_combinations_all_in_one_figure(hcdr1_size, hcdr2_size, hcdr3_size, "H")
plots.make_fig_2d_heatmap_cdr_length_combinations_all_in_one_figure(lcdr1_size, lcdr2_size, lcdr3_size, "L")

# cdr length vs bsa correlation
cdr_ag_type_list = plots.get_markers_or_colors_for_cdrs(ag_type_list)
plots.make_fig_and_stats_general_correlations(all_cdr_bsa, all_cdr_len, r"BSA ($\AA^2$)", 
                                              "Length in residues",
                                              "cdr_length_vs_bsa",
                                              cdr_ag_type_list,
                                              markers_map=markers_map)
                                              #colors_map=colors_map)#,
# sidechains vs backbone contribution
plots.make_fig_and_print_stats_sidechain_proportion_marginalized_over_the_keys(sidechain_props)

# shelling and packing
# fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
fig = plt.figure(figsize=(plots.UNIT_FIG_WIDTH, plots.UNIT_FIG_HEIGHT))
ax = plots.prepare_boxplots(atoms_shelling_vs_packing_boxplot_ig_side, fig, "Shelling_order_of_atom", "Volume ratio of atom")
fig.tight_layout()
fig.savefig("all__shelling_vs_packing_boxplot.pdf", type="pdf")

volume_ratio_with_without_ag = [utils.safediv(x, y) for x, y in zip(atoms_packing_ig_side, packing_without_ag)]
# ratio of atom volumes before and after removal of the ligand
# fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
fig = plt.figure(figsize=(plots.UNIT_FIG_WIDTH, plots.UNIT_FIG_HEIGHT))
ax = plots.prepare_hist(volume_ratio_with_without_ag,"", "Ratio", fig)
fig.tight_layout()
fig.savefig("all__packing_at_interface_with_and_without_ag_ratio_hist.pdf", type="pdf")

plots.make_fig_and_stats_general_correlations(atoms_packing_ig_side, packing_without_ag, "packing with ag", 
                                        "packing without ag", "packing_at_interface_with_ag_vs_without_ag")
    

# shelling order by cdr
plots.make_fig_shelling_order_by_cdr_marginalized_over_the_keys(shelling_order_by_cdr_at_interface)

# frontier lengths
plots.make_fig_and_print_stats_frontier_length_marginalized_over_the_keys(frontiers_lengths_at_interface,
                                                                          "Sum of length of edges at frontier",
                                                                          "_at_interface", key_names)
plots.make_fig_and_print_stats_frontier_length_marginalized_over_the_keys(frontiers_lengths, 
                                                                          "Sum of length of edges at frontier",
                                                                          "", key_names)
plots.make_fig_and_print_stats_frontier_length_marginalized_over_the_keys(frontiers_lengths_ratio, 
                                                                          "Ratio",
                                                                          "_ratio", key_names)

plots.make_tables_of_frontier_lengths_marginalized_over_the_keys(frontiers_lengths_at_interface, "Interface")
plots.make_tables_of_frontier_lengths_marginalized_over_the_keys(frontiers_lengths, "All")

plots.make_tables_of_frontier_lengths(frontiers_lengths_at_interface, "Interface")
plots.make_tables_of_frontier_lengths(frontiers_lengths, "All")

# for each pair of labels, plot frontier length vs ag size
for key in frontiers_lengths_at_interface_all:
    if sum(frontiers_lengths_at_interface_all[key]) != 0:
        plots.make_fig_and_stats_general_correlations(ag_size, frontiers_lengths_at_interface_all[key], 
                                                      "Ligand size (atoms)",
                                                      "Length of %s-%s frontier ( " % key +  r"$\AA$)", 
                                                      "frontier_%s-%s_length_at_interface_vs_ag_size" % key)
    if sum(frontiers_lengths_all[key]) != 0:
        plots.make_fig_and_stats_general_correlations( ag_size, frontiers_lengths_all[key],
                                                       "Ligand size (atoms)", 
                                                      "Length of %s-%s frontier ( " % key +  r"$\AA$)", 
                                                      "frontier_%s-%s_length_vs_ag_size" % key)

    if sum(frontiers_lengths_at_interface_all[key]) != 0:
        plots.make_fig_and_stats_general_correlations(curvature_IG, frontiers_lengths_at_interface_all[key], 
                                                      "Curvature, IG side",
                                                      "Length of %s-%s frontier ( " % key +  r"$\AA$)", 
                                                      "frontier_%s-%s_length_at_interface_vs_curvature_IG" % key)

    if sum(frontiers_lengths_at_interface_all[key]) != 0:
        plots.make_fig_and_stats_general_correlations(curvature_IG, frontiers_lengths_all[key], 
                                                      "Curvature, IG side",
                                                      "Length of %s-%s frontier ( " % key +  r"$\AA$)", 
                                                      "frontier_%s-%s_length_vs_curvature_IG" % key)
    if sum(frontiers_lengths_all[key]) != 0:
        plots.make_fig_and_stats_general_correlations(curvature_Ag, frontiers_lengths_at_interface_all[key],
                                                       "Curvature, Ag side", 
                                                      "Length of %s-%s frontier ( " % key +  r"$\AA$)", 
                                                      "frontier_%s-%s_length_at_interface_vs_curvature_Ag" % key)
    if sum(frontiers_lengths_all[key]) != 0:
        plots.make_fig_and_stats_general_correlations(curvature_Ag, frontiers_lengths_all[key],
                                                       "Curvature, Ag side", 
                                                      "Length of %s-%s frontier ( " % key +  r"$\AA$)", 
                                                      "frontier_%s-%s_length_vs_curvature_Ag" % key)


# number of connected components at interface
plots.make_fig_number_of_connected_components_marginalized_over_the_key(nb_cc, key_names)


# average bsa per atom stats and figures
ratio_IG = map(utils.safediv, bsa_IG, atoms_IG)
ratio_Ag = map(utils.safediv, bsa_Ag, atoms_Ag)

# print for classification
print("# Dataset for classification for R")
print("Avg_BSA_per_atom_IG_side Avg_BSA_per_atom_Ag_side ligand_type")
for rig, rag, ltype in zip(ratio_IG, ratio_Ag, ag_type_list):
    print("%s %s %s" % (rig, rag, ltype))
print("")

# fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
fig = plt.figure(figsize=(plots.UNIT_FIG_WIDTH, plots.UNIT_FIG_HEIGHT))
ax = plots.prepare_3D_scatterplot(ratio_IG, ratio_Ag, ag_size, "", "BSA per atom, IG binding patch", 
                               "BSA per atom, Ag binding patch", "Antigene size (number of atoms)", 
                                fig)
fig.tight_layout()
fig.savefig("all__bsa_per_atom_IGside_vs_Agside_3D.pdf", type="pdf")


plots.make_fig_and_stats_general_correlations(ratio_IG, ratio_Ag, "BSA per atom, IG binding patch", 
                                              "BSA per atom, Ag binding patch", 
                                              "bsa_per_atom_IGside_vs_Agside", 
                                              ag_type_list,
                                              markers_map=markers_map)

plots.make_fig_and_stats_general_correlations(ratio_IG, ratio_Ag, "BSA per atom, IG binding patch", 
                                              "BSA per atom, Ag binding patch", 
                                              "bsa_per_atom_IGside_vs_Agside_color", 
                                              ag_type_list,
                                              colors_map=colors_map)

# fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
fig = plt.figure(figsize=(plots.UNIT_FIG_WIDTH, plots.UNIT_FIG_HEIGHT))
minval = min(ag_size)
maxval = max(ag_size)
heat_colors = [plots.get_rgba(math.log(minval), math.log(maxval), math.log(val)) for val in ag_size]
ax = plots.prepare_scatterplot(ratio_IG, ratio_Ag, "", "BSA per atom, IG binding patch", 
                               "BSA per atom, Ag binding patch", fig, symbol='o', col=heat_colors, lab="")
fig.tight_layout()
fig.savefig("all__bsa_per_atom_IGside_vs_Agside_heatmap.pdf", type="pdf")

# histogram of ratio of atoms at interface by CDR
plots.make_fig_and_print_stats_of_ratio_of_cdr_atoms_at_interface(ratio_cdr_atoms_at_interface)

# number of atoms at interface vs bsa of interface
plots.make_fig_and_stats_general_correlations(bsa_IG, atoms_IG, r"BSA ($\AA^2$)", 
                                              "number of atoms", "bsa_vs_atoms_IG_side", 
                                              ag_type_list,
                                              markers_map=markers_map)
plots.make_fig_and_stats_general_correlations(bsa_Ag, atoms_Ag, r"BSA ($\AA^2$)", 
                                              "number of atoms", "bsa_vs_atoms_Ag_side", 
                                              ag_type_list,
                                              markers_map=markers_map)
bsa_both = map(add, bsa_IG, bsa_Ag)
atoms_both = map(add, atoms_IG, atoms_Ag)
plots.make_fig_and_stats_general_correlations(bsa_both, atoms_both, r"BSA ($\AA^2$)", 
                                              "number of atoms", "bsa_vs_atoms_both_sides", 
                                              ag_type_list,
                                              markers_map=markers_map)

# extra stats
plots.make_fig_and_stats_general_correlations(ag_size, atoms_both, "Ag size (atoms)", 
                                              "Number of atoms at interface (IG + Ag)", 
                                              "ligand_size_vs_atoms_both_sides", 
                                              ag_type_list,
                                              markers_map=markers_map)
plots.make_fig_and_stats_general_correlations(ag_size, atoms_IG, "Ag size (atoms)", 
                                              "Number of atoms at interface (IG side)", 
                                              "ligand_size_vs_atoms_IG_side", 
                                              ag_type_list,
                                              markers_map=markers_map)
plots.make_fig_and_stats_general_correlations(ag_size, atoms_Ag, "Ag size (atoms)", 
                                              "Number of atoms at interface (Ag side)", 
                                              "ligand_size_vs_atoms_Ag_side", 
                                              ag_type_list,
                                              markers_map=markers_map)

plots.make_fig_and_stats_general_correlations(ag_size, bsa_both, "Ag size (atoms)", 
                                              "BSA (IG + Ag)", 
                                              "ligand_size_vs_bsa_both_sides", 
                                              ag_type_list,
                                              markers_map=markers_map)
plots.make_fig_and_stats_general_correlations(ag_size, bsa_IG, "Ag size (atoms)", 
                                              "BSA (IG side)", 
                                              "ligand_size_vs_bsa_IG_side", 
                                              ag_type_list,
                                              markers_map=markers_map)
plots.make_fig_and_stats_general_correlations(ag_size, bsa_Ag, "Ag size (atoms)", 
                                              "BSA (Ag side)", 
                                              "ligand_size_vs_bsa_Ag_side", 
                                              ag_type_list,
                                              markers_map=markers_map)

plots.make_fig_and_stats_general_correlations(ratio_Ag, curvature_Ag, r"Average BSA per atom ($\AA^2$)", 
                                              "Average signed curvature", 
                                              "bsa_vs_curvature_Ag_side", 
                                              ag_type_list,
                                              markers_map=markers_map)
plots.make_fig_and_stats_general_correlations(ratio_IG, curvature_IG, r"Average BSA per atom ($\AA^2$)", 
                                              "Average signed curvature", 
                                              "bsa_vs_curvature_IG_side", 
                                              ag_type_list,
                                              markers_map=markers_map)

"""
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
"""
