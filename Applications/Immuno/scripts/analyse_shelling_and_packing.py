#! /usr/bin/python
import sys
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import igag_analysis as igag

# TODO internal_path_length imay be buggy. Check when Vorpack work again.

font = {'size': 20}
mpl.rc('font', **font)

# size for figures with one plot
UNIT_FIG_WIDTH = 11
UNIT_FIG_HEIGHT = 9
# base proportions for figures with multiple plots
MUL_FIG_WIDTH = 9
MUL_FIG_HEIGHT = 7

#i################################################################################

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

def prepare_boxplots(data, labels, title, figure, w=1, h=1, pos=1):
    means = [np.mean(x) for x in data]
    ax = figure.add_subplot(h, w, pos)
    box = ax.boxplot(data)
    ax.scatter(range(1, len(means) + 1), means)
    ax.set_title("%s" % title)
    ax.set_xticklabels(labels, rotation="vertical")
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

def prepare_hist(x, title, xlab, figure, w=1, h=1, pos=1):
    ax = figure.add_subplot(h, w, pos)
    ax.hist(x, color="gray", alpha = 0.6)
    ax.set_xlabel(xlab)
    ax.set_title(title)
    return ax

#i################################################################################


col = igag.Igag_data_collector(iaairfn = "sbl-intervor-IGAgW-fine-grained-atomic_atoms_at_interface_ratio.xml")# rsp="IMGT-1A", aid=True)
col.fill_dataset()
if (len(col.dataset.entries) == 0):
    sys.exit("No entries found")
# print(col)

allowed_ligands = ("Protein", "Peptide", "Chemical")

atoms_shelling = []
atoms_packing = []
# one vector containing the packing information for each SO
atoms_shelling_vs_packing_boxplot = []
# internal path length = sum_SO (SO * #atoms_with_that_SO)
ipl =  []
# number of atoms with a given label
shelling_order_by_cdr_at_interface = {}
# xsm: does not make sense
# shelling_order_by_cdr = {}
# frontiers between cdrs
frontiers_lengths_at_interface = {}
frontiers_lengths = {}
# proportion of atoms at interface
atoms_at_interface_ratio = {}
# number of connected conmponents
nb_cc = {}
# hierarchical labels
labels = None

print("Number of complexes: %s" % len(col.dataset.entries))
for entry in col.dataset.entries:

    lig_type = entry.categories["ag_type"]

    # packing vs shelling order for all atoms, all complexes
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

    # xsm: does not make sense
    # shelling order distribution by CDR for all atoms
    # As a function of ligand type
    # if not lig_type in shelling_order_by_cdr:
    #     shelling_order_by_cdr[lig_type] = {}
    # for key in entry.cdr_shelling_order:
    #     if key in shelling_order_by_cdr[lig_type]:
    #         # in case the current CDR has the largest maximum SO found so far, extend the list 
    #         # of possible SOs and fill it with 0 for the previous entries
    #         while len(shelling_order_by_cdr[lig_type][key]) < len(entry.cdr_shelling_order[key]):
    #             shelling_order_by_cdr[lig_type][key].append(
    #                 [0 for x in range(len(shelling_order_by_cdr[lig_type][key][0]))])
    #     # check that the current CDR doesn't have an empty list (i.e. no SO)
    #     elif entry.cdr_shelling_order[key] :
    #         shelling_order_by_cdr[lig_type][key] = [[] for x in range(len(entry.cdr_shelling_order[key]))]
    #     else:
    #         continue
    #     # for each SO of the current entry, add the number of atoms in the corresponding list
    #     # DEBUG
    #     # print(key, entry.cdr_shelling_order[key])
    #     for i in range(len(entry.cdr_shelling_order[key])):
    #         shelling_order_by_cdr[lig_type][key][i].append(entry.cdr_shelling_order[key][i])
    #     # fill the remaining with 0 if necessary
    #     for i in range(len(entry.cdr_shelling_order[key]), len(shelling_order_by_cdr[lig_type][key])):
    #         shelling_order_by_cdr[lig_type][key][i].append(0)

    if not lig_type in atoms_at_interface_ratio:
        atoms_at_interface_ratio[lig_type] = [[] for x in entry.hierarchical_labels]
    i = 0
    for key in entry.hierarchical_labels:
        atoms_at_interface_ratio[lig_type][i].append(entry.hierarchical_data_atoms_at_interface_ratio[key])
        i += 1

    # frontiers
    # print(entry.frontiers_between_cdr_lengths_at_interface)
    # ! the order is important 
    if not lig_type in frontiers_lengths_at_interface: # or frontiers_lengths, same stuff
        frontiers_lengths_at_interface[lig_type] = {}
        frontiers_lengths[lig_type] = {}  
    # cdr_list = ("H_CDR1", "H_CDR2", "H_CDR3", "L_CDR1", "L_CDR2", "L_CDR3")
    # for i in range(len(cdr_list)):
    #    for j in range(i+1, len(cdr_list)):
    #        key = (cdr_list[i], cdr_list[j])
    for key in entry.frontiers_between_cdr_lengths_at_interface:
        if key not in frontiers_lengths_at_interface[lig_type]:
            frontiers_lengths_at_interface[lig_type][key] = []
            frontiers_lengths[lig_type][key] = []
            #if key in entry.frontiers_between_cdr_lengths_at_interface:
        frontiers_lengths_at_interface[lig_type][key].append(
            entry.frontiers_between_cdr_lengths_at_interface[key])
        frontiers_lengths[lig_type][key].append(
            entry.frontiers_between_cdr_lengths[key])
        #    else:
        #        frontiers_lengths_at_interface[lig_type][key].append(0)
        #        frontiers_lengths[lig_type][key].append(0)
    
    if not lig_type in nb_cc:
        nb_cc[lig_type] = []
    nb_cc[lig_type].append(entry.global_data["number_of_connected_components"])

    if not labels:
        labels = entry.hierarchical_labels


# plots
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
ax = fig.add_subplot("111")
ax.hist(ipl, color="gray", alpha=0.6)
ax.set_xlabel("Internal path length")
fig.tight_layout()
fig.savefig("all__internal_path_length_hist.pdf", type="pdf")


# Shelling order by CDR by ligand (atoms at_interface).
# One figure per ligand type, one subplot per CDR, one boxplot per shelling order
for sup_key in shelling_order_by_cdr_at_interface:
    fig = plt.figure(figsize=(MUL_FIG_WIDTH * 3, MUL_FIG_HEIGHT  * 2))
    i = 1
    for key in sorted(shelling_order_by_cdr_at_interface[sup_key].keys()):
        means = [np.mean(x) for x in shelling_order_by_cdr_at_interface[sup_key][key][1:]]
        ax = fig.add_subplot(2, 3, i)
        # NB: we remove shelling order 0 (always 0 atoms anyway)
        ax.boxplot(shelling_order_by_cdr_at_interface[sup_key][key][1:])
        ax.scatter(range(1, len(means) + 1), means)
        ax.set_xlabel("Shelling order")
        ax.set_ylabel("Number of atoms")
        ax.set_title(key)
        i += 1
    fig.tight_layout()
    fig.savefig("%s__shelling_order_by_cdr_at_interface.pdf" %  sup_key, type="pdf")

# xsm: does not make sense
# Shelling order by CDR by ligand.
# One figure per ligand type, one subplot per CDR, one boxplot per shelling order
# for sup_key in shelling_order_by_cdr:
#     fig = plt.figure(figsize=(MUL_FIG_WIDTH * 3, MUL_FIG_HEIGHT  * 2))
#     i = 1
#     for key in sorted(shelling_order_by_cdr[sup_key].keys()):
#         means = [np.mean(x) for x in shelling_order_by_cdr[sup_key][key][1:]]
#         ax = fig.add_subplot(2, 3, i)
#         # NB: we remove shelling order 0 (always 0 atoms anyway)
#         ax.boxplot(shelling_order_by_cdr[sup_key][key][1:])
#         ax.scatter(range(1, len(means) + 1), means)
#         ax.set_xlabel("Shelling order")
#         ax.set_ylabel("Number of atoms")
#         ax.set_title(key)
#         i += 1
#     fig.tight_layout()
#     fig.savefig("%s__shelling_order_by_cdr.pdf" %  sup_key, type="pdf")

fig = plt.figure(figsize=(MUL_FIG_WIDTH*2, MUL_FIG_HEIGHT*2))
for sup_key in allowed_ligands:
    if sup_key not in atoms_at_interface_ratio:
        continue
    ax = prepare_label_boxplots(atoms_at_interface_ratio[sup_key], labels, 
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
    frontiers_list = sorted([(key, frontiers_lengths_at_interface[sup_key][key]) for key in frontiers_lengths_at_interface[sup_key]], key=lambda x: x[0])
    frontiers_values = [x[1] for x in frontiers_list]
    frontiers_keys = ["%s - %s" % x[0] for x in frontiers_list]
    means = [np.mean(x) for x in frontiers_values]
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = fig.add_subplot("111")
    ax.boxplot(frontiers_values)
    ax.scatter(range(1, len(means) + 1), means)
    ax.set_ylabel("Cumulative length of edges at frontier")
    ax.set_xticklabels(frontiers_keys, rotation="vertical")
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
    frontiers_list = sorted([(key, frontiers_lengths[sup_key][key]) for key in frontiers_lengths[sup_key]], key=lambda x: x[0])
    frontiers_values = [x[1] for x in frontiers_list]
    frontiers_keys = ["%s - %s" % x[0] for x in frontiers_list]
    means = [np.mean(x) for x in frontiers_values]
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = fig.add_subplot("111")
    ax.boxplot(frontiers_values)
    ax.scatter(range(1, len(means) + 1), means)
    ax.set_ylabel("Cumulative length of edges at frontier")
    ax.set_xticklabels(frontiers_keys, rotation="vertical")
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
    ax = prepare_hist(nb_cc[sup_key], "Ag type: %s" % sup_key, "Number of connected components", 
                    fig, 2, 2, len(fig.axes) + 1)
fig.tight_layout()
fig.savefig("all__number_of_connected_components.pdf", type="pdf")
    

