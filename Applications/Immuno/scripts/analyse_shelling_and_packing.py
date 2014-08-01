#! /usr/bin/python
import sys
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import igag_analysis as igag

# TODO internal_path_length is buggy

font = {'size': 20}
mpl.rc('font', **font)

UNIT_FIG_WIDTH = 11
UNIT_FIG_HEIGHT = 9

col = igag.Igag_data_collector()# rsp="IMGT-1A")
col.fill_dataset()
if (len(col.dataset.entries) == 0):
    sys.exit("No files found")

atoms_shelling = []
atoms_packing = []
# one vector containing the packing information for each SO
atoms_shelling_vs_packing_boxplot = []
# internal path length = sum_SO (SO * #atoms_with_that_SO)
ipl =  []
# number of atoms with a given label
shelling_order_by_cdr = {}
# frontiers between cdrs
frontiers = {}

print("Number of complexes: %s" % len(col.dataset.entries))
for entry in col.dataset.entries:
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
        
    for key in entry.cdr_shelling_order_at_interface:
        if key in shelling_order_by_cdr:
            # in case the current CDR has the largest maximum SO found so far, extend the list 
            # of possible SOs and fill it with 0 for the previous entries
            while len(shelling_order_by_cdr[key]) < len(entry.cdr_shelling_order_at_interface[key]):
                shelling_order_by_cdr[key].append([0 for x in range(len(shelling_order_by_cdr[key][0]))])
        elif entry.cdr_shelling_order_at_interface[key] :
            shelling_order_by_cdr[key] = [[] for x in range(len(entry.cdr_shelling_order_at_interface[key]))]
        else:
            continue
        # for each SO of the current entry, add the number of atoms in the corresponding list
        # DEBUG
        # print(key, entry.cdr_shelling_order_at_interface[key])
        for i in range(len(entry.cdr_shelling_order_at_interface[key])):
            shelling_order_by_cdr[key][i].append(entry.cdr_shelling_order_at_interface[key][i])
        # fill the remaining with 0 if necessary
        for i in range(len(entry.cdr_shelling_order_at_interface[key]), len(shelling_order_by_cdr[key])):
            shelling_order_by_cdr[key][i].append(0)


    # print(entry.frontiers_between_cdr_counts)
    # ! the order is important 
    cdr_list = ("H_CDR1", "H_CDR2", "H_CDR3", "L_CDR1", "L_CDR2", "L_CDR3")
    for i in range(len(cdr_list)):
        for j in range(i+1, len(cdr_list)):
            key = (cdr_list[i], cdr_list[j])
            if key not in frontiers:
                frontiers[key] = []
            if key in entry.frontiers_between_cdr_counts:
                frontiers[key].append(entry.frontiers_between_cdr_counts[key])
            else:
                frontiers[key].append(0)
            
    ipl.append(cpx_ipl)

# DEBUG
#for key in shelling_order_by_cdr:
#    print("%s:" % key)
#    for elt in shelling_order_by_cdr[key]:
#        print("    %s" % elt)
#sys.exit()
#for key in frontiers:
#    print("%s: %s" % (key, frontiers[key]))
#sys.exit()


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

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111")
ax.hist(ipl, color="gray", alpha=0.6)
ax.set_xlabel("Internal path length")
fig.tight_layout()
fig.savefig("all__internal_path_length_hist.pdf", type="pdf")

fig = plt.figure(figsize=(UNIT_FIG_WIDTH * 3, UNIT_FIG_HEIGHT  * 2))
i = 1
for key in sorted(shelling_order_by_cdr.keys()):
    means = [np.mean(x) for x in shelling_order_by_cdr[key][1:]]
    ax = fig.add_subplot(2, 3, i)
    # NB: we remove shelling order 0 (always 0 atoms anyway)
    ax.boxplot(shelling_order_by_cdr[key][1:])
    ax.scatter(range(1, len(means) + 1), means)
    ax.set_xlabel("Shelling order")
    ax.set_ylabel("Number of atoms")
    ax.set_title(key)
    i += 1
fig.tight_layout()
fig.savefig("all__shelling_order_by_cdr.pdf", type="pdf")


"""
for key in shelling_order_by_cdr:
    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
    ax = fig.add_subplot("111")
    ax.boxplot(shelling_order_by_cdr[key])
    ax.set_xlabel("Shelling order")
    ax.set_ylabel("Number of atoms")
    ax.set_xticklabels(range(len(shelling_order_by_cdr[key])))
    fig.tight_layout()
    fig.savefig("%s__shelling_order_by_cdr.pdf" % key, type="pdf")

"""

# reorder by labels before plotting
frontiers_list = sorted([(key, frontiers[key]) for key in frontiers], key=lambda x: x[0])
frontiers_values = [x[1] for x in frontiers_list]
frontiers_keys = ["%s - %s" % x[0] for x in frontiers_list]
means = [np.mean(x) for x in frontiers_values]
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111")
ax.boxplot(frontiers_values)
ax.scatter(range(1, len(means) + 1), means)
ax.set_ylabel("Number of edges at frontier")
ax.set_xticklabels(frontiers_keys, rotation="vertical")
fig.tight_layout()
fig.savefig("all__frontiers_between_cdr_at_interface.pdf", type="pdf")
    

#for key in frontiers:
#    fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
#    ax = fig.add_subplot("111")
#    ax.boxplot(frontiers[key])
#    ax.set_xlabel("Label")
#    ax.set_ylabel("Number of edges at frontier")
#    ax.set_xticklabels(range(len(frontiers)), frontiers.keys())
#    fig.tight_layout()
#    fig.savefig("%s_%s__frontiers_between_cdr_at_interface.pdf" % key, type="pdf")
    
