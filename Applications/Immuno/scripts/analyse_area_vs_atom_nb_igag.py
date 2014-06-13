#! /usr/bin/python

# Compute various statistics on the interface of whole complex from IGAg_data_manager
# and Intervor output

from __future__ import division
import igag_analysis as igag
import matplotlib as mpl
import matplotlib.pyplot as plt
import scipy.stats as stat
import numpy as np
from operator import add
from math import isinf, isnan, log
from mpl_toolkits.mplot3d import Axes3D


font = {'size': 20}
mpl.rc('font', **font)

UNIT_FIG_WIDTH = 11
UNIT_FIG_HEIGHT = 9


def safediv(x, y):
    if y == 0:
        return 0
    return x / y

def get_rgba(minimum, maximum, value):
    r = 1
    g = 1 - (value - minimum)/(maximum - minimum)
    b = 0
    a = 1
    return r, g, b, a


# end functions

col_IG = igag.Igag_data_collector(side="IG")#, rsp="results_IMGT-1A")
col_IG.fill_dataset()
col_Ag = igag.Igag_data_collector(side="Ag")#, rsp="results_IMGT-1A")
col_Ag.fill_dataset()

area_IG = []
atoms_IG = []
area_Ag = []
atoms_Ag = []
colors = []
curvature_Ag = []
curvature_IG = []
ag_size = []

inf_or_nan = set()

# paranoid check
print(len(col_IG.dataset.entries))
print(len(col_Ag.dataset.entries))

for entry in col_Ag.dataset.entries:
    #if entry.pdb_id == "1DBA_0":
    #    continue
    cag = entry.global_data["signed_curvature_IG_binding_patch"]
    cig = entry.global_data["signed_curvature_Ag_binding_patch"]
    if isinf(cag) or isnan(cag) or isinf(cig) or isnan(cig):
        print "INFINITY or NAN"
        print cig, cag, entry.pdb_id
        inf_or_nan.add(entry.pdb_id)
        continue
    curvature_Ag.append(cag)
    curvature_IG.append(cig)
    area_Ag.append(entry.hierarchical_data_area["AgIG"])
    atoms_Ag.append(entry.hierarchical_data_atom_nb["AgIG"])
    ag_size.append(entry.global_data["ag_size"])

for entry in col_IG.dataset.entries:
    #if entry.pdb_id == "1DBA_0":
    #    continue
    if entry.pdb_id in inf_or_nan:
        continue
    area_IG.append(entry.hierarchical_data_area["AgIG"])
    atoms_IG.append(entry.hierarchical_data_atom_nb["AgIG"])
    ag_type = entry.categories["ag_type"]
    if ag_type == "Protein":
        colors.append("r")
    elif ag_type == "Peptide":
        colors.append("b")
    elif ag_type == "Chemical":
        colors.append("g")
    else :
        colors.append("k")

# paranoid check
print("Paranoid checks")
print(len(area_IG))
print(len(atoms_IG))
print(len(area_Ag))
print(len(atoms_Ag))
print(len(curvature_Ag))
print(len(curvature_IG))
print("End paranoid checks")

# area per atom
ratio_IG = map(safediv, area_IG, atoms_IG)
ratio_Ag = map(safediv, area_Ag, atoms_Ag)

# identify the outlier
print("Outlier (having the highest average area per atom on the Ag side)")
print(col_Ag.dataset.entries[ratio_Ag.index(max(ratio_Ag))].pdb_id)

# scatterplot of average BSA per atom on each side, colored by ag type
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111")
ax.scatter(ratio_IG, ratio_Ag, marker='o', c=colors, alpha=0.4, lw=0)
ax.set_xlabel("BSA per atom, IG binding patch")
ax.set_ylabel("BSA per atom, Ag binding patch")
fig.savefig("all__area_per_atom_IGside_vs_Agside.pdf", type="pdf")
print("Average BSA per atom for IG vs Ag:")
print("Pearson: " + str(stat.pearsonr(ratio_IG, ratio_Ag)))
print("Spearman: " + str(stat.spearmanr(ratio_IG, ratio_Ag)))
# print(max(ratio_IG), np.median(ratio_IG), min(ratio_IG))
# print(max(ratio_Ag), np.median(ratio_Ag), min(ratio_Ag))

# ouput for MIC correlation
#print("IG, Ag")
#for i in range(len(ratio_IG)):
#    print("%s, %s" % (ratio_IG[i], ratio_Ag[i]))

# scatterplot of average BSA per atom on each side, colored by ag size
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111")
minval = min(ag_size)
maxval = max(ag_size)
heat_colors = [get_rgba(log(minval), log(maxval), log(x)) for x in ag_size]
ax.scatter(ratio_IG, ratio_Ag, marker='o', c=heat_colors, alpha=1, lw=0)
ax.set_xlabel("BSA per atom, IG binding patch")
ax.set_ylabel("BSA per atom, Ag binding patch")
fig.savefig("all__area_per_atom_IGside_vs_Agside_heatmap.pdf", type="pdf")

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111", projection="3d")
ax.scatter(ratio_IG, ratio_Ag, ag_size, alpha=1, lw=0)
ax.set_xlabel("BSA per atom, IG binding patch")
ax.set_ylabel("BSA per atom, Ag binding patch")
ax.set_zlabel("Antigene size (umber of atoms)")
fig.savefig("all__area_per_atom_IGside_vs_Agside_3D.pdf", type="pdf")

# scatterplots of BSA vs atom_number 
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111")
ax.scatter(area_IG, atoms_IG, marker='o', c=colors, alpha=0.4, lw=0)
ax.set_xlabel("BSA (Angstrom^2)")
ax.set_ylabel("number of atoms")
fig.savefig("all__area_vs_atoms_IG_side.pdf", type="pdf")
print("BSA vs atom number. IG side:")
print("Pearson: " + str(stat.pearsonr(area_IG, atoms_IG)))
print("Spearman: " + str(stat.spearmanr(area_IG, atoms_IG)))

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111")
ax.scatter(area_Ag, atoms_Ag, marker='o', c=colors, alpha=0.4, lw=0)
ax.set_xlabel("BSA (Angstrom^2)" )
ax.set_ylabel("number of atoms")
fig.savefig("all__area_vs_atoms_Ag_side.pdf", type="pdf")
print("BSA vs atom number. Ag side:")
print("Pearson: " + str(stat.pearsonr(area_Ag, atoms_Ag)))
print("Spearman: " + str(stat.spearmanr(area_Ag, atoms_Ag)))

area_both = map(add, area_IG, area_Ag)
atoms_both = map(add, atoms_IG, atoms_Ag)
fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111")
ax.scatter(area_both, atoms_both, marker='o', c=colors, alpha=0.4, lw=0)
ax.set_xlabel("BSA (Angstrom^2)")
ax.set_ylabel("number of atoms")
fig.savefig("all__area_vs_atoms_both_sides.pdf", type="pdf")
print("BSA vs atom number. Both sides:")
print("Pearson: " + str(stat.pearsonr(area_both, atoms_both)))
print("Spearman: " + str(stat.spearmanr(area_both, atoms_both)))


# scatterplot of BSA per atoms vs curvature

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111")
ax.scatter(ratio_Ag, curvature_Ag, marker='o', c=colors, alpha=0.4, lw=0)
ax.set_xlabel("BSA (Angstrom^2)")
ax.set_ylabel("Average signed curvature")
fig.savefig("all__area_vs_curvature_Ag_side.pdf", type="pdf")

print("Average BSA per atom vs average signed curvature. Ag side:")
print("Pearson: " + str(stat.pearsonr(ratio_Ag, curvature_Ag)))
print("Spearman: " + str(stat.spearmanr(ratio_Ag, curvature_Ag)))

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111")
ax.scatter(ratio_IG, curvature_IG, marker='o', c=colors, alpha=0.4, lw=0)
ax.set_xlabel("BSA (Angstrom^2)")
ax.set_ylabel("Average signed curvature")
fig.savefig("all__area_vs_curvature_IG_side.pdf", type="pdf")

print("Average BSA per atom vs average signed curvature. IG side:")
print("Pearson: " + str(stat.pearsonr(ratio_IG, curvature_IG)))
print("Spearman: " + str(stat.spearmanr(ratio_IG, curvature_IG)))

# print curvature_IG
# print curvature_Ag
