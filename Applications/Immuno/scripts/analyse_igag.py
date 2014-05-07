#! /usr/bin/python

import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import igag_analysis as igag


def prepare_scatterplot(x, y, title, xlab, ylab, figure):
    ax = figure.add_subplot("111")
    ax.scatter(x, y, c='r', alpha=0.3, s=45)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    ax.set_title(title)
    return ax

def prepare_3D_scatterplot(x, y, z, title, xlab, ylab, zlab, figure):
    ax = fig.add_subplot(111, projection='3d',)
    ax.scatter(x, y, z, c='r', alpha=0.3, s=45)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    ax.set_zlabel(zlab)
    ax.set_title(title)
    return ax

def prepare_hist(x, title, xlab, figure):
    ax = figure.add_subplot("111")
    ax.hist(x, color="gray")
    ax.set_xlabel(xlab)
    ax.set_title(title)
    return ax



# Gathering data
#i################################################################################
col = igag.Igag_data_collector() #rsp="results_IMGT-")
col.fill_dataset()

# for the scatterplot of H area vs L area by species and Ag type
h_area = {}
l_area = {}
# distribution of Ag sizes by type
ag_size_distrib = {}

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

for entry in col.dataset.entries:
    
    # H vs L
    key = (entry.categories["species"], entry.categories["ag_type"])
    # only one check because thy are updated together
    if key not in h_area:
        h_area[key] = []
        l_area[key] = []
    h_area[key].append(entry.hierarchical_data["AgH"])
    l_area[key].append(entry.hierarchical_data["AgL"])
    
    # Ag size
    key = entry.categories["ag_type"]
    if key not in ag_size_distrib:
        ag_size_distrib[key] = []
    ag_size_distrib[key].append(entry.global_data["ag_size"])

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
    hcdr1_area[key].append(entry.hierarchical_data["AgH_CDR1"])
    hcdr2_area[key].append(entry.hierarchical_data["AgH_CDR2"])
    hcdr3_area[key].append(entry.hierarchical_data["AgH_CDR3"])
    lcdr1_area[key].append(entry.hierarchical_data["AgL_CDR1"])
    lcdr2_area[key].append(entry.hierarchical_data["AgL_CDR2"])
    lcdr3_area[key].append(entry.hierarchical_data["AgL_CDR3"])



# plotting
#i################################################################################
# H vs L
for key in h_area: # or l_area, same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(h_area[key], l_area[key],
                        "Species: %s, Ag type: %s" % key,
                        "area of H chain", "area of L chain", 
                        fig)
    fig.savefig("%s_%s__area_h_vs_l_scatterplot.pdf" % key,
                type="pdf")

# Ag size
for key in ag_size_distrib:
    fig = plt.figure(figsize=(14,11))
    prepare_hist(ag_size_distrib[key], "Ag size distribution for %s" % key, 
                 "Number of amino-acid", fig)
    fig.savefig("%s__ag_size_hist.pdf" % key, type="pdf")


# H/LCDR{1,2,3} vs each other. length
# HCDR
for key in hcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(hcdr1_size[key], hcdr2_size[key],
                        "Species: %s" % key,
                        "HCDR1 size in Aa", "HCDR2 size in Aa", 
                        fig)
    fig.savefig("%s__hcdr1_vs_hcdr2_size_scatterplot.pdf" % key,
                type="pdf")

for key in hcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(hcdr1_size[key], hcdr3_size[key],
                        "Species: %s" % key,
                        "HCDR1 size in Aa", "HCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__hcdr1_vs_hcdr3_size_scatterplot.pdf" % key,
                type="pdf")

for key in hcdr2_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(hcdr2_size[key], hcdr3_size[key],
                        "Species: %s" % key,
                        "HCDR2 size in Aa", "HCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__hcdr2_vs_hcdr3_size_scatterplot.pdf" % key,
                type="pdf")

# LCDR
for key in lcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(lcdr1_size[key], lcdr2_size[key],
                        "Species: %s" % key,
                        "LCDR1 size in Aa", "LCDR2 size in Aa", 
                        fig)
    fig.savefig("%s__lcdr1_vs_lcdr2_size_scatterplot.pdf" % key,
                type="pdf")

for key in lcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(lcdr1_size[key], lcdr3_size[key],
                        "Species: %s" % key,
                        "LCDR1 size in Aa", "LCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__lcdr1_vs_lcdr3_size_scatterplot.pdf" % key,
                type="pdf")

for key in lcdr2_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(lcdr2_size[key], lcdr3_size[key],
                        "Species: %s" % key,
                        "LCDR2 size in Aa", "LCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__lcdr2_vs_lcdr3_size_scatterplot.pdf" % key,
                type="pdf")

# HCDR 3D

for key in hcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_3D_scatterplot(hcdr1_size[key], hcdr2_size[key], hcdr3_size[key],
                        "Species: %s" % key,
                        "HCDR1 size in Aa", "HCDR2 size in Aa", "HCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__hcdr1_vs_hcdr2_vs_hcdr3_size_3Dscatterplot.pdf" % key,
                type="pdf")

# LCDR 3D
for key in lcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_3D_scatterplot(lcdr1_size[key], lcdr2_size[key], lcdr3_size[key],
                        "Species: %s" % key,
                        "LCDR1 size in Aa", "LCDR2 size in Aa", "LCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__lcdr1_vs_lcdr2_vs_lcdr3_size_3Dscatterplot.pdf" % key,
                type="pdf")

# HCDR1 + HCDR2 vs HCDR3
for key in hcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    hcdr12 = map(lambda x,y: x + y, hcdr1_size[key], hcdr2_size[key] )
    prepare_scatterplot(hcdr12, hcdr3_size[key],
                        "Species: %s" % key,
                        "HCDR1 + HCDR2 sizes in Aa", "HCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__hcdr1+hcdr2_vs_hcdr3_size_scatterplot.pdf" % key,
                type="pdf")

# LCDR1 + LCDR2 vs LCDR3
for key in lcdr1_size: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    lcdr12 = map(lambda x,y: x + y, lcdr1_size[key], lcdr2_size[key] )
    prepare_scatterplot(lcdr12, lcdr3_size[key],
                        "Species: %s" % key,
                        "LCDR1 + LCDR2 sizes in Aa", "LCDR3 size in Aa", 
                        fig)
    fig.savefig("%s__lcdr1+lcdr2_vs_lcdr3_size_scatterplot.pdf" % key,
                type="pdf")

# H/LCDR{1,2,3} vs each other. area
# HCDR
for key in hcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(hcdr1_area[key], hcdr2_area[key],
                        "Species: %s, Ag type: %s" % key,
                        "HCDR1 area in Aa", "HCDR2 area in Aa", 
                        fig)
    fig.savefig("%s_%s__hcdr1_vs_hcdr2_area_scatterplot.pdf" % key,
                type="pdf")

for key in hcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(hcdr1_area[key], hcdr3_area[key],
                        "Species: %s, Ag type: %s" % key,
                        "HCDR1 area in Aa", "HCDR3 area in Aa", 
                        fig)
    fig.savefig("%s_%s__hcdr1_vs_hcdr3_area_scatterplot.pdf" % key,
                type="pdf")

for key in hcdr2_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(hcdr2_area[key], hcdr3_area[key],
                        "Species: %s, Ag type: %s" % key,
                        "HCDR2 area in Aa", "HCDR3 area in Aa", 
                        fig)
    fig.savefig("%s_%s__hcdr2_vs_hcdr3_area_scatterplot.pdf" % key,
                type="pdf")

# LCDR
for key in lcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(lcdr1_area[key], lcdr2_area[key],
                        "Species: %s, Ag type: %s" % key,
                        "LCDR1 area in Aa", "LCDR2 area in Aa", 
                        fig)
    fig.savefig("%s_%s__lcdr1_vs_lcdr2_area_scatterplot.pdf" % key,
                type="pdf")

for key in lcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(lcdr1_area[key], lcdr3_area[key],
                        "Species: %s, Ag type: %s" % key,
                        "LCDR1 area in Aa", "LCDR3 area in Aa", 
                        fig)
    fig.savefig("%s_%s__lcdr1_vs_lcdr3_area_scatterplot.pdf" % key,
                type="pdf")

for key in lcdr2_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(lcdr2_area[key], lcdr3_area[key],
                        "Species: %s, Ag type: %s" % key,
                        "LCDR2 area in Aa", "LCDR3 area in Aa", 
                        fig)
    fig.savefig("%s_%s__lcdr2_vs_lcdr3_area_scatterplot.pdf" % key,
                type="pdf")

# HCDR 3D

for key in hcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_3D_scatterplot(hcdr1_area[key], hcdr2_area[key], hcdr3_area[key],
                        "Species: %s, Ag type: %s" % key,
                        "HCDR1 area in Aa", "HCDR2 area in Aa", "HCDR3 area in Aa", 
                        fig)
    fig.savefig("%s_%s__hcdr1_vs_hcdr2_vs_hcdr3_area_3Dscatterplot.pdf" % key,
                type="pdf")

# LCDR 3D
for key in lcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_3D_scatterplot(lcdr1_area[key], lcdr2_area[key], lcdr3_area[key],
                        "Species: %s, Ag type: %s" % key,
                        "LCDR1 area in Aa", "LCDR2 area in Aa", "LCDR3 area in Aa", 
                        fig)
    fig.savefig("%s_%s__lcdr1_vs_lcdr2_vs_lcdr3_area_3Dscatterplot.pdf" % key,
                type="pdf")


# HCDR1 + HCDR2 vs HCDR3
for key in hcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    hcdr12 = map(lambda x,y: x + y, hcdr1_area[key], hcdr2_area[key] )
    prepare_scatterplot(hcdr12, hcdr3_area[key],
                        "Species: %s, Ag type: %s" % key,
                        "HCDR1 + HCDR2 areas in Aa", "HCDR3 area in Aa", 
                        fig)
    fig.savefig("%s_%s__hcdr1+hcdr2_vs_hcdr3_area_scatterplot.pdf" % key,
                type="pdf")

# LCDR1 + LCDR2 vs LCDR3
for key in lcdr1_area: # or other cdrs same stuff
    fig = plt.figure(figsize=(14,11))
    lcdr12 = map(lambda x,y: x + y, lcdr1_area[key], lcdr2_area[key] )
    prepare_scatterplot(lcdr12, lcdr3_area[key],
                        "Species: %s, Ag type: %s" % key,
                        "LCDR1 + LCDR2 areas in Aa", "LCDR3 area in Aa", 
                        fig)
    fig.savefig("%s_%s__lcdr1+lcdr2_vs_lcdr3_area_scatterplot.pdf" % key,
                type="pdf")
