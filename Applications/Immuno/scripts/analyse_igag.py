#! /usr/bin/python

import matplotlib.pyplot as plt
import igag_analysis as igag


def prepare_scatterplot(x, y, title, xlab, ylab, figure):
    ax = figure.add_subplot("111")
    ax.scatter(x, y, c='r', alpha=0.3, s=45)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)

col = igag.Igag_data_collector(rsp="results_IMGT-1A")
col.fill_dataset()
# print(analyse.dataset)

# scatterplot of H area vs L area by species and Ag type
h_area = {}
l_area = {}
#for species in col.dataset.categories["species"]:
#    for ag_type in col.dataset.categories["ag_type"]:
#        key = (species, ag_type)
#        h_area[key] = []
#        l_area[key] = []

for entry in col.dataset.entries:
    key = (entry.categories["species"], entry.categories["ag_type"])
    if key not in h_area:
        h_area[key] = []
    if key not in l_area:
        l_area[key] = []
    h_area[key].append(entry.hierarchical_data["AgH"])
    l_area[key].append(entry.hierarchical_data["AgL"])

for key in h_area: # or l_area, same stuff
    fig = plt.figure(figsize=(14,11))
    prepare_scatterplot(h_area[key], l_area[key], 
                        "area of H chain", "area of L chain", 
                        "specie: %s, Ag type: %s" % key, fig)
    fig.savefig("%s_%s__area_h_vs_l_scatterplot.pdf" % key,
                type="pdf")
