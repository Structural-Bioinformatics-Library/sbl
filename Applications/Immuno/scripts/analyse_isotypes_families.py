#! /usr/bin/python
import igag_analysis as igag
import re
col = igag.Igag_data_collector()#rsp="results_IMGT-1A")
col.fill_dataset()

def get_isotype(ig_class):
    if "alpha" in ig_class.lower():
        return "A"
    elif "delta" in ig_class.lower():
        return "D"
    elif "gamma" in ig_class.lower():
        return "G"
    elif "mu" in ig_class.lower():
        return "M"
    elif "epsilon" in ig_class.lower():
        return "E"
    else: return "O"

def get_family(name):
    return re.match("^([^-/SD*]*).*$", name).group(1)

def to_list_sorted_by_key(d):
    l = [(k, d[k]) for k in d]
    return sorted(l, key=lambda x: x[0])

isotypes = []
vh_family = []
vl_family = []
for entry in col.dataset.entries:
    isotypes.append(get_isotype(entry.categories["class"]))
    vh_family.append(get_family(entry.categories["vh_gene"]))
    vl_family.append(get_family(entry.categories["vl_gene"]))

print("Isotypes:")
isotypes_counts = dict(zip(isotypes, map(isotypes.count, isotypes)))
for elt in to_list_sorted_by_key(isotypes_counts):
    print("    %s: %s" % elt)

print("VH families:")
vh_family_counts = dict(zip(vh_family, map(vh_family.count, vh_family)))
for elt in to_list_sorted_by_key(vh_family_counts):
    print("    %s: %s" % elt)

print("LH families:")
vl_family_counts = dict(zip(vl_family, map(vl_family.count, vl_family)))
for elt in to_list_sorted_by_key(vl_family_counts):
    print("    %s: %s" % elt)


