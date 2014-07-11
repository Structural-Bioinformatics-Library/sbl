#! /usr/bin/python
import igag_analysis as igag
import re
col = igag.Igag_data_collector()#rsp="results_IMGT-1A")
col.fill_dataset()
if (len(col.dataset.entries) == 0):
    sys.exit("No files found")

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

print("Number of complexes: %s" % len(col.dataset.entries))
#print("hcdr1, hcdr2, hcdr3, lcdr1, lcdr2, lcdr3, ligand")
for entry in col.dataset.entries:
    isotypes.append(get_isotype(entry.categories["class"]))
    vh_family.append(get_family(entry.categories["vh_gene"]))
    vl_family.append(get_family(entry.categories["vl_gene"]))

    """
    print("%s %s %s %s %s %s %s" % \
          (entry.global_data["hcdr1_length"],
           entry.global_data["hcdr2_length"],
           entry.global_data["hcdr3_length"],
           entry.global_data["lcdr1_length"],
           entry.global_data["lcdr2_length"],
           entry.global_data["lcdr3_length"],
           entry.categories["ag_type"]))
    
    print("%s %s %s %s %s %s %s" % \
          (entry.hierarchical_data_area["AgH_CDR1"],
           entry.hierarchical_data_area["AgH_CDR2"],
           entry.hierarchical_data_area["AgH_CDR3"],
           entry.hierarchical_data_area["AgL_CDR1"],
           entry.hierarchical_data_area["AgL_CDR2"],
           entry.hierarchical_data_area["AgL_CDR3"],
           entry.categories["ag_type"]))
    """

print("")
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

