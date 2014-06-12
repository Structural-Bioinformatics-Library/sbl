#! /usr/bin/python
import igag_analysis as igag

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


isotypes = []
for entry in col.dataset.entries:
    isotypes.append(get_isotype(entry.categories["class"]))

counts = dict(zip(isotypes, map(isotypes.count, isotypes)))
print counts
