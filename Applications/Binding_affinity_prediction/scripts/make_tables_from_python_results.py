#!/usr/bin/python

import sys

def rnd(v):
    return round(100 * float(v), 2)

best_model_perfs = {}
fname_to_best = {}
best_to_fname = {}

# ordered_fnames = [
#     "all_error_based_results.txt",
#     "high_res_error_based_results.txt",
#     "r1_error_based_results.txt",
#     "r1_1_error_based_results.txt",
#     "r1_5_error_based_results.txt",
#     "int_error_based_results.txt",
#     "f1_error_based_results.txt",
#     "f1_5_error_based_results.txt"]

ordered_fnames = [
    "all_correlation_based_results.txt",
    "high_res_correlation_based_results.txt",
    "r1_correlation_based_results.txt",
    "r1_1_correlation_based_results.txt",
    "r1_5_correlation_based_results.txt",
    "int_correlation_based_results.txt",
    "f1_correlation_based_results.txt",
    "f1_5_correlation_based_results.txt"]


# first pass: get best model names
for fname in ordered_fnames:
    with open(fname) as fh:
        dummy = fh.readline()
        dummy = fh.readline()
        line = fh.readline()
        elts = line.strip().split(" ")
        bm = elts[0]
        best_model_perfs[bm] = {}
        fname_to_best[fname] = bm
        best_to_fname[bm] = fname

        
# second pass: get est model performances on all datasets
for fname in ordered_fnames:
    with open(fname) as fh:
        dummy = fh.readline()
        dummy = fh.readline()
        for line in fh:
            elts = line.strip().split(" ")
            if elts[0] in best_model_perfs:
                best_model_perfs[elts[0]][fname] = elts[1:]

                
sys.stdout.write(" & ".join(ordered_fnames) + r" \\" + "\n")
for fname in ordered_fnames:
    best_model = fname_to_best[fname]
    sys.stdout.write(best_model)
    for fname2 in ordered_fnames:
    # for elt in best_model_perfs[best_model][fname2]:
        sys.stdout.write(" & %s, %s, %s" %
                         (rnd(best_model_perfs[best_model][fname2][3]),
                          rnd(best_model_perfs[best_model][fname2][4]),
                          rnd(best_model_perfs[best_model][fname2][5])))
    sys.stdout.write(r" \\" + "\n")

    

