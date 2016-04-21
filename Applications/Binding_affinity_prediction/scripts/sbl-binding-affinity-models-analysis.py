#! /usr/bin/python
from __future__ import division

import sys
import os.path
import argparse

from operator import gt, ge, lt, le

import numpy as np
import matplotlib.pyplot as plt
from sklearn import linear_model, neighbors

from SBL import Combinations_of_variables_model_evaluation as covme
from SBL import Binding_affinity_utils as ba_utils


def write_results(analysis, prefix, name, feature_names):    
    last_best_rank = analysis.last_best_model_rank
    sorted_results = analysis.sorted_model_performances

    ofname = prefix + "_" + name + "_results.txt"
    with open(ofname, "w") as ofh:
        ofh.write("Last best model rank: %s\n" % last_best_rank)
        ofh.write("variables complexity overall_abs_error median_pearson_correlation p1.4 p2.8 p4.2 std_p1.4 std_p2.8 std_p4.2 abs_error_p_value correlation_p_value\n")
        for elt in sorted_results:
            variable_names = "+".join([feature_names[x] for x in elt["variable_indices"]])
            ofh.write("%s %s %s %s %s %s %s %s\n" % (variable_names,
                                                  elt["complexity"],
                                                  elt["overall_abs_error"],
                                                  elt["median_pearson_correlation"],
                                                  " ".join(str(x) for x in elt["median_predictions_by_order_of_magnitude"]),
                                                  " ".join(str(x) for x in elt["std_dev_predictions_by_order_of_magnitude"]),
                                                  elt["abs_error_p_value"],
                                                  elt["correlation_p_value"]))    

            
#i################################################################################
## Command-line

parser = argparse.ArgumentParser(description="Evaluate the performance of models for affinity prediction")

parser.add_argument("-f", "--data-file-path", dest="data_fpath", action="store", type=str,
                    help="Dataset for the affinity predictions", required=True)

parser.add_argument("-m", "--max-order", dest="max_order",
                    action="store", type=int,
                    help="Maximum order of the models considered",
                    required=True)

parser.add_argument("-a", "--matching-atoms-filter",
                    dest="matching_atoms_filter",
                    action="store", type=float, default=0.8,
                    metavar="filter",
                    help="Minimum number of atoms matched between bound and unbound form for a given entry")

parser.add_argument("-n", "--nb-process", dest="nb_jobs",
                    action="store", type=int, default=1,
                    help="Number of jobs to run")

parser.add_argument("-d", "--nb-folds", dest="nb_folds",
                    action="store", type=int, default=5,
                    help="Number of folds to be used by the cross-validation")

parser.add_argument("-r", "--nb-repeats", dest="nb_repeats",
                    action="store", type=int, default=1000,
                    help="Number of repeats of the cross-validation")

parser.add_argument("-p", "--nb-pval-permutations", dest="nb_pval_perms",
                    action="store", type=int, default=1000,
                    help="Number of permutations used to compute the p-value")

# parser.add_argument("-H", "--high-resolution-dataset", dest="high_res",
#                     action="store_true",
#                     help="Set to use the high-resolution complexes only")

parser.add_argument("-u", "--irmsd-upper-bound", dest="irmsd_upper_bound",
                    action="store", type=float, default=sys.float_info.max,
                    metavar="ub",
                    help="Upper bound on the IRMSD of a complex")

parser.add_argument("-l", "--irmsd-lower-bound", dest="irmsd_lower_bound",
                    action="store", type=float, default=0,
                    metavar="lb",
                    help="Lower bound on the IRMSD of a complex")

parser.add_argument("-i", "--inclusive-bounds", dest="inclusive_bounds",
                    action="store_true",
                    help="Use inclusive (<=, >=) bounds on the IRMSD of a complex")

parser.add_argument("-o", "--output-file-prefix", dest="output_file_prefix",
                    action="store",
                    help="Prefix of the files where the results are written",
                    default="analysis")

parser.add_argument("-k", "--knn", dest="knn_neighbors",
                    action="store", type=int, metavar="NB_NN",
                    help="Toggle KNN regression with NB_NN neighbors",
                    default=None)

args = parser.parse_args()


#i################################################################################
## Globals

# /user/smarille/home/projects/proj-research/simon-papers/trunk/affinity/results/new_results_all_merge_no-w-vorlume/data_vol.txt
# /user/smarille/home/projects/proj-research/simon-papers/trunk/affinity/results/data_generation/data_vol.txt

# PDB_WITH_LOWER_BOUND = ("1IQD", "1NSN", "1UUG")
# resolution > 2.5 \AA for both bound and unbound form with some
# complexes removed to match the dataset of  Erijsman et al.
# PDB_HIGH_RESOLUTION = ["1DQJ", "1E96", "1EWY", "1FQJ", "1GPW",
#                        "1HIA", "1IQD", "1JPS", "1JTG", "1KXQ",
#                        "1LFD", "1OPH", "1P2C", "1PPE", "1R0R",
#                        "1R6Q", "1US7", "1UUG", "1WEJ", "1Z0K",
#                        "2A9K", "2C0L", "2FJU", "2GOX", "2HLE",
#                        "2HQS", "2HRK", "2I25", "2MTA", "2OOB",
#                        "2PCC", "2PTC", "2SIC", "2SNI", "2UUY",
#                        "3BZD", "3SGB"]

ids_and_chains =  []
delta_g = []
features_list = []
irmsd_list = []

# reversed because we use these operators to *exclude* conmplexes, not
# to keep them
greater_than = gt if args.inclusive_bounds else ge
lesser_than = lt if args.inclusive_bounds else le


#i################################################################################
## Main

data_dir, fname = os.path.split(os.path.abspath(args.data_fpath))
db = ba_utils.prepare_PALSE_database(data_dir, fname)
entries = db.get_all_elements_from_database("entry")[0]

feature_names = []

first_entry = True
for entry in entries:
    pdb_id = entry.find("pdb_id").text
    # if args.high_res:
    #     if pdb_id.upper() not in PDB_HIGH_RESOLUTION:
    #         continue
    # if pdb_id.upper() in PDB_WITH_LOWER_BOUND:
    #     continue
    
    for elt in entry:
        elt_type = elt.get("type")
        if first_entry:
            if elt_type == "feature":
                feature_names.append(elt.tag)
        if elt_type == "dep_var":
            ## current_dg = float(entry.find("delta_g").text)
            current_dg = float(elt.text)
            delta_g.append(current_dg)
        # make sure we do not find a tag which was not found in the first
        # entry (forbidden, all entries should have the same tags)
        # print(elt_type != "feature")
        # print((elt_type == "feature" and elt.tag in feature_names))
        # print(elt_type, elt.tag)
        # print(feature_names)
        assert(elt_type != "feature" or (elt_type == "feature" and elt.tag in feature_names))

    current_features = []
    for feature_name in feature_names:
        current_features.append(float(entry.find(feature_name).text))
    features_list.append(current_features)

    # Only output for bound + unbound results
    prop_atoms_matched_elt = entry.find("prop_atoms_matched")
    if prop_atoms_matched_elt is not None:
        prop_atoms_matched = float(prop_atoms_matched_elt.text)
        if prop_atoms_matched < args.matching_atoms_filter:
            continue

    # irmsd may not be found in every dataset
    irmsd_elt = entry.find("irmsd")
    if irmsd_elt is not None:
        irmsd = float(irmsd_elt.text)
        irmsd_list.append(irmsd)
        if lesser_than(irmsd, args.irmsd_lower_bound) or \
           greater_than(irmsd, args.irmsd_upper_bound):
            continue
    first_entry = False
    
features_array = np.array(features_list)
affinity_array = np.array(delta_g)

print("Number of entries in dataset: %s" % len(features_list))

if args.knn_neighbors is not None:
    print("Regressor: KNN with %s neighbors" % args.knn_neighbors)
    regressor = neighbors.KNeighborsRegressor(args.knn_neighbors, weights="uniform")
else:
    print("Regressor: linear least-squares")
    regressor = linear_model.LinearRegression()
    
per_model_analysis = covme.Per_model_default_analysis(
    estimator=regressor,
    X=features_array,
    y=affinity_array,
    nb_folds=args.nb_folds,
    nb_pval_permutations=args.nb_pval_perms)

model_eval = covme.Combinations_of_variables_model_evaluation(estimator=regressor,
                                                              X=features_array,
                                                              y=affinity_array,
                                                              max_order=args.max_order,
                                                              per_model_analysis=per_model_analysis,
                                                              nb_folds=args.nb_folds,
                                                              nb_repeats=args.nb_repeats,
                                                              nb_process=args.nb_jobs)
results = model_eval.evaluate_models()

error_based_overall_analysis = covme.Overall_default_anaysis(results, 0.01, "overall_abs_error", "model_abs_error_per_repeat", False)
write_results(error_based_overall_analysis, args.output_file_prefix, "error_based", feature_names)
correlation_based_overall_analysis = covme.Overall_default_anaysis(results, 0.01, "median_pearson_correlation", "pearson_correlation_per_repeat", True)
write_results(correlation_based_overall_analysis, args.output_file_prefix, "correlation_based", feature_names)


## sm: not sure wether to keep this

#i################################################################################
# Plot of error versus iRMSD for the best (correlation-wise) model

if irmsd_list:
    fig = plt.figure()
    ax = fig.add_subplot(1,1,1)
    errors = correlation_based_overall_analysis.sorted_model_performances[0]["model_error_per_sample"],
    names = "+".join([feature_names[x] for x in correlation_based_overall_analysis.sorted_model_performances[0]["variable_indices"]])
    max_x = np.ceil(max(irmsd_list)) 
    ax.set_xlim((0, max_x))
    ax.plot((0, max_x), (1.4, 1.4),  "k--")
    ax.plot((0, max_x), (2.8, 2.8),  "k-.")
    ax.plot((0, max_x), (4.2, 4.2),  "k:")
    ax.plot((0, max_x), (-1.4, -1.4),  "k--")
    ax.plot((0, max_x), (-2.8, -2.8),  "k-.")
    ax.plot((0, max_x), (-4.2, -4.2),  "k:")
    ax.scatter(irmsd_list, errors, clip_on=False, lw=1, s=2, c="b")
    ax.set_xlabel("IRMSD in $\AA$")
    ax.set_ylabel("Median error per complex (kCal/mol)")
    ax.set_title(names)
    fig.tight_layout()
    fig.savefig("%s_irmsd_vs_error.pdf" % args.output_file_prefix, type="pdf")
    plt.close(fig)



