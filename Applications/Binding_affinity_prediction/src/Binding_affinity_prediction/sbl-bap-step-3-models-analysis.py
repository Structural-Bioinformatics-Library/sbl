#\sbl_add_program_to_Applications{sbl-bap-step-3-models-analysis.py, Builds, evaluates and ranks statistical models from a set of variables. , Binding_affinity_prediction}


#! /usr/bin/python
from __future__ import division

import sys
import os.path
import optparse
import math

# DEBUG
# import warnings
# warnings.simplefilter("error")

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

def write_all_predictions(predictions, fname_prefix, var_names):
        fname = "%srepeated_xval__var_%s__predictions.txt" % (fname_prefix + "_",
                                                              "-".join(var_names))
        nb_variables = len(var_names)
        with open(fname, "w") as fh:
            fh.write("# ")
            if var_names == []:
                fh.write(" ".join(map(str, range(nb_variables))))
            else:
                fh.write(" ".join(var_names))
            fh.write("\n")
            fh.write("\n# Prediction per sample (row) and repeats (columns)):\n")
            for sample in predictions:
                for rep in sample:
                    fh.write(str(rep) + " ")
                fh.write("\n")
            # fh.write("\n# Median prediction per sample:\n")
            # median_predictions = np.median(predictions, axis=1)

def write_and_plot_best_models_predictions(overall_analysis,
                                           regressor, features_array,
                                           affinity_array, nb_folds,
                                           nb_repeats, fname_prefix,
                                           var_names):

    nb_subplots = overall_analysis.last_best_model_rank + 1
    subfig_dims = (math.ceil(math.sqrt(nb_subplots)), round(math.sqrt(nb_subplots)))
    fig = plt.figure(figsize=(7 * subfig_dims[1], 5 * subfig_dims[0]))

    rcv = covme.Repeated_cross_validation(regressor,
                                          nb_folds,
                                          nb_repeats)

    for rank in range(overall_analysis.last_best_model_rank + 1):
        fname_rep_prefix = "%s_rank_%s" % (fname_prefix, rank)
        best_model_var_indices = overall_analysis.sorted_model_performances[rank]["variable_indices"]
        predictions = rcv.run( features_array[:, best_model_var_indices],
                               affinity_array)
        write_all_predictions(predictions, fname_rep_prefix,
                              [var_names[i] for i in best_model_var_indices])

        median_predictions = np.median(predictions, axis=1)
        ax = fig.add_subplot(subfig_dims[0], subfig_dims[1], rank + 1)
        ax.scatter(affinity_array, median_predictions, clip_on=False, lw=1, s=2, c="b")
        ax.set_xlabel("Experimental value")
        ax.set_ylabel("Prediction")
        ax.set_title("Rank: %s" % rank)

    fig.tight_layout()
    fig.savefig(fname_prefix + "_prediction_scatterplot.pdf", type="pdf")
    plt.close(fig)

    
def print_best_models_pvalues(overall_analysis, regressor, perf_measure,
                              comparison_operator, features_array,
                              affinity_array, perf_name, nb_folds,
                              nb_pval_permutations, var_names):
    rcv = covme.Repeated_cross_validation(regressor, nb_folds, 1)
    pval_computation = covme.Permutation_pvalue(rcv.run,
                                                perf_measure,
                                                comparison_operator,
                                                nb_pval_permutations)
    print("Best models_p-values:")
    for rank in range(overall_analysis.last_best_model_rank + 1):
        best_model_var_indices = overall_analysis.sorted_model_performances[rank]["variable_indices"]
        pval = pval_computation.run(features_array[:, best_model_var_indices], affinity_array,
                                    overall_analysis.sorted_model_performances[rank][perf_name])
        print("%s: %s" % (" + ".join([var_names[i] for i in best_model_var_indices]), pval))


#i################################################################################
## Command-line

parser = optparse.OptionParser(description="Evaluate the performance of models for affinity prediction")

group_inputs = optparse.OptionGroup(parser, "Input Data")
group_inputs.add_option("-f", "--data-file-path", dest="data_fpath", action="store", type=str,
                  help="Dataset for the affinity predictions")
parser.add_option_group(group_inputs)

group_filters = optparse.OptionGroup(parser, "Input Filters")
group_filters.add_option("-s", "--filter-file-path",
                         dest="filter_file_path",
                         action="store", type=str,
                         metavar="filter_file_path",
                         help="Path to the file containing the allowed bounds on each variable.")
group_filters.add_option("-i", "--inclusive-bounds", dest="inclusive_bounds",
                         action="store_true",
                         help="Use inclusive (<=, >=) bounds on the variables filtering")

# group_filters.add_option("-a", "--matching-atoms-filter",
#                          dest="matching_atoms_filter",
#                          action="store", type=float, default=0.8,
#                          metavar="filter",
#                          help="Minimum number of atoms matched between bound and unbound form for a given entry")
# group_filters.add_option("-u", "--irmsd-upper-bound", dest="irmsd_upper_bound",
#                          action="store", type=float, default=sys.float_info.max,
#                          metavar="ub",
#                          help="Upper bound on the IRMSD of a complex")
# group_filters.add_option("-l", "--irmsd-lower-bound", dest="irmsd_lower_bound",
#                          action="store", type=float, default=0,
#                          metavar="lb",
#                          help="Lower bound on the IRMSD of a complex")
# group_filters.add_option("-i", "--inclusive-bounds", dest="inclusive_bounds",
#                          action="store_true",
#                          help="Use inclusive (<=, >=) bounds on the IRMSD of a complex")
parser.add_option_group(group_filters)

group_outputs = optparse.OptionGroup(parser, "Output Data") 
group_outputs.add_option("-o", "--output-file-prefix", dest="output_file_prefix",
                         action="store",
                         help="Prefix of the files where the results are written",
                         default="analysis")
parser.add_option_group(group_outputs)

#Model generation Algo parameter
group_comp = optparse.OptionGroup(parser, "Computation Parameters") 
group_comp.add_option("-n", "--nb-process", dest="nb_jobs",
                      action="store", type=int, default=1,
                      help="Number of jobs to run")
parser.add_option_group(group_comp)

group_models = optparse.OptionGroup(parser, "Model Parameters") 
group_models.add_option("-m", "--max-order", dest="max_order",
                        action="store", type=int,
                        help="Maximum order of the models considered")
group_models.add_option("-k", "--knn", dest="knn_neighbors",
                        action="store", type=int, metavar="NB_NN",
                        help="Toggle KNN regression with NB_NN neighbors",
                        default=None)
parser.add_option_group(group_models)

group_eval = optparse.OptionGroup(parser, "Evaluation Parameters") 
group_eval.add_option("-d", "--nb-folds", dest="nb_folds",
                      action="store", type=int, default=5,
                      help="Number of folds to be used by the cross-validation")
group_eval.add_option("-r", "--nb-repeats", dest="nb_repeats",
                      action="store", type=int, default=1000,
                      help="Number of repeats of the cross-validation")
group_eval.add_option("-p", "--nb-pval-permutations", dest="nb_pval_perms",
                      action="store", type=int, default=1000,
                      help="Number of permutations used to compute the p-value")
parser.add_option_group(group_eval)



(options, args) = parser.parse_args()

if not options.data_fpath:
    parser.error("option -f/--data-file-path is required")
if not options.max_order:
    parser.error("option -m/--max-order is required")
    

#i################################################################################
## Globals

ids_and_chains =  []
delta_g = []
features_list = []
irmsd_list = []

# reversed because we use these operators to *exclude* conmplexes, not
# to keep them
# greater_than = gt if options.inclusive_bounds else ge
# lesser_than = lt if options.inclusive_bounds else le


#i################################################################################
## Main

data_dir, fname = os.path.split(os.path.abspath(options.data_fpath))
db = ba_utils.prepare_PALSE_database(data_dir, fname)
entries = db.get_all_elements_from_database("entry")[0]

data_filter = ba_utils.Bounds_data_filter(options.filter_file_path, options.inclusive_bounds)

feature_names = []

first_entry = True
for entry in entries:
    # Only output for bound + unbound results
    prop_atoms_matched_elt = entry.find("prop_atoms_matched")
    if prop_atoms_matched_elt is not None:
        prop_atoms_matched = float(prop_atoms_matched_elt.text)
        # if prop_atoms_matched < options.matching_atoms_filter:
        # DEBUG
        # print("PAM: %s" % prop_atoms_matched)
        if data_filter.is_filtered_out_var("prop_atoms_matched", prop_atoms_matched):
            # DEBUG
            # print("Filtered out")
            continue

    # irmsd may not be found in every dataset
    irmsd_elt = entry.find("irmsd")
    if irmsd_elt is not None:
        irmsd = float(irmsd_elt.text)
        # if lesser_than(irmsd, options.irmsd_lower_bound) or \
        #    greater_than(irmsd, options.irmsd_upper_bound):
        # DEBUG
        # print("IRMSD: %s" % irmsd)        
        if data_filter.is_filtered_out_var("irmsd", irmsd):
            # DEBUG
            # print("Filtered out")
            continue
        irmsd_list.append(irmsd)
    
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
        assert(elt_type != "feature" or (elt_type == "feature" and elt.tag in feature_names))

    current_features = []
    for feature_name in feature_names:
        current_features.append(float(entry.find(feature_name).text))
    features_list.append(current_features)
    first_entry = False
    
features_array = np.array(features_list)
affinity_array = np.array(delta_g)

print("Number of entries in dataset: %s" % len(features_list))

if options.knn_neighbors is not None:
    print("Regressor: KNN with %s neighbors" % options.knn_neighbors)
    regressor = neighbors.KNeighborsRegressor(options.knn_neighbors, weights="uniform")
else:
    print("Regressor: linear least-squares")
    regressor = linear_model.LinearRegression()
    
per_model_analysis = covme.Per_model_binding_affinity_analysis(
    estimator=regressor,
    X=features_array,
    y=affinity_array,
    nb_folds=options.nb_folds,
    nb_pval_permutations=options.nb_pval_perms)

model_eval = covme.Combinations_of_variables_model_evaluation(estimator=regressor,
                                                              X=features_array,
                                                              y=affinity_array,
                                                              max_order=options.max_order,
                                                              per_model_analysis=per_model_analysis,
                                                              nb_folds=options.nb_folds,
                                                              nb_repeats=options.nb_repeats,
                                                              nb_process=options.nb_jobs)
results = model_eval.evaluate_models()

error_based_overall_analysis = covme.Overall_default_anaysis(results, 0.01, "overall_abs_error", "model_abs_error_per_repeat", False)
write_results(error_based_overall_analysis, options.output_file_prefix, "error_based", feature_names)
correlation_based_overall_analysis = covme.Overall_default_anaysis(results, 0.01, "median_pearson_correlation", "pearson_correlation_per_repeat", True)
write_results(correlation_based_overall_analysis, options.output_file_prefix, "correlation_based", feature_names)


#i################################################################################
## some stats over the best model(s)


write_and_plot_best_models_predictions(error_based_overall_analysis,
                                       regressor, features_array,
                                       affinity_array, options.nb_folds,
                                       options.nb_repeats,
                                       options.output_file_prefix + "_error_based_model",
                                       feature_names)
print_best_models_pvalues(error_based_overall_analysis,
                          regressor,
                          ba_utils.median_abs_difference, ge,
                          features_array,
                          affinity_array,
                          "overall_abs_error",
                          options.nb_folds,
                          options.nb_pval_perms,
                          feature_names)

write_and_plot_best_models_predictions(correlation_based_overall_analysis,
                                       regressor, features_array,
                                       affinity_array, options.nb_folds,
                                       options.nb_repeats,
                                       options.output_file_prefix + "_correlation_based_model",
                                       feature_names)
print_best_models_pvalues(correlation_based_overall_analysis,
                          regressor,
                          ba_utils.pearson_correlation, le,
                          features_array,
                          affinity_array,
                          "median_pearson_correlation",
                          options.nb_folds,
                          options.nb_pval_perms,
                          feature_names)


    
#i################################################################################
# Plot of error versus iRMSD for the best (correlation-wise) model

if irmsd_list:
    fig = plt.figure()
    ax = fig.add_subplot(1,1,1)
    errors = correlation_based_overall_analysis.sorted_model_performances[0]["model_error_per_sample"]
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
    fig.savefig("%s_irmsd_vs_error.pdf" % options.output_file_prefix, type="pdf")
    plt.close(fig)



