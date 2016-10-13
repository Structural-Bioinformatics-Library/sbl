from __future__ import division

import sys
from itertools import combinations
from operator import ge, le

from numpy import array, ndarray, random, median, empty, ravel, abs, hsplit, floor, ceil, copy, std
from scipy import stats, misc
from sklearn import cross_validation

import multiprocessing as mp
import Binding_affinity_utils

class Repeated_cross_validation(object):
    def __init__(self, estimator, X, y,
                 nb_folds=10,
                 nb_repeats=100):
        self._estimator = estimator
        self._X = X
        self._y = y
        self._nb_samples = self._X.shape[0]
        self._nb_variables =  self._X.shape[1]
        self._nb_folds = nb_folds
        self._nb_repeats = nb_repeats
        
    # Returns the predictions of repeated cross-validation in a 2D
    # array with samples as rows and repeats as columns.
    def run(self):
        loo_cv = self._nb_folds == self._nb_samples
        # no randomness is involved in leave-one-out
        if loo_cv:
            repeats = 1
        # samples in row, repetitions in columns
        predictions = ndarray(shape=(self._nb_samples, self._nb_repeats))         
        for i in xrange(self._nb_repeats):
            if loo_cv:
                cv_generator = cross_validation.LeaveOneOut(self._nb_samples)
            else:
                cv_generator = cross_validation.KFold(self._nb_samples, self._nb_folds, shuffle=True)
            tmp = cross_validation.cross_val_predict(self._estimator, self._X,
                                                     self._y, cv=cv_generator)
            predictions[:, i] = tmp
        return predictions


## \sbl_add_package_main_class{Binding_affinity_prediction, Combinations_of_variables_model_evaluation,
## Builds\, evaluates and ranks statistical models from a set of variables. ,
##
## \details Given an estimator (linear regression\, knn classifier\, ...) and a
##     dataset consisting of features or dependent variables and a
##     response or dependent variable\, this class does three things:
##
##    -- 1) Generate all combinations of independent variables up to a
##          certain size.
##
##    -- 2) Reports the predictions obtained through multiple rounds of
##          cross-validation.
##
##    -- 3) Reports statistics about predictions for every combination of
##          variables using a provided custom class.
## }
class Combinations_of_variables_model_evaluation(object):
    # estimator: an object with fit() and predict() methods.
    #
    # X: 2D array representing the data with smaple as rows and
    #    features or independent variables.
    # 
    # y: 1D array representing the response or dependent variable.
    #
    # max_order: maximum number of variables to be included in a
    #            model.
    #
    # per_model_analysis: An object used to compute various
    #                     statistics on the predictions of a given
    #                     model. It should have a method run() taking
    #                     two parameters: a tuple containing the
    #                     indexes of variables used by the model, and
    #                     a 2D array containing the predictions: one
    #                     row per sample and one column per repeat.
    #
    # nb_folds: the number of folds to be used during cross-validation
    #
    # nb_repeats: how many repetition of the cross-validation
    #            procedure should be performed.
    #
    # nb_pval_permutations: how many permutation of the dependent
    #                      variable should be performed when
    #                      computing the permutaiton p-value.
    #
    # nb_process: number of processes which can be spawned.
    #
    def __init__(self, estimator, X, y, max_order,
                 per_model_analysis,
                 nb_folds=10,
                 nb_repeats=100,
                 nb_pval_permutations=0,
                 nb_process=1):
        self._estimator = estimator
        self._X = X
        self._nb_samples = self._X.shape[0]
        self._nb_variables =  self._X.shape[1]
        self._y = y
        assert(self._nb_samples == len(self._y))
        self._max_order = min(max_order, self._nb_variables)
        self._per_model_analysis = per_model_analysis
        self._nb_folds = nb_folds
        self._nb_repeats = nb_repeats
        self._nb_pval_permutations = nb_pval_permutations
        self._nb_process = nb_process
        # Sum_{k=1}^{max_order} (nb_variable choose k)
        self._nb_models = int(sum([misc.comb(self._nb_variables, i) for i in xrange(1, self._max_order + 1)]))

    # # Returns the predictions of repeated cross-validation in a 2D
    # # array with samples as rows and repeats as columns.
    # def _repeated_cross_val_predict(self, variable_indices):
    #     loo_cv = self._nb_folds == self._nb_samples
    #     # no randomness is involved in leave-one-out
    #     if loo_cv:
    #         repeats = 1
    #     # samples in row, repetitions in columns
    #     predictions = ndarray(shape=(self._nb_samples, self._nb_repeats))         
    #     for i in xrange(self._nb_repeats):
    #         if loo_cv:
    #             cv_generator = cross_validation.LeaveOneOut(self._nb_samples)
    #         else:
    #             cv_generator = cross_validation.KFold(self._nb_samples, self._nb_folds, shuffle=True)
    #         tmp = cross_validation.cross_val_predict(self._estimator, self._X[:, variable_indices],
    #                                                  self._y, cv=cv_generator)
    #         predictions[:, i] = tmp
    #     return predictions

    # Runs the cross-validation and the analysis of the
    # cross-validated predictions on a single model
    def _evaluate_one_model(self, var_indices):
        X_var = self._X[:, var_indices]
        rcv = Repeated_cross_validation(self._estimator,
                                        X_var, self._y,
                                        self._nb_folds,
                                        self._nb_repeats)
        predictions = rcv.run()
        return self._per_model_analysis.run(var_indices, predictions)

    # Generates the combinations of variables and runs the analysis
    # on each of them using multiple processes
    def evaluate_models(self):
        var_indices = [var_indices for order in range(1, self._max_order + 1) \
                       for var_indices in combinations(xrange(self._nb_variables), order)]
        #
        if self._nb_process == 1:
            results = map(self._evaluate_one_model, var_indices)
        else:
            pool = mp.Pool(self._nb_process)
            results = pool.map(self._evaluate_one_model, var_indices)
        # DEBUG for profiling
        # results = map(self._evaluate_one_model, var_indices)
        #
        return results

## \sbl_add_package_internal_class{Binding_affinity_prediction, 
##
## \class Overall_default_anaysis
##
## \brief Overall analysis provided in our paper. 
##
## \details  Sorting and selection of
##   the best models which cannot be distinguished from each other
##   according to the provided criterion.
## }
class Overall_default_anaysis(object):

    # model_performances: list of dictionaries, one per model, each
    #                     containing at least a criterion for sorting
    #                     (e.g. overall error, correlation, ...)  and
    #                     the performance for each repeat.
    #
    # model_selection_pval_cutoff: p-value cutoff for the
    #                              Kruskal-Wallis test used in the
    #                              model selection process. A higher
    #                              value will result in a finer
    #                              selection: less models will be
    #                              considered equally good.
    #
    # sorting_criterion: the key from model_performances to access
    #                    the value from which the models will be
    #                    sorted.
    #
    # per_repeat_performance: the key from model_performances to
    #                         access the performance per repat of a
    #                         model
    #
    # reverse_criteria: True if the best model has the largest
    #                   performance value (e.g. correlation), False
    #                   if it has the smallest (e.g. error).
    #
    def __init__(self, model_performances, model_selection_pval_cutoff,
                 sorting_criterion, per_repeat_performance, reverse_criterion):
        self._sorted_model_performances = sorted(model_performances, key=lambda x: x[sorting_criterion],
                                                 reverse=reverse_criterion)
        self._model_selection_pval_cutoff = model_selection_pval_cutoff
        self._nb_models = len(self._sorted_model_performances)
        #
        models_per_repeat_perfs = [x[per_repeat_performance] for x in self._sorted_model_performances]
        self._last_best_model_rank = self._best_models_selection(models_per_repeat_perfs)
         
    # Subset of best, statistically similar models.
    #
    # Assume several models have been evaluated multiple times, each
    # evaluation yielding a score. Assume they were sorted by their
    # median score so that the best model has rank (index) 0. This
    # function returns the lowest rank of the model which is not
    # significantly worse than the best ones. For instance, 3 means that
    # models with ranks 0,1,2,3 equally well. However, the model of rank
    # 4 performs significantly worse at the selected significance level.
    #
    # The algorithm must be given a 2D array where columns correspond to
    # evaluations and rows to models. The entries are the scores, and the
    # rows are ordered by their median scores from best to worst
    # (depending on the evaluation metric). The current subset is defined
    # by columns in the range [1, last_index]. At each step, a
    # Kruskal-Wallis test is performed on the current subset. If the
    # null hypothesis is rejected, it means that one column has a
    # significantly different distribution of scores. The current subset
    # is therefore shrinked by half to keep better models (remember they
    # are sorted). In case the null hypothesis is not rejected, the
    # current subset is expanded by half of its size, and the last bound
    # is storedin previous_last_index, so that values of last_index
    # smaller than previous_last_index are not subsequently tested. The
    # algorithm finishes either when all column cannot be distinguished
    # from the start, when last_index = 0 (the first model is
    # significantly better than all the others) or when
    # previous_last_index = last_index (the sequence of shrinking /
    # expands has converged) The number of calls to
    # stats.mstats.kruskalwallis() is therefore O(n) for n models.
    def _best_models_selection(self, models_per_repeat_perfs):
        if len(models_per_repeat_perfs[0]) <= 1:
            return None
        # keeps track of the last index of last_rank before the interval must be
        # expanded
        previous_last_rank = 0
        # rank to be returned
        last_rank = self._nb_models - 1
        while True:
            perf = models_per_repeat_perfs[0:(last_rank + 1)]
            pval = stats.mstats.kruskalwallis(perf)[1]
            #
            if pval < self._model_selection_pval_cutoff:
                # distrib significantly differ. Shrink the interval by half its
                # size.
                last_rank = last_rank - int(ceil( (last_rank - previous_last_rank) / 2))
            else:
                # paranoid sanity check
                assert(previous_last_rank <= last_rank)
                # distribs are similar, expand the interval by half of its size
                # store the last rank in <a> because we know that for a lower
                # rank, the distribution differ
                tmp = previous_last_rank
                previous_last_rank = last_rank
                last_rank = last_rank + int(floor( (last_rank - tmp) / 2))
            #
            if last_rank >= self._nb_models:
                # simlar distribs from the start
                return (self._nb_models - 1)
            #
            if last_rank == 0:
                # only one remains (after shrinking)
                return last_rank
            #            
            if previous_last_rank == last_rank:
                # the shrinking / expanding process has converged
                if pval >= self._model_selection_pval_cutoff:
                    # the final pivot is part of the similar distribs
                    return last_rank
                else :
                    # paranoid sanity check
                    assert(last_rank > 0)
                    # the final pivot is part of the outliers
                    return (last_rank - 1)
        # must never happen
        assert(False)
        
    @property
    def sorted_model_performances(self):
        return self._sorted_model_performances

    @property
    def last_best_model_rank(self):
        return self._last_best_model_rank
        
        
## \sbl_add_package_internal_class{Binding_affinity_prediction, 
##
## \class Per_model_default_analysis
##
## \brief Analysis for each model provided in our paper.
##
## \details The following things are computed:
##       -- overall absolute error and correlation
##                               
##       -- absolute error per repeat and per sample
##                                
##       -- error per sample
##                                
##       -- p-values for both error and correlation
## }

class Per_model_default_analysis(object):

    # estimator: an object with fit() and predict() methods.
    #
    # X: 2D array representing the data with smaple as rows and
    #    features or independent variables.
    # 
    # y: 1D array representing the response or dependent variable.
    #
    # nb_folds: the number of folds to be used during cross-validation
    #
    # nb_pval_permutations: how many permutation of the dependent
    #                      variable should be performed when
    #                      computing the permutaiton p-value.
    #
    def __init__(self, estimator,
                 X, y, 
                 nb_folds=5,
                 nb_pval_permutations=1000):
        self._estimator = estimator
        self._X = X
        self._nb_samples = self._X.shape[0]
        self._y = y
        self._nb_folds = nb_folds
        self._nb_pval_permutations = nb_pval_permutations
        #
        self._variable_indices = None
        self._predictions = None
        self._nb_repeats = None
        #
        # DEBUG
        # print(self._y)
        # print(self._predictions)

    # variable_indices: list of indices of variables that shall be
    # used by the model for the p-calue computation
    #
    # predictions: results from the repeated cross-validation
    # procedure. 2D matrix with samples as rows and repeats as
    # columns.
    #
    def run(self, variable_indices, predictions):
        self._variable_indices = variable_indices
        self._predictions = predictions
        nb_samples_pred = predictions.shape[0]
        assert(self._nb_samples == nb_samples_pred)
        assert(nb_samples_pred == len(self._y))
        self._nb_repeats = predictions.shape[1]

        model_abs_error_per_sample = \
                self._performance_per_dimension(0, self._median_abs_difference)
        model_error_per_sample = \
                self._performance_per_dimension(0, lambda pred,truth: median(pred - truth))
        model_abs_error_per_repeat = \
                self._performance_per_dimension(1, self._median_abs_difference)
        overall_abs_error = median(model_abs_error_per_sample)
        #
        pearson_correlation_per_repeat = self._performance_per_dimension(1, self._pearson_correlation)
        median_pearson_correlation = median(pearson_correlation_per_repeat)
        #
        abs_error_p_value = self._compute_pvalue(overall_abs_error, self._median_abs_difference, ge)
        correlation_p_value = self._compute_pvalue(median_pearson_correlation, self._pearson_correlation, le)
        #
        return {"variable_indices"                          : self._variable_indices,
                "complexity"                                : len(self._variable_indices),
                "model_abs_error_per_sample"                : model_abs_error_per_sample,
                "model_error_per_sample"                    : model_error_per_sample,
                "model_abs_error_per_repeat"                : model_abs_error_per_repeat,
                "overall_abs_error"                         : overall_abs_error,
                "pearson_correlation_per_repeat"            : pearson_correlation_per_repeat,
                "median_pearson_correlation"                : median_pearson_correlation,
                "abs_error_p_value"                         : abs_error_p_value,
                "correlation_p_value"                       : correlation_p_value}

    # prediction: float
    # truth: float
    def _abs_difference(self, prediction, truth):
        return abs(prediction - truth)
                 
    # predictions: 1D vector.
    # truth: can be a number or another 1D array
    def _median_abs_difference(self, predictions, truth):
        return median(self._abs_difference(predictions, truth))

    # Wrapper to get only the correlation coefficient without
    # p-value.
    def _pearson_correlation(self, prediction, ground_truth):
        return stats.pearsonr(prediction, ground_truth)[0]
    
    # dimension: if 0, the measure will be computed on the rows of
    #            the prediction matrix, i.e it will yield one value
    #            per sample. If 1, it will be computed on the
    #            columns, yielding one value per repeat. NB: it does
    #            not make any sense to compute a correlation
    #            coefficient by rows because their is only one true
    #            value for all repeats. It should be computd by
    #            repeat.
    #
    # measure: the measure of performance to be used. For isntance
    #          median absolute diffence, root mean squared error,
    #          correlation coefficient, ...
    #
    def _performance_per_dimension(self, dimension, measure):
        assert(dimension == 0 or dimension == 1)
        perfs = empty(self._nb_samples if dimension == 0 else self._nb_repeats)
        if dimension == 0:
            for i in xrange(self._nb_samples):
                perfs[i] = measure(self._predictions[i, :], self._y[i])
        else:
            for i in xrange(self._nb_repeats):
                perfs[i] = measure(self._predictions[:, i], self._y)
        return perfs
    
    # Returns the permutation p-value of a model.
    # If perf value is an error (lower means better),
    # comparison_operator must be >= aka ge. If it represent a
    # score (higher means better, e.g. correlation)
    # comparison_operator must be <= aka le.
    def _compute_pvalue(self, overall_perf, measure, comparison_operator = ge):
        if self._nb_pval_permutations == 0:
            return None
        null_distrib = empty(self._nb_pval_permutations)
        perm_y = copy(self._y[:])
        for i in xrange(self._nb_pval_permutations):
            random.shuffle(perm_y)
            predictions = cross_validation.cross_val_predict(self._estimator, self._X,
                                                             perm_y, cv=self._nb_folds)
            null_distrib[i] = measure(predictions, self._y)
        return (sum(comparison_operator(overall_perf, null_distrib)) + 1) / (self._nb_pval_permutations + 1)
   
 
## \sbl_add_package_internal_class{Binding_affinity_prediction, 
##
## \class Per_model_binding_affinity_analysis
##
## \brief Analysis for each model provided in our paper.
##
## \details The following things are computed:
##       -- overall absolute error and correlation
##                               
##       -- absolute error per repeat and per sample
##                                
##       -- error per sample
##                                
##       -- p-values for both error and correlation
##                                
##       -- proportion of samples predicted with errors below 1\, 2 and 3
##          orders of magnitude respectively.
## }


class Per_model_binding_affinity_analysis(Per_model_default_analysis):

    dg_to_kd_orders_of_magnitude = [1.4, 2.8, 4.2]
    
    # estimator: an object with fit() and predict() methods.
    #
    # X: 2D array representing the data with smaple as rows and
    #    features or independent variables.
    # 
    # y: 1D array representing the response or dependent variable.
    #
    # nb_folds: the number of folds to be used during cross-validation
    #
    # nb_pval_permutations: how many permutation of the dependent
    #                      variable should be performed when
    #                      computing the permutaiton p-value.
    #
    def __init__(self, estimator,
                 X, y, 
                 nb_folds=5,
                 nb_pval_permutations=1000):
        super(Per_model_binding_affinity_analysis, self).__init__(estimator,
                                                                  X, y, 
                                                                  nb_folds=nb_folds,
                                                                  nb_pval_permutations=nb_pval_permutations)

    # variable_indices: list of indices of variables that shall be
    # used by the model for the p-calue computation
    #
    # predictions: results from the repeated cross-validation
    # procedure. 2D matrix with samples as rows and repeats as
    # columns.
    #
    def run(self, variable_indices, predictions):
        self._variable_indices = variable_indices
        self._predictions = predictions
        nb_samples_pred = predictions.shape[0]
        assert(self._nb_samples == nb_samples_pred)
        assert(nb_samples_pred == len(self._y))
        self._nb_repeats = predictions.shape[1]

        model_abs_error_per_sample = \
                self._performance_per_dimension(0, self._median_abs_difference)
        model_error_per_sample = \
                self._performance_per_dimension(0, lambda pred,truth: median(pred - truth))
        model_abs_error_per_repeat = \
                self._performance_per_dimension(1, self._median_abs_difference)
        overall_abs_error = median(model_abs_error_per_sample)
        #
        pearson_correlation_per_repeat = self._performance_per_dimension(1, self._pearson_correlation)
        median_pearson_correlation = median(pearson_correlation_per_repeat)
        #
        abs_error_p_value = self._compute_pvalue(overall_abs_error, self._median_abs_difference, ge)
        correlation_p_value = self._compute_pvalue(median_pearson_correlation, self._pearson_correlation, le)
        median_predictions_proportions_by_order_of_magnitude, std_dev_predictions_proportions_by_order_of_magnitude = self._predictions_oder_of_magnitude(predictions)
        #
        return {"variable_indices"                          : self._variable_indices,
                "complexity"                                : len(self._variable_indices),
                "model_abs_error_per_sample"                : model_abs_error_per_sample,
                "model_error_per_sample"                    : model_error_per_sample,
                "model_abs_error_per_repeat"                : model_abs_error_per_repeat,
                "overall_abs_error"                         : overall_abs_error,
                "pearson_correlation_per_repeat"            : pearson_correlation_per_repeat,
                "median_pearson_correlation"                : median_pearson_correlation,
                "abs_error_p_value"                         : abs_error_p_value,
                "correlation_p_value"                       : correlation_p_value,
                "median_predictions_by_order_of_magnitude"  : median_predictions_proportions_by_order_of_magnitude,
                "std_dev_predictions_by_order_of_magnitude" : std_dev_predictions_proportions_by_order_of_magnitude}

    # Compute the proportion of predictions with errors below 1, 2,
    # and 3 orders of magnitude (Kd-wise).
    def _predictions_oder_of_magnitude(self, predictions):
        all_errors = empty(shape=(self._nb_repeats, self._nb_samples))
        predictions_proportions_1om = empty(self._nb_repeats)
        predictions_proportions_2om = empty(self._nb_repeats)
        predictions_proportions_3om = empty(self._nb_repeats)
        # over samples
        for i in range(self._nb_samples):
            # over repeats
            for j in range(self._nb_repeats):
                all_errors[j, i] = self._abs_difference(predictions[i, j], self._y[i])
        # over repetitions
        for i in range(self._nb_repeats):
            predictions_proportions_1om[i] = sum(all_errors[i] < Per_model_binding_affinity_analysis.dg_to_kd_orders_of_magnitude[0]) / self._nb_samples
            predictions_proportions_2om[i] = sum(all_errors[i] < Per_model_binding_affinity_analysis.dg_to_kd_orders_of_magnitude[1]) / self._nb_samples
            predictions_proportions_3om[i] = sum(all_errors[i] < Per_model_binding_affinity_analysis.dg_to_kd_orders_of_magnitude[2]) / self._nb_samples
        #
        median_predictions_proportions_by_order_of_magnitude = (median(predictions_proportions_1om),
                                                                median(predictions_proportions_2om),
                                                                median(predictions_proportions_3om))
        std_dev_predictions_proportions_by_order_of_magnitude = (std(predictions_proportions_1om, ddof=1),
                                                                 std(predictions_proportions_2om, ddof=1),
                                                                 std(predictions_proportions_3om, ddof=1))

        return (median_predictions_proportions_by_order_of_magnitude, std_dev_predictions_proportions_by_order_of_magnitude)

    


# class Per_model_binding_affinity_analysis(object):

#     dg_to_kd_orders_of_magnitude = [1.4, 2.8, 4.2]
    
#     # estimator: an object with fit() and predict() methods.
#     #
#     # X: 2D array representing the data with smaple as rows and
#     #    features or independent variables.
#     # 
#     # y: 1D array representing the response or dependent variable.
#     #
#     # nb_folds: the number of folds to be used during cross-validation
#     #
#     # nb_pval_permutations: how many permutation of the dependent
#     #                      variable should be performed when
#     #                      computing the permutaiton p-value.
#     #
#     def __init__(self, estimator,
#                  X, y, 
#                  nb_folds=5,
#                  nb_pval_permutations=1000):
#         self._estimator = estimator
#         self._X = X
#         self._nb_samples = self._X.shape[0]
#         self._y = y
#         self._nb_folds = nb_folds
#         self._nb_pval_permutations = nb_pval_permutations
#         #
#         self._variable_indices = None
#         self._predictions = None
#         self._nb_repeats = None
#         #
#         # DEBUG
#         # print(self._y)
#         # print(self._predictions)

#     # variable_indices: list of indices of variables that shall be
#     # used by the model for the p-calue computation
#     #
#     # predictions: results from the repeated cross-validation
#     # procedure. 2D matrix with samples as rows and repeats as
#     # columns.
#     #
#     def run(self, variable_indices, predictions):
#         self._variable_indices = variable_indices
#         self._predictions = predictions
#         nb_samples_pred = predictions.shape[0]
#         assert(self._nb_samples == nb_samples_pred)
#         assert(nb_samples_pred == len(self._y))
#         self._nb_repeats = predictions.shape[1]

#         model_abs_error_per_sample = \
#                 self._performance_per_dimension(0, self._median_abs_difference)
#         model_error_per_sample = \
#                 self._performance_per_dimension(0, lambda pred,truth: median(pred - truth))
#         model_abs_error_per_repeat = \
#                 self._performance_per_dimension(1, self._median_abs_difference)
#         overall_abs_error = median(model_abs_error_per_sample)
#         #
#         pearson_correlation_per_repeat = self._performance_per_dimension(1, self._pearson_correlation)
#         median_pearson_correlation = median(pearson_correlation_per_repeat)
#         #
#         abs_error_p_value = self._compute_pvalue(overall_abs_error, self._median_abs_difference, ge)
#         correlation_p_value = self._compute_pvalue(median_pearson_correlation, self._pearson_correlation, le)
#         median_predictions_proportions_by_order_of_magnitude, std_dev_predictions_proportions_by_order_of_magnitude = self._predictions_oder_of_magnitude(predictions)
#         #
#         return {"variable_indices"                          : self._variable_indices,
#                 "complexity"                                : len(self._variable_indices),
#                 "model_abs_error_per_sample"                : model_abs_error_per_sample,
#                 "model_error_per_sample"                    : model_error_per_sample,
#                 "model_abs_error_per_repeat"                : model_abs_error_per_repeat,
#                 "overall_abs_error"                         : overall_abs_error,
#                 "pearson_correlation_per_repeat"            : pearson_correlation_per_repeat,
#                 "median_pearson_correlation"                : median_pearson_correlation,
#                 "abs_error_p_value"                         : abs_error_p_value,
#                 "correlation_p_value"                       : correlation_p_value,
#                 "median_predictions_by_order_of_magnitude"  : median_predictions_proportions_by_order_of_magnitude,
#                 "std_dev_predictions_by_order_of_magnitude" : std_dev_predictions_proportions_by_order_of_magnitude}

#     # Compute the proportion of predictions with errors below 1, 2,
#     # and 3 orders of magnitude (Kd-wise).
#     def _predictions_oder_of_magnitude(self, predictions):
#         all_errors = empty(shape=(self._nb_repeats, self._nb_samples))
#         predictions_proportions_1om = empty(self._nb_repeats)
#         predictions_proportions_2om = empty(self._nb_repeats)
#         predictions_proportions_3om = empty(self._nb_repeats)
#         # over samples
#         for i in range(self._nb_samples):
#             # over repeats
#             for j in range(self._nb_repeats):
#                 all_errors[j, i] = self._abs_difference(predictions[i, j], self._y[i])
#         # over repetitions
#         for i in range(self._nb_repeats):
#             predictions_proportions_1om[i] = sum(all_errors[i] < Per_model_binding_affinity_analysis.dg_to_kd_orders_of_magnitude[0]) / self._nb_samples
#             predictions_proportions_2om[i] = sum(all_errors[i] < Per_model_binding_affinity_analysis.dg_to_kd_orders_of_magnitude[1]) / self._nb_samples
#             predictions_proportions_3om[i] = sum(all_errors[i] < Per_model_binding_affinity_analysis.dg_to_kd_orders_of_magnitude[2]) / self._nb_samples
#         #
#         median_predictions_proportions_by_order_of_magnitude = (median(predictions_proportions_1om),
#                                                                 median(predictions_proportions_2om),
#                                                                 median(predictions_proportions_3om))
#         std_dev_predictions_proportions_by_order_of_magnitude = (std(predictions_proportions_1om, ddof=1),
#                                                                  std(predictions_proportions_2om, ddof=1),
#                                                                  std(predictions_proportions_3om, ddof=1))

#         return (median_predictions_proportions_by_order_of_magnitude, std_dev_predictions_proportions_by_order_of_magnitude)

#     # prediction: float
#     # truth: float
#     def _abs_difference(self, prediction, truth):
#         return abs(prediction - truth)
                 
#     # predictions: 1D vector.
#     # truth: can be a number or another 1D array
#     def _median_abs_difference(self, predictions, truth):
#         return median(self._abs_difference(predictions, truth))

#     # Wrapper to get only the correlation coefficient without
#     # p-value.
#     def _pearson_correlation(self, prediction, ground_truth):
#         return stats.pearsonr(prediction, ground_truth)[0]
    
#     # dimension: if 0, the measure will be computed on the rows of
#     #            the prediction matrix, i.e it will yield one value
#     #            per sample. If 1, it will be computed on the
#     #            columns, yielding one value per repeat. NB: it does
#     #            not make any sense to compute a correlation
#     #            coefficient by rows because their is only one true
#     #            value for all repeats. It should be computd by
#     #            repeat.
#     #
#     # measure: the measure of performance to be used. For isntance
#     #          median absolute diffence, root mean squared error,
#     #          correlation coefficient, ...
#     #
#     def _performance_per_dimension(self, dimension, measure):
#         assert(dimension == 0 or dimension == 1)
#         perfs = empty(self._nb_samples if dimension == 0 else self._nb_repeats)
#         if dimension == 0:
#             for i in xrange(self._nb_samples):
#                 perfs[i] = measure(self._predictions[i, :], self._y[i])
#         else:
#             for i in xrange(self._nb_repeats):
#                 perfs[i] = measure(self._predictions[:, i], self._y)
#         return perfs
    
#     # Returns the permutation p-value of a model.
#     # If perf value is an error (lower means better),
#     # comparison_operator must be >= aka ge. If it represent a
#     # score (higher means better, e.g. correlation)
#     # comparison_operator must be <= aka le.
#     def _compute_pvalue(self, overall_perf, measure, comparison_operator = ge):
#         if self._nb_pval_permutations == 0:
#             return None
#         null_distrib = empty(self._nb_pval_permutations)
#         perm_y = copy(self._y[:])
#         for i in xrange(self._nb_pval_permutations):
#             random.shuffle(perm_y)
#             predictions = cross_validation.cross_val_predict(self._estimator, self._X,
#                                                              perm_y, cv=self._nb_folds)
#             null_distrib[i] = measure(predictions, self._y)
#         return (sum(comparison_operator(overall_perf, null_distrib)) + 1) / (self._nb_pval_permutations + 1)
    
