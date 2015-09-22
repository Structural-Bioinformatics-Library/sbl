from __future__ import division

import sys

from numpy import array, ndarray, random, median, empty, ravel, abs, hsplit, floor, ceil, copy, std
from scipy import stats, misc
from sklearn import cross_validation
from itertools import combinations
from operator import ge, le

import multiprocessing as mp
import MethodType_pickle


class Combinations_of_variables_model_evaluation(object):
    """
    Given an estimator (linear regression, knn classifier, ...) and a
    dataset consisting of features or dependent variables and a
    response or dependent variable, this class does three things:

   -- 1) Generate all combinations of independent variables up to a
         certain size.

   -- 2) Reports the predictions obtained through multiple rounds of
         cross-validation.

   -- 3) Reports statistics about predictions for every combination of
         variables using a provided custom class.
    """
    
    ## estimator: an object with fit() and predict() methods.
    ##
    ## X: 2D array representing the data with smaple as rows and
    ##    features or independent variables.
    ## 
    ## y: 1D array representing the response or dependent variable.
    ##
    ## max_order: maximum number of variables to be included in a
    ##            model.
    ##
    ## per_model_analysis: An object used to compute various
    ##                     statistics on the predictions of a given
    ##                     model. It should have a method run() taking
    ##                     two parameters: a tuple containing the
    ##                     indexes of variables used by the model, and
    ##                     a 2D array containing the predictions: one
    ##                     row per sample and one column per repeat.
    ##
    ## n_folds: the number of folds to be used during cross-validation
    ##
    ## n_repeats: how many repetition of the cross-validation
    ##            procedure should be performed.
    ##
    ## n_pval_permutations: how many permutation of the dependent
    ##                      variable should be performed when
    ##                      computing the permutaiton p-value.
    ##
    ## n_jobs: number of processes which can be spawned.
    ##
    def __init__(self, estimator, X, y, max_order,
                 per_model_analysis,
                 n_folds=10,
                 n_repeats=100,
                 n_pval_permutations=1000,
                 n_jobs=1):
        self._estimator = estimator
        self._X = X
        self._n_samples = self._X.shape[0]
        self._n_variables =  self._X.shape[1]
        self._y = y
        assert(self._n_samples == len(self._y))
        self._max_order = max_order
        self._per_model_analysis = per_model_analysis
        self._n_folds = n_folds
        self._n_repeats = n_repeats
        self._n_pval_permutations = n_pval_permutations
        self._n_jobs = n_jobs
        # Sum_{k=1}^{max_order} (n_variable choose k)
        self._n_models = int(sum([misc.comb(self._n_variables, i) for i in xrange(1, self._max_order + 1)]))

    ## Returns the predictions of repeated cross-validation in a 2D
    ## array with samples as rows and repeats as columns.
    def _repeated_cross_val_predict(self, variable_indices):
        # no randomness is involved in leave-one-out
        if self._n_folds == self._n_samples:
            repeats = 1
        # samples in row, repetitions in columns
        predictions = ndarray(shape=(self._n_samples, self._n_repeats))         
        for i in xrange(self._n_repeats):
            cv_generator = cross_validation.KFold(self._n_samples, self._n_folds, shuffle=True)
            tmp = cross_validation.cross_val_predict(self._estimator, self._X[:, variable_indices],
                                                     self._y, cv=cv_generator)
            predictions[:, i] = tmp
        return predictions

    ## Runs the cross-validation and the analysis of the
    ## cross-validated predictions on a single model
    def _evaluate_one_model(self, var_indices):
        predictions = self._repeated_cross_val_predict(var_indices)
        return self._per_model_analysis.run(var_indices, predictions)

    ## Generates the combinations of variables and runs the analsysis
    ## on each of them using multiple processes
    def evaluate_models(self):
        pool = mp.Pool(self._n_jobs)
        var_indices = [var_indices for order in range(1, self._max_order + 1) \
                       for var_indices in combinations(xrange(self._n_variables), order)]
        results = pool.map(self._evaluate_one_model, var_indices)
        # DEBUG for profiling
        # results = map(self._evaluate_one_model, var_indices)
        #
        return results
        

class Overall_default_anaysis(object):
    """
    Overall analysis provided in our paper: sorting and selection of
    the best models which cannot be distinguished from each other
    according to the provided criterion.
    """

    ## model_performances: list of dictionaries, one per model, each
    ##                     containing at least a criterion for sorting
    ##                     (e.g. overall error, correlation, ...)  and
    ##                     the performance for each repeat.
    ##
    ## model_selection_pval_cutoff: p-value cutoff for the
    ##                              Kruskal-Wallis test used in the
    ##                              model selection process. A higher
    ##                              value will result in a finer
    ##                              selection: less models will be
    ##                              considered equally good.
    ##
    ## sorting_criterion: the key from model_performances to access
    ##                    the value from which the models will be
    ##                    sorted.
    ##
    ## per_repeat_performance: the key from model_performances to
    ##                         access the performance per repat of a
    ##                         model
    ##
    ## reverse_criteria: True if the best model has the largest
    ##                   performance value (e.g. correlation), False
    ##                   if it has the smallest (e.g. error).
    ##
    def __init__(self, model_performances, model_selection_pval_cutoff,
                 sorting_criterion, per_repeat_performance, reverse_criterion):
        self._sorted_model_performances = sorted(model_performances, key=lambda x: x[sorting_criterion],
                                                 reverse=reverse_criterion)
        self._model_selection_pval_cutoff = model_selection_pval_cutoff
        self._n_models = len(self._sorted_model_performances)
        #
        models_per_repeat_errors = [x[per_repeat_performance] for x in self._sorted_model_performances]
        self._last_best_model_rank = self._best_models_selection(models_per_repeat_errors)
         
    ## Subset of best, statistically similar models.
    ##
    ## Assume several models have been evaluated multiple times, each
    ## evaluation yielding a score. Assume they were sorted by their
    ## median score so that the best model has rank (index) 0. This
    ## function returns the lowest rank of the model which is not
    ## significantly worse than the best ones. For instance, 3 means that
    ## models with ranks 0,1,2,3 equally well. However, the model of rank
    ## 4 performs significantly worse at the selected significance level.
    ##
    ## The algorithm must be given a 2D array where columns correspond to
    ## evaluations and rows to models. The entries are the scores, and the
    ## rows are ordered by their median scores from best to worst
    ## (depending on the evaluation metric). The current subset is defined
    ## by columns in the range [1, last_index]. At each step, a
    ## Kruskal-Wallis test is performed on the current subset. If the
    ## null hypothesis is rejected, it means that one column has a
    ## significantly different distribution of scores. The current subset
    ## is therefore shrinked by half to keep better models (remember they
    ## are sorted). In case the null hypothesis is not rejected, the
    ## current subset is expanded by half of its size, and the last bound
    ## is storedin previous_last_index, so that values of last_index
    ## smaller than previous_last_index are not subsequently tested. The
    ## algorithm finishes either when all column cannot be distinguished
    ## from the start, when last_index = 0 (the first model is
    ## significantly better than all the others) or when
    ## previous_last_index = last_index (the sequence of shrinking /
    ## expands has converged) The number of calls to
    ## stats.mstats.kruskalwallis() is therefore O(n) for n models.
    def _best_models_selection(self, models_per_repeat_errors):
        if len(models_per_repeat_errors[0]) <= 1:
            return None
        # keeps track of the last index of last_rank before the interval must be
        # expanded
        previous_last_rank = 0
        # rank to be returned
        last_rank = self._n_models - 1
        while True:
            perf = models_per_repeat_errors[0:(last_rank + 1)]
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
            if last_rank >= self._n_models:
                # simlar distribs from the start
                return (self._n_models - 1)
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
        

class Per_model_default_analysis(object):
    """
    Analysis for each model provided in our paper: 
    -- overall error and correlation
    -- error and correlation per repeat and per smaple
    -- p-value
    -- proportion of smaples predicted below 1,2 and 3 orders of
       magnitude respectively.
    """
    
    dg_to_kd_orders_of_magnitude = (1.4, 2.8, 4.2)

    ## estimator: an object with fit() and predict() methods.
    ##
    ## X: 2D array representing the data with smaple as rows and
    ##    features or independent variables.
    ## 
    ## y: 1D array representing the response or dependent variable.
    ##
    ## n_folds: the number of folds to be used during cross-validation
    ##
    ## n_pval_permutations: how many permutation of the dependent
    ##                      variable should be performed when
    ##                      computing the permutaiton p-value.
    ##
    def __init__(self, estimator,
                 X, y, 
                 n_folds=5,
                 n_pval_permutations=1000):
        self._estimator = estimator
        self._X = X
        self._n_samples = self._X.shape[0]
        self._y = y
        self._n_folds = n_folds
        self._n_pval_permutations = n_pval_permutations
        #
        self._variable_indices = None
        self._predictions = None
        self._n_repeats = None

    ## variable_indices: list of indices of variables that shall be
    ## used by the model for the p-calue computation
    ##
    ## predictions: results from the repeated cross-validation
    ## procedure. 2D matrix with samples as rows and repeats as
    ## columns.
    ##
    def run(self, variable_indices, predictions):
        self._variable_indices = variable_indices
        self._predictions = predictions
        n_samples_pred = predictions.shape[0]
        assert(self._n_samples == n_samples_pred)
        assert(n_samples_pred == len(self._y))
        self._n_repeats = predictions.shape[1]

        model_error_per_sample = \
                self._performance_per_dimension(0, self._median_abs_difference)
        model_error_per_repeat = \
                self._performance_per_dimension(1, self._median_abs_difference)
        overall_error = median(model_error_per_sample)
        #
        pearson_correlation_per_repeat = self._performance_per_dimension(1, self._pearson_correlation)
        median_pearson_correlation = median(pearson_correlation_per_repeat)
        #
        error_p_value = self._compute_pvalue(overall_error, self._median_abs_difference, ge)
        correlation_p_value = self._compute_pvalue(median_pearson_correlation, self._pearson_correlation, le)
        #
        # predictions_by_order_of_magnitude = [
        #     sum(model_error_per_sample < x) / self._n_samples \
        #     for x in Per_model_default_analysis.dg_to_kd_orders_of_magnitude]
        median_predictions_proportions_by_order_of_magnitude, std_dev_predictions_proportions_by_order_of_magnitude = self._predictions_oder_of_magnitude(predictions)
        # DEBUG
        # print("\n########################################")
        # print(predictions_by_order_of_magnitude)
        # print(median_predictions_proportions_by_order_of_magnitude)
        # print(std_dev_predictions_proportions_by_order_of_magnitude)
        #
        #
        return {"variable_indices" : self._variable_indices,
                "complexity" : len(self._variable_indices),
                "model_error_per_sample" : model_error_per_sample,
                "model_error_per_repeat" : model_error_per_repeat,
                "overall_error" : overall_error,
                "pearson_correlation_per_repeat" : pearson_correlation_per_repeat,
                "median_pearson_correlation" : median_pearson_correlation,
                "error_p_value" : error_p_value,
                "correlation_p_value" : correlation_p_value,
                "median_predictions_by_order_of_magnitude" : median_predictions_proportions_by_order_of_magnitude,
                "std_dev_predictions_by_order_of_magnitude" : std_dev_predictions_proportions_by_order_of_magnitude}

    
    def _predictions_oder_of_magnitude(self, predictions):
        all_errors = empty(shape=(self._n_repeats, self._n_samples))
        predictions_proportions_1om = empty(self._n_repeats)
        predictions_proportions_2om = empty(self._n_repeats)
        predictions_proportions_3om = empty(self._n_repeats)
        # over samples
        for i in range(self._n_samples):
            # over repeats
            for j in range(self._n_repeats):
                all_errors[j, i] = self._abs_difference(predictions[i, j], self._y[i])
        # over repetitions
        for i in range(self._n_repeats):
            predictions_proportions_1om[i] = sum(all_errors[i] < Per_model_default_analysis.dg_to_kd_orders_of_magnitude[0]) / self._n_samples
            predictions_proportions_2om[i] = sum(all_errors[i] < Per_model_default_analysis.dg_to_kd_orders_of_magnitude[1]) / self._n_samples
            predictions_proportions_3om[i] = sum(all_errors[i] < Per_model_default_analysis.dg_to_kd_orders_of_magnitude[2]) / self._n_samples
        #
        median_predictions_proportions_by_order_of_magnitude = (median(predictions_proportions_1om),
                                                                median(predictions_proportions_2om),
                                                                median(predictions_proportions_3om))
        std_dev_predictions_proportions_by_order_of_magnitude = (std(predictions_proportions_1om, ddof=1),
                                                                 std(predictions_proportions_2om, ddof=1),
                                                                 std(predictions_proportions_3om, ddof=1))

        return (median_predictions_proportions_by_order_of_magnitude, std_dev_predictions_proportions_by_order_of_magnitude)

    ## prediction: float
    ##
    ## truth: float
    ##
    def _abs_difference(self, prediction, truth):
        return abs(prediction - truth)
                 
    ## predictions: 1D vector.
    ##
    ## truth: can be a number or another 1D array
    ##
    def _median_abs_difference(self, predictions, truth):
        return median(self._abs_difference(predictions, truth))

    ## Wrapper to get only the correlation coeffciient without
    ## p-value.
    def _pearson_correlation(self, prediction, ground_truth):
        return stats.pearsonr(prediction, ground_truth)[0]
    
    ## dimension: if 0, the measure will be computed on the rows of
    ##            the prediction matrix, i.e it will yield one value
    ##            per sample. If 1, it will be computed on the
    ##            columns, yielding one value per repeat. NB: it does
    ##            not make any sense to compute a correlation
    ##            coefficient by rows because their is only one true
    ##            value for all repeats. It should be computd by
    ##            repeat.
    ##
    ## measure: the measure of performance to be used. For isntance
    ##          median absolute diffence, root mean squared error,
    ##          correlation coefficient, ...
    ##
    def _performance_per_dimension(self, dimension, measure):
        assert(dimension == 0 or dimension == 1)
        perfs = empty(self._n_samples if dimension == 0 else self._n_repeats)
        if dimension == 0:
            for i in xrange(self._n_samples):
                perfs[i] = measure(self._predictions[i, :], self._y[i])
        else:
            for i in xrange(self._n_repeats):
                perfs[i] = measure(self._predictions[:, i], self._y)
        return perfs
    
    ## Returns the permutation p-value of a model.
    ## If perf value is an error (lower means better),
    ## comparison_operator must be >= aka ge. If it represent a
    ## score (higher means better, e.g. correlation)
    ## comparison_operator must be <= aka le.
    def _compute_pvalue(self, overall_error, measure, comparison_operator = ge):
        if self._n_pval_permutations == 0:
            return None
        null_distrib = empty(self._n_pval_permutations)
        perm_y = copy(self._y[:])
        for i in xrange(self._n_pval_permutations):
            random.shuffle(perm_y)
            predictions = cross_validation.cross_val_predict(self._estimator, self._X,
                                                             perm_y, cv=self._n_folds)
            null_distrib[i] = measure(predictions, self._y)
        return (sum(comparison_operator(overall_error, null_distrib)) + 1) / (self._n_pval_permutations + 1)
    
