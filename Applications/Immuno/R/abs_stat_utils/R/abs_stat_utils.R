library(caret)
library(utils)
library(parallel)

#' Vector RMSE
#'
#' Computes the Root Mean Squared Error
#' (RMSE) between two vectors
#'
#' @param v1 A numeric vector
#' @param v2 A numeric vector
#'
#' @return A numeric value
#'
#' @examples
#' get.rmse(1:10, rev(1:10))
#'
#' @export
#'
get.rmse <- function(v1, v2){
  return(sqrt(mean((v1 - v2)^2)))
}


#' Trim a string
#'
#' Remove multiple, leading and trailing spaces
#'
#' @param str The string to be processed
#'
#' @return A string with single spaces only, no
#'         leading and no trailing spaces
#'
#' @examples
#' trim.str("  space  and    spaces   ")
#'
#' @export
#'
trim.str <- function(str){
  return(gsub("^ *|(?<= ) | *$", "", str, perl=T))
}

#' Formula to text
#'
#' Converts a formula into a string
#'
#' @param form The formula to be converted
#'
#' @return A string representing the formula
#'
#' @examples
#' formula.to.text(dep ~ var1 + var2 + var3)
#'
#' @export
#'
formula.to.text <- function(form){
  return(trim.str(Reduce(paste, deparse(form))))
}

#' Variable names to formula
#'
#' Converts a vector of variable names along with the dependent variable
#' name to a formula representing a linear combination.
#'
#' @param var.names A vector of strings correpsonding to variable names
#' @param dec.names A string containing the name of the dependent variable.
#'
#' @return A object of class formula representing a linear correlation of
#'         the variables to explain the dependent variable.
#'
#' @examples
#' get.linear.formula.from.variable.names(c("var1", "var2", "var3"), "dec")
#'
#' @export
#'
get.linear.formula.from.variable.names <- function(var.names, dec.name){
  return(formula(paste(dec.name, paste(var.names, collapse=" + "), sep=" ~ ")))
}

#' Balanced partition for cross-validation
#'
#' Generates a list of groups, each group being a
#' vector of indices, so that the dependent variable
#' has a similar distribution in all groups
#'
#' First generates a random partition of the dataset based on the
#' dependent variable. Then tests for identitcal distributions
#' between all elements of the partition with Kruskal-Wallis
#" rank sum test. A new partition is generated until all elements
#' of the partition have a similar distribution. In case this is
#' impossible (number of attempts exhausted), prints a warning and
#' returns the last generated partition.
#'
#' @section Warning:
#' this only makes sense if the dependent variable is continuous.
#'
#' @param decision A vector of values for the dependent variable
#' @param folds The number of groups to be returned
#' @param max.attempts The number of random permutations to be tested
#'                     before giving up
#' @param p.value.cutoff The cutoff for the Kruskal-Wallis test.
#'        A lower value garanties more similar groups but may 
#'        require more tries
#'
#' @return A list of vectors. Each element of the list is a group
#'         and each value in the vector is the index of the entry
#'         to be included in the group
#'
#' @examples
#' d <-data.frame(matrix(rnorm(100), ncol=5))
#' groups <- get.balanced.cv.indices(d[, 5], 4)
#' for (i in 1:4){
#'     print(i)
#'     print(d[groups[[i]], ])
#' }
#'
#' @export
#'
get.balanced.cv.indices <- function(decision, folds=10, max.attempts=100,
                                    p.value.cutoff=0.05){
  partition <- createFolds(decision, k=folds, list = TRUE, returnTrain = FALSE)
  kruskal.p.val <- kruskal.test(partition)$p.value
  while(kruskal.p.val < p.value.cutoff && max.attempts != 0){
    partition <- createFolds(decision, k=folds, list = TRUE, returnTrain = FALSE)
    kruskal.p.val <- kruskal.test(partition)$p.value
    max.attempts <- max.attempts - 1
  }
  if (max.attempts == 0){
    print("Warning: get.balanced.cv: number of attempts exhausted, returning a non-balanced cv partition")
  }
  return(partition)
}

#' Random partition for cross-validation
#'
#' Generates a random partition of the dataset
#'
#' This is just a wrapper around caret's createFolds
#'
#' @param decision A vector of values for the dependent variable
#' @param folds The number of folds for the cross-validation
#'
#' @return A list of vectors. Each element of the list is a group
#'         and each value in the vector is the index of the entry
#'         to be included in the group
#'
#' @examples
#' d <-data.frame(matrix(rnorm(100), ncol=5))
#' groups <- get.balanced.cv.indices(d[, 5], 4)
#' for (i in 1:4){
#'     print(i)
#'     print(d[groups[[i]], ])
#' }
#'
#' @export
#'
get.cv.indices <- function(decision, folds=10){
  return(createFolds(decision, k=folds, list = TRUE, returnTrain = FALSE))
}


#' Internal utility (Remove "FoldX." substring)
#'
#' Removes the "FoldX." string in front of the fold names given by
#' caret's createFolds. X being any number.
#'
#' @param x A string having FoldX as a substring.
#'          X being any number.
#'
#' @return A string
#'
#' @keywords internal
#'
clean.cv.names <- function(x){
  n <- names(x)
  n <- gsub("Fold[0-9]+\\.", "", n)
  return(n)
}

#' One round of cross-validation
#'
#' Predicts one fold of a given dataset with a model trained on
#' all the other folds
#'
#' @param fold.id The number identifying the fold to be predicted
#' @param model The model to be used for prediction. It should
#'              have an interface for formulas and a predict()
#'              method
#' @param pred.formula The formula to be used for prediction
#' @param dataset A data.frame containing the data to be used
#'
#' @return The values predicted for the dependent variable.
#'
#'
#' @examples
#' d <- data.frame(matrix(rnorm(100), ncol=5))
#' cv.one.round(1, lm, X1 ~ ., d)
#'
#' @export
#'
cv.one.round <- function(fold.id, model, pred.formula, dataset){
  train.set <- dataset[-fold.id, ]
  test.set <- dataset[fold.id, ]
  mod <- model(pred.formula, train.set)
  predictions <- predict(mod, test.set)
  return(predictions)
}

#' Cross-validation for continuous dependent variables
#'
#' Performs k-fold cross-validation and reports two standard
#' measures for the performance Pearson's linear correlation
#' coefficients and the Root Mean Squared Error (RMSE).
#' Optionally returns the predictions made in the process.
#'
#' First, gets the partition of the dataset in various groups.
#' It can be chosen to yield a similar distribution between groups
#' for the dependent variable, or simply be chosen at random.
#' Then each groups is predicted in turn using the other groups as
#' training data. The correlation coefficient and RMSE are then
#' computed between the rpedicted values and the actual ones.
#'
#' @param model The model to be used for prediction. It should
#'              have an interface for formulas and a predict()
#'              method
#' @param pred.formula The formula to be used for prediction
#' @param dataset A data.frame containing the data to be used
#' @param folds The number of folds to be used
#' @param return.predictions TRUE if the predictions should be returned
#' @param balanced.folds TRUE if the fold's dependent variables should be
#'                 distributed similarly
#'                 (see \code{\link{get.balanced.cv.indices}})
#'
#' 
#' @return A list consisting of:
#'         \enumerate{
#'            \item The correlation coefficient
#'            \item The RMSE 
#'          }
#'         between the predictions and actual values for the dependent
#'         variable.
#'         If return.prediction was set to TRUE, a third element
#'         containing the vector of predictions is also included.
#'
#' @examples
#' d <- data.frame(matrix(rnorm(100), ncol=5))
#' get.cv.stats(lm, X1 ~ . , d, 4, TRUE)
#'
#' @export
#'
get.cv.stats <- function(model, pred.formula, dataset, folds=10,
                         return.predictions=FALSE, balanced.folds=FALSE){
  decision.name <- all.vars(update(pred.formula, . ~ 1))
  decision <- dataset[, decision.name]
  if(balanced.folds){
    groups <- get.balanced.cv.indices(decision, folds)
  } else {
    groups <- get.cv.indices(decision, folds)
  }
  predictions <- unlist(lapply(groups, cv.one.round, model,
                               pred.formula, dataset))
  ground.truth <- decision[unlist(groups)]
  correlation <- cor(predictions, ground.truth)
  rmse <- get.rmse(predictions, ground.truth)
  if (return.predictions){
    names(predictions) <- clean.cv.names(predictions)
    ## order as in the original dataset
    predictions <- predictions[order(as.numeric(names(predictions)))]
    ret.list <- list(correlation, rmse, predictions)
    names(ret.list) <- c("correlation", "rmse", "predictions")
    return(ret.list)
  }
  ret.list <- list(correlation, rmse)
  names(ret.list) <- c("correlation", "rmse")
  return(ret.list)
}


#' Repeated cross-validation for continuous dependent variables
#'
#' Performs repeated k-fold cross-validation and reports two standard
#' measures for the performance Pearson's linear correlation
#' coefficients and the Root Mean Squared Error (RMSE).
#' Optionally returns the predictions made in the process.
#'
#' Calls \code{\link{get.cv.stats}} as many times as specified
#' unless the number of folds equals the number of entries
#' (Leave-One-Out). In that case, there is no randomness in the
#' selection of the folds ans only one call is made.
#'
#' @param model The model to be used for prediction. It should
#'              have an interface for formulas and a predict()
#'              method
#' @param pred.formula The formula to be used for prediction
#' @param dataset A data.frame containing the data to be used
#' @param folds The number of folds to be used
#' @param repeats How many times the k-fold cross-validation should
#'                be performed. Set to 1 in case of Leave-One-Out.
#' @param return.predictions TRUE if the predictions should be returned
#' @param balanced.folds TRUE if the fold's dependent variables should be
#'                 distributed similarly
#'                 (see \code{\link{get.balanced.cv.indices}})
#'
#' 
#' @return A list consisting of
#'         \enumerate{
#'            \item the vector of correlation coefficient 
#'            \item the vector of RMSE 
#'          }
#'         between the predictions and actual values for the dependent
#'         variable, for each repeat.
#'         If return.prediction was set to TRUE, a third element is included.
#'         It contains a matrix whose rows are entries and whose columns are
#'         repeats. Each number is the corrresponding prediction.
#'
#' @examples
#' d <- data.frame(matrix(rnorm(100), ncol=5))
#' get.multiple.cv.stats(lm, X1 ~ . , d, 4, 20, TRUE)
#'
#' @export
#'
get.multiple.cv.stats <- function(model, pred.formula, dataset, folds=10,
                                  repeats=10, return.predictions=FALSE,
                                  balanced.folds=FALSE){
  ## if LOO, no randomness in the folds
  if (folds == dim(dataset)[1]){
    repeats <- 1
  }
  res <- sapply(1:repeats, function(x){get.cv.stats(model,
                                                    pred.formula,
                                                    dataset, folds,
                                                    return.predictions)})
  ## predictions by entry
  if (return.predictions){
    ## matrix with entries as rows and repeats as columns
    pred.by.entry <- sapply(res[3,], function(x){return(x)})
    ret.list <- list(unlist(res[1,]), unlist(res[2,]), pred.by.entry)
    names(ret.list) <- c("correlation", "rmse", "predictions")
    return(ret.list)
  }
  ret.list <- list(unlist(res[1,]), unlist(res[2,]))
  names(ret.list) <- c("correlation", "rmse")
  return(ret.list)
}

#' Cross-validated permutation null distribution of correlation coefficient
#' and RMSE (single formula)
#'
#' Computes the distribution of the cross-validated correlation coefficients
#' and the RMSE of a model, on a dataset whose dependent variable has been
#' randomly permuted.
#'
#' A new dataset is created with a randomly permuted decision variable, and
#' cross-validation is applied to it (see \code{\link{get.cv.stats}})
#' The resulting correlation coefficient and RMSE are stored and the
#' preocedure is repeated. This is mostly useful for computing permutation
#' p-values.
#'
#' @param model The model to be used for prediction. It should
#'              have an interface for formulas and a predict()
#'              method
#' @param pred.formula The formula to be used for prediction
#' @param dataset A data.frame containing the data to be used
#' @param folds The number of folds to be used
#' @param repeats How many permutations should be performed
#'
#' @return  A list consisting of:
#'         \enumerate{
#'            \item The vector of correlation coefficients
#'            \item The vector of RMSE
#'          }
#'         between the predictions and actual values for the dependent
#'         variable, for each repeat.
#'
#' @examples
#' d <- data.frame(matrix(rnorm(100), ncol=5))
#' null.stats <- get.model.null.distrib(lm, X1 ~ ., d, 4, 100)
#' hist(null.stats$correlation)
#'
#' @export
#'
get.model.null.distrib <- function(model, pred.formula, dataset, folds,
                                   repeats=1000){
  decision.name <- all.vars(update(pred.formula, . ~ 1))
  txt.formula <- formula.to.text(pred.formula)
  d.rand <- dataset
  null.stats <- list(txt.formula, numeric(repeats), numeric(repeats))
  names(null.stats) <- c("formula", "correlation", "rmse")
  # pval.pbar <- txtProgressBar(1, repeats, 1, char="*", style=3)
  for(i in 1:repeats){
    # setTxtProgressBar(pval.pbar, i)
    ## dataset with randomized decision
    d.rand[, decision.name] <- sample(dataset[, decision.name])
    ## compute cross validation statistics
    results <- get.cv.stats(model, pred.formula, d.rand, folds)
    null.stats$correlation[i] <- results[[1]]
    null.stats$rmse[i] <- results[[2]]    
  }
  return(null.stats)
}

#' Cross-validated permutation null distribution of correlation coefficient
#' and RMSE (multiple formulas, multi-cores)
#'
#' Computes the distribution of the cross-validated correlation coefficients
#' and the RMSE of multiple  models, on a dataset whose dependent variable has
#' been randomly permuted.
#'
#' A new dataset is created with a randomly permuted decision variable, and
#' cross-validation is applied to it (see \code{\link{get.cv.stats}})
#' The resulting correlation coefficient and RMSE are stored and the
#' preocedure is repeated. This is mostly useful for computing permutation
#' p-values.
#'
#' @param model The model to be used for prediction. It should
#'              have an interface for formulas and a predict()
#'              method
#' @param pred.formulas The formulas to be used for prediction
#' @param dataset A data.frame containing the data to be used
#' @param folds The number of folds to be used
#' @param repeats How many permutations should be performed
#' @param nb.cores The number of cores to be used for the computation
#'
#' @return  A list lists. Each element of the inner lists consists of:
#'         \enumerate{
#'            \item The formula as a string 
#'            \item The vector of correlation coefficients
#'            \item The vector of RMSE
#'          }
#'         between the predictions and actual values for the dependent
#'         variable, for each repeat.
#'
#' @examples
#' d <- data.frame(matrix(rnorm(100), ncol=5))
#' forms <- c(X1 ~. , X2 ~., X3 ~ .)
#' null.stats <- get.models.null.distrib(lm, forms, d, 4, 100, 2)
#'
#' @export
#'
get.models.null.distrib <- function(model, pred.formulas, dataset, folds,
                                    repeats=1000, nb.cores=1){
  if(is(pred.formulas, "formula")){
    pred.formulas <- c(pred.formulas)
  }
  res <- mclapply(pred.formulas,
                    function(form){
                      get.model.null.distrib(model, form,
                                             dataset, folds, repeats)
                    }, mc.cores=nb.cores)
  names(res) <- sapply(res, function(x){return(x$formula)})
  return(res)
}

#' Subset of best, statistically similar models
#'
#' Assume several models have been evaluated multiple times,
#' each evaluation yielding a score which is higher for a better
#' evaluation. Assume they were sorted by their median score.
#' This function returns the lowest rank of the model which is is not
#' significantly  worse than the best ones. For instance, 3 means
#' that the 3 models with highest median score perform equally well.
#' However, the fourth model performs significantly worse at the selected
#' significance level.
#'
#' The algorithm must be given a table where columns correspond to the models
#' and rows to the evaluations. The entries are the scores, and the columns are
#' ordered from largest to smallest median value. The \emph{current subset} is
#' defined by columns in the range [1, b].
#' At each step, a Kruskal-Wallis test is performed on the current subset.
#' If the null hypothesis is rejected, it means that one column has a
#' significantly different distribution of scores. The current subset is
#' therefore shrinked by half to keep better models (remember they are sorted).
#' In case the null hypothesis is not rejected, the current subset is expanded
#' by half of its size, and the last bound is stored in a so that values of b
#' smaller than a are not subsequently tested.
#' The algorithm finishes either when all column cannot be distinguished from
#' the start, when b = 1 (the first model is significantly better than all the
#' others) or when a = b (the sequence of shrinking/expands has converged)
#' The number of calls to kruskal.test is therefore O(n) for n models.
#'
#' @param stats A data.frame containing where each column correponds to a
#'              model and each entry is the score given to this model when
#'              evaluated. A higher score must denote a "better" model and
#'              the columns must be ordered by decreasing median value.
#' @param pval.cutoff The significance level for the Kruskal-Wallis test.
#'                    The smallest the value, the higher the number of
#'                    equivalent models.                   
#'
#' @return The lowest rank (index in the sorted data.frame) of the model
#'         which is is not significantly worse than the best ones.
#'
#' @examples
#' model.stats <- data.frame(matrix(runif(100), nrow=20))
#' med.stats <- apply(model.stats, 2, median)
#' model.stats <- model.stats[, order(-med.stats)]
#' get.signif.best.models(model.stats)
#'
#' @export
#'
get.signif.best.models <-  function(stats, pval.cutoff = 0.01){
  ## keeps track of the last index of <b> before the interval must be
  ## expanded
  a <- 0
  ## rank to be returned
  b <- dim(stats)[2]
  while(TRUE){
    ## list of stats for each model considered
    sslist <- apply(stats[, 1:b], 2, list)
    pval <- kruskal.test(sslist)$p.value
    if (pval < pval.cutoff){
      ## distrib significantly differ. Shrink the interval by half its
      ## size.
      b <- b - ceiling( (b - a) / 2)
    } else {
      ## paranoid sanity check
      if(a > b){stop("get.signif.best.models(): this should not have happend")}
      ## distribs are similar, expand the interval by half of its size
      ## store the last rank in <a> because we know that for a lower
      ## rank, the distribution differ
      tmp <- a
      a <- b
      b <- b + floor( (b - tmp) / 2)
    }
    ##
    if (b > dim(stats)[2]) {
      ## simlar distribs from the start
      return(dim(stats)[2])
    } 
    if (a == b) {
      ## the shrinking / expanding process has converged
      if (pval >= pval.cutoff){
        ## the final pivot is part of the similar distribs
        return(b)
      } else {
        ## paranoid sanity check
        if(b <= 1){stop("get.signif.best.models(): this should not have happend")}
        ## the final pivot is part of the outliers
        return(b - 1)
      }
    }
    if(b == 1){
      ## only one remains (happend shrinking)
      return(b)
    }
  }
}
