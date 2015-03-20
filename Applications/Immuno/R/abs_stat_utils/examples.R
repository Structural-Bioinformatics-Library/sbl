library(abs.stat.utils)

ex.dataset <- data.frame(matrix(runif(400), nrow=100))
ex.model <- lm
ex.pred.formula <- X4 ~ .

res <- get.multiple.cv.stats(ex.model, ex.pred.formula, ex.dataset, 5, 10, TRUE)

cat("median correlation coefficient\n  ")
med.corr <- median(res[[1]])
print(med.corr)
cat("median RMSE (median taken over the folds\n  ")
med.rmse <- median(res[[2]])
print(med.rmse)
cat("same thing using the predictions\n  ")
print(median(sqrt(apply((res[[3]] - ex.dataset$X4)^2, 2, mean))))
## RMSE per entry
entries.rmse <- sqrt(apply((res[[3]] - ex.dataset$X4)^2, 1, mean))
hist(entries.rmse, main="distribution of RMSE by entry")
cat("median RMSE (median taken over the entries)\n  ")
print(median(entries.rmse))

cat("permutation p-value for the correlations (corrected)\n  ")
null.distrib <- get.model.null.distrib(ex.model, ex.pred.formula, ex.dataset, 5, 100)
cat("\n")
print( (sum(med.corr <= null.distrib[[1]]) + 1) / 1001 )

## various models based on different predictor variables
form1 <- X1 ~ .
corr1 <- get.multiple.cv.stats(ex.model, form1, ex.dataset, 5, 10, TRUE)[[1]]
med.corr1 <- median(corr1)
form2 <- X2 ~ .
corr2 <- get.multiple.cv.stats(ex.model, form2, ex.dataset, 5, 10, TRUE)[[1]]
med.corr2 <- median(corr2)
form3 <- X3 ~ .
corr3 <- get.multiple.cv.stats(ex.model, form3, ex.dataset, 5, 10, TRUE)[[1]]
med.corr3 <- median(corr3)
form4 <- X4 ~ .
corr4 <- get.multiple.cv.stats(ex.model, form4, ex.dataset, 5, 10, TRUE)[[1]]
med.corr4 <- median(corr4)

## median correlation per model for sorting
med.corrs <- c(med.corr1, med.corr2, med.corr3, med.corr4)
## correlation coefficients by model
model.stats <- data.frame(cbind(corr1, corr2, corr3, corr4))
## same, sorted
model.stats <- model.stats[, order(-med.corrs)]
## returned rank so that all models with a smaller rank (higher median
## correlation) have similar distributions of corrlation coefficients
cat("Last best model rank:\n  ")
print(get.signif.best.models(model.stats))
