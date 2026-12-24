## =====================================================================
##  The data sets (docs/validation_tests.md, "The data sets"). Each is drawn in
##  the random stream of its own name (seeds.R).
## =====================================================================

## n x k standard normal predictors with the same correlation between every
## pair, named x1 ... xk; centred if asked (the model conditions on them)
correlated_predictors <- function(n, k, correlation, centred = FALSE) {
  population <- matrix(correlation, k, k)
  diag(population) <- 1

  predictors <- matrix(rnorm(n * k), n) %*% chol(population)
  if (centred) predictors <- sweep(predictors, 2, colMeans(predictors))
  colnames(predictors) <- paste0("x", seq_len(k))
  predictors
}

## An ordinary regression, like the package's example (study 1b): n = 60, three
## predictors with correlation .4, slopes 0.3, 0.2 and 0, noise SD 1
data_ordinary_regression <- function(replication) {
  with_stream_of(sprintf("example-r%d", replication), {
    x <- correlated_predictors(60, 3, 0.4)
    y <- drop(x %*% c(0.3, 0.2, 0)) + rnorm(60)
    list(x = x, y = y)
  })
}
