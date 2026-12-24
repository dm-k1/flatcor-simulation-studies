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

## A smaller and a larger model (3b.3 to 3b.6), noise SD 1. The larger one has the
## smaller one's k_small predictors plus q more:
##   "x3 null next to two real"   slopes 0.3, 0.2 | 0    (the smaller model is true)
##   "x1 real"                    slope 0.5 | q x 0      (the smaller model is true)
##   "intercept only"             - | q x 0              (the smaller model is true)
##   "alternative"                0.2, 0 | x1 = 0.15     (the larger model is true)
data_nested_models <- function(cell, replication) {
  k <- cell$k_small + cell$q
  id <- sprintf("nested-%s-q%d-n%d-r%d", cell$setting, cell$q, cell$n, replication)

  with_stream_of(id, {
    x <- correlated_predictors(cell$n, k, 0)
    slopes <- switch(cell$setting,
      `x3 null next to two real` = c(0.3, 0.2, 0),
      `intercept only` = rep(0, k),
      `x1 real` = c(0.5, rep(0, cell$q)),
      alternative = c(0.15, 0.2, 0)
    )
    smaller <- if (cell$setting == "alternative") {
      x[, 2:3]
    } else {
      x[, seq_len(cell$k_small), drop = FALSE]
    }
    list(smaller = smaller, larger = x, y = drop(x %*% slopes) + rnorm(cell$n))
  })
}

## The number of predictors grows with n (3b.8, 3b.9), at most 90, noise SD 1. Truth
## "null": no predictor matters. Truth "true": 3 slopes of 0.3, the others null.
k_of_growth <- function(n, growth) {
  if (growth == "k = n / 4") floor(n / 4) else floor(sqrt(n))
}

data_growing_k <- function(cell, truth, replication) {
  k <- k_of_growth(cell$n, cell$growth)
  growth_name <- if (cell$growth == "k = n / 4") "quarter" else "root"
  id <- sprintf("growing-k-n%d-%s-%s-r%d", cell$n, growth_name, truth, replication)

  with_stream_of(id, {
    predictors <- correlated_predictors(cell$n, k, 0)
    slopes <- if (truth == "true") c(0.3, 0.3, 0.3, rep(0, k - 3)) else rep(0, k)
    list(predictors = predictors, outcome = drop(predictors %*% slopes) + rnorm(cell$n))
  })
}

## A set sample R-squared (3b.1, 3b.2): a fitted part plus a residual orthogonal to it.
## At n = k + 1 there is no residual, and R-squared is 1.
data_set_r_squared <- function(n, k, r_squared) {
  with_stream_of(sprintf("set-r-squared-k%d-n%d", k, n), {
    x <- correlated_predictors(n, k, 0)
    centred <- sweep(x, 2, colMeans(x))

    fitted <- drop(centred %*% rnorm(k))
    fitted <- fitted / sqrt(sum(fitted^2))

    residual <- if (n > k + 1) qr.resid(qr(cbind(1, centred)), rnorm(n)) else rep(0, n)
    if (sum(residual^2) > 0) residual <- residual / sqrt(sum(residual^2))

    list(x = x, y = sqrt(r_squared) * fitted + sqrt(1 - r_squared) * residual)
  })
}
