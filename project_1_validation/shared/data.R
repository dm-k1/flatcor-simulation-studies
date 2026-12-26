## =====================================================================
##  Making data, for more than one study. Data that one study uses are made in that
##  study's own function. The scheduler gives every dataset a seed of
##  its own. What they are and why: docs/validation_tests.md, "The data sets".
## =====================================================================

## n x k standard normal predictors with the same correlation between every
## pair, named x1 ... xk; centred if asked (the model conditions on them)
correlated_predictors <- function(n, k, correlation, centred = FALSE) {
  predictors <- matrix(rnorm(n * k), n) %*% chol(correlation_matrix(k, correlation))
  if (centred) {
    predictors <- sweep(predictors, 2, colMeans(predictors))
  }
  colnames(predictors) <- paste0("x", seq_len(k))
  predictors
}

## The correlation matrix of k predictors, the same between every pair
correlation_matrix <- function(k, correlation) {
  population <- matrix(correlation, k, k)
  diag(population) <- 1
  population
}

## The effect drawn from the prior being tested (2a, 3a): predictors with correlation .3
## (centred), and coefficients from the prior. The intercept and noise SD are 0 and 1, or
## drawn from proper_priors(). Without x1 its coefficient is 0, and the others come from
## the prior of the model without it.
data_from_prior <- function(method, n, k, without_x1 = FALSE, draw_intercept_and_sd = FALSE) {
  x <- correlated_predictors(n, k, 0.3, centred = TRUE)
  intercept <- if (draw_intercept_and_sd) rnorm(1, 0, 10) else 0
  noise_sd <- if (draw_intercept_and_sd) rlnorm(1, 0, 1) else 1

  covariance <- crossprod(x) / n
  in_noise_units <- if (without_x1) {
    c(0, drop(draw_coefficients_from_prior(1, covariance[-1, -1], prior = method)))
  } else {
    drop(draw_coefficients_from_prior(1, covariance, prior = method))
  }
  slopes <- noise_sd * in_noise_units
  f_squared <- sum((in_noise_units %*% covariance) * in_noise_units)
  list(
    x = x,
    y = intercept + drop(x %*% slopes) + rnorm(n, sd = noise_sd),
    slopes = slopes,
    intercept = intercept,
    noise_sd = noise_sd,
    r_squared = f_squared / (1 + f_squared)
  )
}
