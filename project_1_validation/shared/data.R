## =====================================================================
##  Making data, for more than one study. Data that one study uses are made in that
##  study, by the function its plan names. Every dataset has a seed
##  of its own (seeds.R). What they are and why: docs/validation_tests.md, "The data
##  sets".
## =====================================================================

## n x k standard normal predictors with the same correlation between every
## pair, named x1 ... xk; centred if asked (the model conditions on them)
correlated_predictors <- function(n, k, correlation, centred = FALSE) {
  population <- matrix(correlation, k, k)
  diag(population) <- 1

  predictors <- matrix(rnorm(n * k), n) %*% chol(population)
  if (centred) {
    predictors <- sweep(predictors, 2, colMeans(predictors))
  }
  colnames(predictors) <- paste0("x", seq_len(k))
  predictors
}

## The effect drawn from the prior being tested (2a, 3a):
##   shared by the priors   the predictors (correlation .3, centred), the noise, and the
##                          intercept and noise SD (drawn from proper_priors(), or 0 and 1)
##   from each prior        the coefficients. Without x1 its coefficient is 0, and the
##                          others come from the prior of the model without it
data_from_prior <- function(condition, dataset, without_x1 = FALSE, draw_intercept_and_sd = FALSE) {
  n <- condition$n
  k <- condition$k
  shared <- with_seed_of(
    "data",
    without(condition, "method"),
    dataset,
    code = list(
      x = correlated_predictors(n, k, 0.3, centred = TRUE),
      noise = rnorm(n),
      intercept = rnorm(1, 0, 10),
      noise_sd = rlnorm(1, 0, 1)
    )
  )
  if (!draw_intercept_and_sd) {
    shared[c("intercept", "noise_sd")] <- c(0, 1)
  }
  covariance <- crossprod(shared$x) / n

  in_noise_units <- with_seed_of("coefficients", condition, dataset, code = {
    if (without_x1) {
      c(0, drop(draw_coefficients_from_prior(1, covariance[-1, -1], prior = condition$method)))
    } else {
      drop(draw_coefficients_from_prior(1, covariance, prior = condition$method))
    }
  })
  slopes <- shared$noise_sd * in_noise_units
  f_squared <- sum((in_noise_units %*% covariance) * in_noise_units)
  list(
    x = shared$x,
    y = shared$intercept + drop(shared$x %*% slopes) + shared$noise_sd * shared$noise,
    slopes = slopes,
    intercept = shared$intercept,
    noise_sd = shared$noise_sd,
    r_squared = f_squared / (1 + f_squared)
  )
}
