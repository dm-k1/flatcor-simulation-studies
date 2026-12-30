## =====================================================================
##  Study 1a: does the software draw the prior it claims?
##  What is expected and why: docs/validation_tests.md, study 1a
##
##  flatcor's model runs without data, so all it can do is draw from the prior.
##  What runs is at the end: simulation(). A row of its design is one set of
##  predictors.
##    1. the predictors                                   exact_predictors()
##    2. draws from one of the four priors, and from those
##       R-squared and the partial correlations           prior_draws()
##    3. enough draws: chance explains a gap of at most
##       1 percentage point (README.md)                   chance_gap()
##    4. the largest gap to the distribution each should
##       follow, next to the gap that chance explains     gap_tables()
##  What each should follow is in one place: expected_distribution(). A
##  "dataset" is a run of four chains.
## =====================================================================
library(SimScheduler)
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/methods.R", local = TRUE)

recipe_size <- 200000 # draws


## ---- The data ---------------------------------------------------------------

## Only the predictors' covariance matters, because the prior depends on it: it
## is exactly the same in every run. The model ignores the outcome.
exact_predictors <- function(n, k, correlation) {
  uncorrelated <- qr.Q(qr(correlated_predictors(n, k, 0, centred = TRUE))) *
    sqrt(n)
  x <- uncorrelated %*% chol(correlation_matrix(k, correlation))
  colnames(x) <- paste0("x", seq_len(k))
  data.frame(y = rnorm(n), x)
}


## ---- The analysis -----------------------------------------------------------

## With one of flatcor_models, in shared/methods.R: a row per quantity. `draws`
## holds its 10,000 draws (iterations x chains)
prior_draws <- function(data, method) {
  fit <- method(
    reformulate(names(data)[-1], response = "y"),
    data,
    other_priors = proper_priors(),
    sample_prior = "only", # the data do not count
    iter = 3500,
    adapt_delta = 0.8
  )
  all <- draws_with_r_squared(fit)
  values <- quantities_of(all, as.matrix(data[-1]))
  draws <- lapply(colnames(values), function(variable) {
    matrix(values[, variable], ncol = posterior::nchains(all))
  })
  list(
    measured = tibble(
      quantity = if_else(
        colnames(values) == "R_squared",
        "R_squared",
        "partial_correlations"
      ),
      variable = colnames(values),
      draws
    ),
    other = tibble(
      seed = attr(fit, "seed"),
      ess = vapply(draws, effective_draws, 1),
      divergent = divergent_transitions(fit)
    )
  )
}

## A column for R-squared and, with several predictors, one per partial
## correlation (with one, R-squared is its square). A row per draw
quantities_of <- function(draws, x) {
  draws <- unclass(posterior::as_draws_matrix(draws))
  r_squared <- draws[, "R_squared", drop = FALSE]
  if (ncol(x) == 1) {
    return(r_squared)
  }
  slopes <- draws[, paste0("b_", colnames(x))] / draws[, "sigma"]
  cbind(r_squared, partial_correlations_of(slopes, covariance_of(x)))
}

## Each slope in noise units, times the spread its predictor has left after the
## others, turned into a correlation. `slopes`: a row per draw
partial_correlations_of <- function(slopes, covariance) {
  f <- sweep(slopes, 2, sqrt(1 / diag(solve(covariance))), "*")
  colnames(f) <- paste0("partial correlation of x", seq_len(ncol(f)))
  f / sqrt(1 + f^2)
}


## ---- How precise ------------------------------------------------------------

## The largest gap to the expected distribution that chance alone explains now,
## per prior and variable. It depends only on the number of draws, not on
## whether they follow the prior.
chance_gap <- function(results) {
  results |>
    group_by(method, variable) |>
    summarise(
      precision = gap_by_chance(
        effective_draws(do.call(cbind, draws)),
        draws_expected(expected_distribution(method[1], quantity[1], k[1]))
      ),
      .groups = "drop"
    )
}

## Stan's draws are related to each other, and how much that matters differs
## along the curve. This is the smallest number of effective draws at its three
## quartiles.
effective_draws <- function(x) {
  min(posterior::ess_quantile(x, probs = c(0.25, 0.5, 0.75)))
}

## An exact distribution has no chance of its own; the recipe has a limited
## number of draws
draws_expected <- function(check) {
  if (check$distribution == "recipe") recipe_size else Inf
}


## ---- The results tables -----------------------------------------------------

## One table: per prior and variable the gap that was found, and the gap that
## chance explains
gap_tables <- function(results) {
  gaps <- results |>
    group_by(k, n, correlation, method, quantity, variable) |>
    group_modify(function(results, group) {
      x <- do.call(cbind, results$draws)
      check <- bind_cols(
        group,
        expected_distribution(group$method, group$quantity, group$k)
      )
      tibble(
        distribution = check$distribution,
        beta_a = check$beta_a,
        runs = nrow(results),
        divergent = sum(results$divergent),
        ess = effective_draws(x),
        gap = largest_gap(x, check),
        chance_gap = gap_by_chance(ess, draws_expected(check))
      )
    }) |>
    ungroup()
  list(gaps = gaps)
}

## The distribution that a quantity should follow, for one prior and k
## predictors:
##   beta            Beta(a, 1)
##   uniform         flat from -1 to 1
##   share_of_beta   one predictor's fair share of an R-squared ~ Beta(a, 1)
##   recipe          no formula: the same prior drawn in R, without Stan
expected_distribution <- function(method, quantity, k) {
  a <- switch(
    method,
    independent_partial_r = if (k == 1) 1 / 2 else NA,
    joint_partial_r = k / 2,
    flat_r = 1 / 2,
    flat_r_squared = 1
  )
  distribution <- if (quantity == "R_squared") {
    if (is.na(a)) "recipe" else "beta"
  } else if (method %in% c("independent_partial_r", "joint_partial_r")) {
    "uniform"
  } else {
    "share_of_beta"
  }
  tibble(
    distribution,
    beta_a = if (distribution %in% c("beta", "share_of_beta")) a else NA
  )
}

## The largest gap between the cumulative distribution of the draws and the one
## they should follow (the KS distance)
largest_gap <- function(x, check) {
  test <- suppressWarnings(switch(
    check$distribution,
    beta = ks.test(x, "pbeta", check$beta_a, 1),
    uniform = ks.test(x, "punif", -1, 1),
    share_of_beta = ks.test(x, share_of_beta(check$beta_a, check$k)),
    recipe = ks.test(x, recipe_of(check))
  ))
  unname(test$statistic)
}

## One predictor's partial correlation when R-squared follows Beta(a, 1) and is
## divided over k predictors without preference: its cumulative distribution,
## exact up to the numerical average over R-squared. The predictor's share t^2
## follows Beta(1/2, (k - 1) / 2), and the partial correlation is f t / sqrt(1 +
## f^2 t^2), with f^2 = R^2 / (1 - R^2).
share_of_beta <- function(a, k) {
  r_squared <- qbeta((seq_len(20000) - 0.5) / 20000, a, 1)
  noise_to_signal <- (1 - r_squared) / r_squared
  at <- sin(seq(0, pi / 2, length.out = 1000))^2
  below <- vapply(
    at,
    function(r) {
      mean(pbeta(pmin(r^2 / (1 - r^2) * noise_to_signal, 1), 0.5, (k - 1) / 2))
    },
    numeric(1)
  )
  approxfun(c(-rev(at), at[-1]), c(1 - rev(below), 1 + below[-1]) / 2)
}

## Independent flat partial r has no formula for R-squared with several
## predictors, so its prior is drawn in another way, in R without Stan
recipe_of <- function(check) {
  covariance <- correlation_matrix(check$k, check$correlation)
  slopes <- draw_coefficients_from_prior(
    recipe_size,
    covariance,
    prior = check$method
  )
  as.vector(attr(slopes, "R_squared"))
}


## ---- What runs --------------------------------------------------------------

predictors <- function(k, correlation) {
  create_design(n = 60, k = k, correlation = correlation)
}

design <- rbind(
  predictors(k = 1, correlation = 0),
  predictors(k = c(3, 8), correlation = c(0, 0.4))
)

## For the smoke test: one predictor, and more
small <- rbind(
  predictors(k = 1, correlation = 0),
  predictors(k = 3, correlation = 0)
)

## Why these numbers: README.md in this folder
simulation(
  design = design,
  generate = exact_predictors,
  analyse = prior_draws,
  stop_rule = chance_gap,
  target = 0.01,
  first_datasets = 1,
  batch = 1,
  summarise = gap_tables,
  methods = flatcor_models,
  small = small
)
