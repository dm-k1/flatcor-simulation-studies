## =====================================================================
##  Study 1a: does the software draw the prior it claims?
##  What is expected and why: docs/validation_tests.md, study 1a
##
##  flatcor's model runs without data, so all it can do is draw from the prior.
##  A row of the plan (plan/1a_prior_sampling.csv) is one check, for example:
##    flat_r, k = 3, correlation 0.4:  R_squared should follow beta, beta_a = 0.5
##  `quantity` is calculated from the draws; `distribution` is what it should
##  follow:
##    beta      Beta(beta_a, 1)
##    uniform   U(-1, 1)
##    recipe    the prior drawn in another way, in R without Stan
##              (draw_coefficients_from_prior()), where no formula is known
##  A "dataset" is a run of four chains. A check gets more runs until chance explains
##  a gap of at most 1 percentage point to the expected distribution
##  (plan/README.md).
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/seeds.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/summaries.R", local = TRUE)

draws <- 2500 # per chain
recipe_size <- 200000 # draws
percentiles <- c(0.05, 0.25, 0.5, 0.75, 0.95)


## ---- The data --------------------------------------------------------------------------

## Only the predictors matter, and every run has the same ones, with the same
## correlation between every pair. The model ignores the outcome.
prior_only <- function(design, dataset) {
  name <- predictors_name(design$k, design$correlation)
  list(
    x = with_stream_of(
      paste0("prior-only-", sub("_", "-", name)),
      correlated_predictors(design$n, design$k, design$correlation)
    ),
    y = with_stream_of(paste0("prior-only-outcome-", name), rnorm(design$n))
  )
}

## The names of the predictors in the seeds
predictors_name <- function(k, correlation) {
  names <- c(
    `1 0` = "one", `3 0` = "three_uncorrelated", `3 0.4` = "three_correlated",
    `8 0` = "eight", `8 0.4` = "eight_correlated"
  )
  names[[paste(k, correlation)]]
}


## ---- One dataset -----------------------------------------------------------------------

## Draw from the prior, and calculate the row's quantity from the draws. One result
## for R-squared, one per predictor for the partial correlations; `draws` holds them
## all (iterations x chains).
analyse <- function(data, design, dataset) {
  id <- paste("1a", design$method, predictors_name(design$k, design$correlation))
  seed <- seed_of(id) + dataset - 1
  formula <- reformulate(colnames(data$x), response = "y")
  fit <- fit_model(formula, data.frame(y = data$y, data$x), design$method, seed)

  prior_draws <- posterior::as_draws_matrix(fit)
  slopes <- unclass(prior_draws)[, paste0("b_", colnames(data$x)), drop = FALSE]
  sigma <- as.vector(prior_draws[, "sigma"])
  covariance <- covariance_of(data$x)
  values <- switch(design$quantity,
    R_squared = cbind(`R-squared` = r_squared_of(slopes, sigma, covariance)),
    partial_correlations = partial_correlations(slopes / sigma, covariance)
  )

  chains <- sampler_by_chain(fit)
  bind_rows(lapply(colnames(values), function(variable) {
    x <- matrix(values[, variable], ncol = nrow(chains))
    tibble(
      id, seed, variable,
      mean = mean(x), sd = sd(as.vector(x)), ess = posterior::ess_bulk(x), draws = list(x),
      divergent = sum(chains$divergent), chains = list(chains)
    )
  }))
}

fit_model <- function(formula, data, prior, seed) {
  clean_fit(flatcor_brm(
    formula, data,
    prior = prior, other_priors = proper_priors(), sample_prior = "only",
    backend = "cmdstanr", chains = 4, cores = 4, warmup = 1000, iter = 1000 + draws,
    control = list(adapt_delta = 0.8), seed = seed, refresh = 0, silent = 2, sig_figs = 18
  ))
}

## As the Stan model computes it
covariance_of <- function(x) crossprod(scale(x, scale = FALSE)) / nrow(x)

## Each slope in noise units, times the spread its predictor has left after the
## others, turned into a correlation. `slopes`: a row per draw
partial_correlations <- function(slopes, covariance) {
  spread_left <- sqrt(1 / diag(solve(covariance)))
  f <- sweep(slopes, 2, spread_left, "*")
  partial <- f / sqrt(1 + f^2)
  colnames(partial) <- paste("partial correlation of", paste0("x", seq_len(ncol(slopes))))
  partial
}


## ---- How precise -----------------------------------------------------------------------

## The largest gap between the draws and the expected distribution that chance alone
## explains now, per variable (`precision_measure` in the plan). It depends only on the number of
## draws, not on whether they follow the prior.
chance_gap <- function(rows) {
  vapply(split(rows$draws, rows$variable), function(runs) {
    gap_by_chance(posterior::ess_bulk(do.call(cbind, runs)), rows$distribution[1])
  }, numeric(1))
}

## The KS test's critical value: with `ess` independent draws from the right
## distribution, the gap stays below it in 99% of cases. The recipe has a limited
## number of draws too.
gap_by_chance <- function(ess, distribution) {
  if (distribution == "recipe") {
    1.63 * sqrt(1 / ess + 1 / recipe_size)
  } else {
    1.63 / sqrt(ess)
  }
}


## ---- The results tables ----------------------------------------------------------------

## Every check: the gap, and the draws' percentiles next to the expected ones
summarise_study <- function(rows) {
  checks <- rows |>
    group_by(method, k, n, correlation, quantity, variable, distribution, beta_a) |>
    summarise(draws = list(do.call(cbind, draws)), .groups = "drop")
  labels <- c(
    "method", "k", "n", "correlation", "quantity", "variable", "distribution", "beta_a"
  )
  compared <- lapply(seq_len(nrow(checks)), function(i) {
    compare(checks$draws[[i]], expected_of(checks[i, ]), checks[i, labels])
  })
  percentiles <- bind_rows(lapply(compared, `[[`, "percentiles"))
  list(
    gaps = bind_rows(lapply(compared, `[[`, "gaps")),
    percentiles = percentiles,
    beyond_reference = beyond_reference(percentiles, by = c("quantity", "distribution")),
    runs = rows |>
      distinct(task, dataset, divergent) |>
      group_by(task) |>
      summarise(runs = n(), divergent_transitions = sum(divergent))
  )
}

## One variable: the largest gap between the two cumulative distributions (the KS
## distance) next to what chance explains, and its percentiles
compare <- function(x, reference, labels) {
  mcse_at_percentiles <- function(x) {
    vapply(percentiles, function(p) posterior::mcse_quantile(x, probs = p), numeric(1))
  }
  ess <- posterior::ess_bulk(x)
  mcse <- mcse_at_percentiles(x)
  if (is.null(reference$draws)) {
    values <- reference$quantile(percentiles)
  } else { # the recipe's draws have an MCSE too
    values <- quantile(reference$draws, percentiles, names = FALSE)
    mcse <- sqrt(mcse^2 + mcse_at_percentiles(reference$draws)^2)
  }
  gap <- suppressWarnings(ks.test(as.vector(x), reference$cdf %||% reference$draws)$statistic)
  list(
    percentiles = tibble(
      labels, percentile = 100 * percentiles, expected = values,
      estimate = quantile(as.vector(x), percentiles, names = FALSE), mcse,
      distance_in_mcse = (estimate - expected) / mcse
    ),
    gaps = tibble(
      labels, gap = unname(gap), chance_gap = gap_by_chance(ess, labels$distribution),
      ess = round(ess)
    )
  )
}

## The distribution that a variable of one row should follow: its quantiles and
## cumulative probabilities, or for the recipe draws of it
expected_of <- function(row) {
  switch(row$distribution,
    beta = list(
      quantile = function(p) qbeta(p, row$beta_a, 1), cdf = function(x) pbeta(x, row$beta_a, 1)
    ),
    uniform = list(quantile = function(p) qunif(p, -1, 1), cdf = function(x) punif(x, -1, 1)),
    recipe = list(draws = recipe_of(row))
  )
}

recipe_of <- function(row) {
  covariance <- covariance_of(prior_only(row, 1)$x)
  name <- predictors_name(row$k, row$correlation)
  if (name == "three_correlated") name <- "three" # its name in the seeds
  slopes <- with_stream_of(
    paste0("prior-recipe-", row$method, "-", name),
    draw_coefficients_from_prior(recipe_size, covariance, prior = row$method)
  )
  if (row$quantity == "R_squared") return(as.vector(attr(slopes, "R_squared")))
  partial_correlations(slopes, covariance)[, row$variable]
}
