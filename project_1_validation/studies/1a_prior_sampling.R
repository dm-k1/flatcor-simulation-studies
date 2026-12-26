## =====================================================================
##  Study 1a: does the software draw the prior it claims?
##  What is expected and why: docs/validation_tests.md, study 1a
##
##  flatcor's model runs without data, so all it can do is draw from the prior.
##  A row of the plan (plan/1a_prior_sampling.csv) is one check, for example:
##    flat_r, k = 3, correlation 0.4:  R_squared should follow beta, beta_a = 0.5
##    1. draw from the prior                              analyse()
##    2. calculate `quantity` from the draws              analyse()
##    3. the largest gap to the `distribution` it should
##       follow, next to the gap that chance explains     summarise_study()
##  A "dataset" is a run of four chains. A check gets more runs until chance explains
##  a gap of at most 1 percentage point (plan/README.md).
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/seeds.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)

recipe_size <- 200000 # draws


## ---- The data --------------------------------------------------------------------------

## Only the predictors matter, and every run has the same ones, with the same
## correlation between every pair. The model ignores the outcome.
prior_only <- function(condition, dataset) {
  with_seed_of(
    "data",
    condition[c("k", "n", "correlation")],
    code = list(
      x = correlated_predictors(condition$n, condition$k, condition$correlation),
      y = rnorm(condition$n)
    )
  )
}


## ---- One dataset -----------------------------------------------------------------------

## A row for R-squared, or one per partial correlation. `draws` holds its 10,000
## draws (iterations x chains).
analyse <- function(condition, data, dataset) {
  seed <- seed_of("fit", condition, dataset)
  fit <- clean_fit(flatcor_brm(
    reformulate(colnames(data$x), response = "y"),
    data.frame(y = data$y, data$x),
    prior = condition$method,
    other_priors = proper_priors(),
    sample_prior = "only",
    backend = "cmdstanr",
    chains = 4,
    cores = 4,
    warmup = 1000,
    iter = 3500,
    control = list(adapt_delta = 0.8),
    seed = seed,
    refresh = 0,
    silent = 2,
    sig_figs = 18
  ))

  all <- unclass(posterior::as_draws_matrix(all_draws_of(fit)))
  values <- switch(
    condition$quantity,
    R_squared = all[, "R_squared", drop = FALSE],
    partial_correlations = partial_correlations(
      all[, paste0("b_", colnames(data$x))] / all[, "sigma"],
      covariance_of(data$x)
    )
  )
  draws <- lapply(colnames(values), function(variable) matrix(values[, variable], ncol = 4))
  tibble(
    seed,
    variable = colnames(values),
    ess = vapply(draws, effective_draws, 1),
    divergent = divergent_transitions(fit),
    draws
  )
}

## Each slope in noise units, times the spread its predictor has left after the
## others, turned into a correlation. `slopes`: a row per draw
partial_correlations <- function(slopes, covariance) {
  f <- sweep(slopes, 2, sqrt(1 / diag(solve(covariance))), "*")
  colnames(f) <- paste0("partial correlation of x", seq_len(ncol(f)))
  f / sqrt(1 + f^2)
}

## As the Stan model computes it
covariance_of <- function(x) crossprod(scale(x, scale = FALSE)) / nrow(x)


## ---- How precise -----------------------------------------------------------------------

## The largest gap to the expected distribution that chance alone explains now, per
## variable (`precision_measure` in the plan). It depends only on the number of draws,
## not on whether they follow the prior.
chance_gap <- function(results) {
  vapply(
    split(results$draws, results$variable),
    function(runs) {
      gap_by_chance(effective_draws(do.call(cbind, runs)), results$distribution[1])
    },
    numeric(1)
  )
}

## Stan's draws are related to each other, and how much that matters differs along the
## curve. This is the smallest number of effective draws at its three quartiles.
effective_draws <- function(x) min(posterior::ess_quantile(x, probs = c(0.25, 0.5, 0.75)))

## The KS test's critical value: with this many independent draws from the right
## distribution, the gap stays below it in 99% of cases. The recipe has a limited
## number of draws too.
gap_by_chance <- function(ess, distribution) {
  1.63 * sqrt(1 / ess + if (distribution == "recipe") 1 / recipe_size else 0)
}


## ---- The results tables ----------------------------------------------------------------

## One table: per variable the gap that was found, and the gap that chance explains
summarise_study <- function(results) {
  gaps <- results |>
    group_by(method, k, n, correlation, quantity, distribution, beta_a, variable) |>
    group_modify(function(results, check) {
      x <- do.call(cbind, results$draws)
      tibble(
        runs = nrow(results),
        divergent = sum(results$divergent),
        ess = effective_draws(x),
        gap = largest_gap(x, check),
        chance_gap = gap_by_chance(ess, check$distribution)
      )
    }) |>
    ungroup()
  list(gaps = gaps)
}

## The largest gap between the cumulative distribution of the draws and the one they
## should follow (the KS distance)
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

## One predictor's partial correlation when R-squared follows Beta(a, 1) and is divided
## over k predictors without preference: its cumulative distribution, exact up to the
## numerical average over R-squared. The predictor's share t^2 follows
## Beta(1/2, (k - 1) / 2), and the partial correlation is f t / sqrt(1 + f^2 t^2), with
## f^2 = R^2 / (1 - R^2).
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

## Independent flat partial r has no formula for R-squared with several predictors, so
## its prior is drawn in another way, in R without Stan
recipe_of <- function(check) {
  covariance <- covariance_of(prior_only(check, 1)$x)
  slopes <- with_seed_of("recipe", check[c("method", "k", "n", "correlation")], code = {
    draw_coefficients_from_prior(recipe_size, covariance, prior = check$method)
  })
  as.vector(attr(slopes, "R_squared"))
}
