## =====================================================================
##  Study 2b: how close are the estimates to a known truth?
##  What is expected and why: docs/validation_tests.md, study 2b
##
##  A row of the plan (plan/2b_estimation.csv) is one kind of data. Every dataset is
##  analysed with seven methods: flatcor's four priors, the defaults JZS and Zellner-Siow,
##  and least squares (OLS).
##    1. data with known slopes
##    2. every slope's estimate and 95% interval, per method    estimated_slopes()
##    3. enough datasets to know the interval score             estimates()
##    4. each method against OLS; bias and coverage             summarise_study()
## =====================================================================
library(flatcor)
library(dplyr)
library(SimScheduler) # bootstrap_mcse(), mcse_proportion()

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/flatcor.R", local = TRUE)

draws <- 1000 # per chain
methods <- c(flatcor_priors, "JZS default", "Zellner-Siow", "OLS")


## ---- One dataset -----------------------------------------------------------------------

## The true slopes: x1, x2 and, with more predictors than that, `others` for each of them.
## Noise SD 1. A row per method and slope, with everything the results are calculated from:
## the true value, the estimate (posterior mean), its SD (OLS: standard error) and the 95%
## interval. The same in every row of a fit: the error in predicting new data,
## (b - beta)' Sigma (b - beta).
estimated_slopes <- function(n, k, correlation, x1, x2, others = NULL) {
  true_slopes <- c(x1, x2, if (k > 2) rep(others, k - 2))
  x <- correlated_predictors(n, k, correlation)
  data <- data.frame(x, y = drop(x %*% true_slopes) + rnorm(n))

  formula <- reformulate(colnames(x), response = "y")
  covariance <- correlation_matrix(k, correlation)
  seeds <- setNames(new_seeds(length(methods)), methods)
  results <- bind_rows(lapply(methods, function(method) {
    seed <- seeds[[method]]
    slopes <- switch(
      method,
      `JZS default` = with_bayesfactor(formula, data, sqrt(2) / 4, seed),
      `Zellner-Siow` = with_bayesfactor(formula, data, 1, seed),
      OLS = with_least_squares(formula, data),
      with_flatcor(formula, data, method, seed)
    )
    error <- slopes$estimate - true_slopes
    tibble(
      method,
      slope = colnames(x),
      truth = true_slopes,
      slopes,
      seed,
      prediction_error = drop(t(error) %*% covariance %*% error)
    )
  }))
  main <- c("method", "slope", "truth", "estimate", "lower", "upper")
  list(measured = results[main], other = select(results, -all_of(main)), data = data)
}

with_flatcor <- function(formula, data, prior, seed) {
  fit <- fit_model(formula, data, prior, seed, draws)
  slopes <- posterior::as_draws_matrix(fit)[, paste0("b_", all.vars(formula)[-1])]
  of_draws(slopes, divergent = divergent_transitions(fit))
}

with_bayesfactor <- function(formula, data, scale, seed) {
  posterior <- withr::with_seed(
    seed,
    as.matrix(BayesFactor::lmBF(
      formula,
      data,
      rscaleCont = scale,
      posterior = TRUE,
      iterations = 4 * draws,
      progress = FALSE
    ))
  )
  of_draws(posterior[, all.vars(formula)[-1]], divergent = NA)
}

with_least_squares <- function(formula, data) {
  fit <- lm(formula, data)
  interval <- unname(confint(fit)[-1, ])
  tibble(
    estimate = unname(coef(fit)[-1]),
    sd = unname(sqrt(diag(vcov(fit)))[-1]),
    lower = interval[, 1],
    upper = interval[, 2],
    divergent = NA
  )
}

of_draws <- function(slopes, divergent) {
  slopes <- unname(unclass(slopes))
  tibble(
    estimate = colMeans(slopes),
    sd = apply(slopes, 2, sd),
    lower = apply(slopes, 2, quantile, 0.025, names = FALSE),
    upper = apply(slopes, 2, quantile, 0.975, names = FALSE),
    divergent
  )
}


## ---- The estimates ---------------------------------------------------------------------

## Every method's interval score as a share of OLS's
estimates <- function(results) {
  results$interval_score <- interval_score(results$lower, results$upper, results$truth)
  against_ols(results, "interval_score")
}

## The mean of a column as a share of OLS's mean over the same datasets
against_ols <- function(results, column) {
  means <- tapply(results[[column]], results$method, mean)
  others <- setdiff(methods, "OLS")
  means[others] / means[["OLS"]]
}

## The score of a 95% interval (Gneiting & Raftery, 2007, eq. 43): its width, plus a
## penalty of 2 / 0.05 = 40 times the distance by which it misses the true value. Lower is
## better.
interval_score <- function(lower, upper, truth) {
  missed_by <- pmax(lower - truth, truth - upper, 0)
  (upper - lower) + 2 / 0.05 * missed_by
}


## ---- The results tables ----------------------------------------------------------------

## The interval score is the main result; the others explain it
summarise_study <- function(results) {
  estimates <- results |>
    group_by(k, n, correlation, slopes) |>
    group_modify(function(results, kind) {
      fits <- per_fit(results)
      bind_rows(
        "interval score / OLS" = ratio(fits, "interval_score"),
        "interval width / OLS" = ratio(fits, "width"),
        "prediction error / OLS" = ratio(fits, "prediction_error"),
        "bias of x1 (share of its slope)" = bias(filter(results, slope == "x1")),
        "coverage of x1's 95% interval" = coverage(filter(results, slope == "x1")),
        .id = "quantity"
      ) |>
        left_join(
          summarise(fits, datasets = n(), divergent = sum(divergent), .by = method),
          by = "method"
        )
    }) |>
    ungroup() |>
    mutate(distance_in_mcse = (estimate - expected) / mcse)
  list(estimates = estimates)
}

## A row per fit: the means over its slopes
per_fit <- function(results) {
  summarise(
    results,
    interval_score = mean(interval_score(lower, upper, truth)),
    width = mean(upper - lower),
    prediction_error = first(prediction_error),
    divergent = first(divergent),
    .by = c(method, dataset)
  )
}

ratio <- function(fits, column) {
  share <- function(fits) against_ols(fits, column)
  estimate <- share(fits)
  tibble(
    method = names(estimate),
    expected = 1,
    estimate = as.vector(estimate),
    mcse = bootstrap_mcse(fits, share)
  )
}

bias <- function(x1) {
  summarise(
    x1,
    expected = 0,
    mcse = sd(estimate / truth) / sqrt(n()),
    estimate = mean(estimate / truth) - 1,
    .by = method
  )
}

coverage <- function(x1) {
  summarise(
    x1,
    expected = 0.95,
    mcse = mcse_proportion(lower <= truth & truth <= upper),
    estimate = mean(lower <= truth & truth <= upper),
    .by = method
  )
}
