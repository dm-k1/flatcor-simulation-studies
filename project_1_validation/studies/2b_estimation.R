## =====================================================================
##  Study 2b: how close are the estimates to a known truth?
##  What is expected and why: docs/validation_tests.md, study 2b
##
##  What runs is at the end: simulation(). A row of its design is one kind of
##  data. Six methods get the same datasets, each on its own worker: flatcor's
##  four priors, and the defaults JZS and Zellner-Siow. Each has least squares
##  (OLS) next to it, to compare with.
##    1. data with known slopes                           known_slopes()
##    2. every slope's estimate and 95% interval,
##       one method and OLS                               estimated_slopes()
##    3. enough datasets to know the interval score       mcse_of_score()
##    4. each method against OLS; bias and coverage       estimate_tables()
## =====================================================================
library(SimScheduler)
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/methods.R", local = TRUE)

chains <- 4
draws <- 1000 # per chain


## ---- The data ---------------------------------------------------------------

## x1 and x2 are the true slopes and, with more predictors than that, `others`
## for each of them. Noise SD 1.
known_slopes <- function(n, k, correlation, x1, x2, others = NULL) {
  true_slopes <- c(x1, x2, if (k > 2) rep(others, k - 2))
  x <- correlated_predictors(n, k, correlation)
  list(
    observed = data.frame(x, y = drop(x %*% true_slopes) + rnorm(n)),
    true_slopes = setNames(true_slopes, colnames(x)),
    covariance = correlation_matrix(k, correlation)
  )
}


## ---- The analysis -----------------------------------------------------------

## With one of all_models, in shared/methods.R: a row per slope, with everything
## the results are calculated from. The true value, the estimate (posterior
## mean), its SD and the 95% interval. The same in every row: the error in
## predicting new data, (b - beta)' Sigma (b - beta). The columns ols_... are
## those of least squares on the same data (`ols_sd`: the standard error).
estimated_slopes <- function(data, method) {
  formula <- reformulate(names(data$true_slopes), response = "y")
  model <- method(
    formula,
    data$observed,
    chains = chains,
    iter = 1000 + draws
  )
  slopes <- slopes_of(model, names(data$true_slopes))
  ols <- with_least_squares(formula, data$observed)
  prediction_error <- function(estimate) {
    error <- estimate - data$true_slopes
    drop(t(error) %*% data$covariance %*% error)
  }
  list(
    measured = tibble(
      slope = names(data$true_slopes),
      truth = unname(data$true_slopes),
      select(slopes, estimate, lower, upper),
      ols_estimate = ols$estimate,
      ols_lower = ols$lower,
      ols_upper = ols$upper
    ),
    other = tibble(
      select(slopes, seed, sd, divergent),
      prediction_error = prediction_error(slopes$estimate),
      ols_sd = ols$sd,
      ols_prediction_error = prediction_error(ols$estimate)
    )
  )
}

## The posterior of every slope. A model of BayesFactor has no draws yet
slopes_of <- function(model, slopes) {
  if (inherits(model, "brmsfit")) {
    all_draws <- unclass(posterior::as_draws_matrix(model))
    posterior <- all_draws[, paste0("b_", slopes), drop = FALSE]
    seed <- attr(model, "seed")
    divergent <- divergent_transitions(model)
  } else {
    seed <- new_seed()
    posterior <- withr::with_seed(
      seed,
      BayesFactor::posterior(
        model,
        iterations = chains * draws,
        progress = FALSE
      )
    )
    posterior <- as.matrix(posterior)[, slopes, drop = FALSE]
    divergent <- NA
  }
  posterior <- unname(posterior)
  tibble(
    estimate = colMeans(posterior),
    sd = apply(posterior, 2, sd),
    lower = apply(posterior, 2, quantile, 0.025, names = FALSE),
    upper = apply(posterior, 2, quantile, 0.975, names = FALSE),
    seed,
    divergent
  )
}

with_least_squares <- function(formula, data) {
  fit <- lm(formula, data)
  interval <- unname(confint(fit)[-1, , drop = FALSE])
  tibble(
    estimate = unname(coef(fit)[-1]),
    sd = unname(sqrt(diag(vcov(fit)))[-1]),
    lower = interval[, 1],
    upper = interval[, 2]
  )
}


## ---- How precise ------------------------------------------------------------

## Of every method's interval score as a share of OLS's
mcse_of_score <- function(results) {
  against_ols(scores_per_fit(results), "interval_score")$mcse
}

## The score of a 95% interval (Gneiting & Raftery, 2007, eq. 43): its width,
## plus a penalty of 2 / 0.05 = 40 times the distance by which it misses the
## true value. Lower is better.
interval_score <- function(lower, upper, truth) {
  missed_by <- pmax(lower - truth, truth - upper, 0)
  (upper - lower) + 2 / 0.05 * missed_by
}

## A row per fit: the mean score over all its slopes, and that of OLS on the
## same data
scores_per_fit <- function(results) {
  results |>
    group_by(method, dataset) |>
    summarise(
      interval_score = mean(interval_score(lower, upper, truth)),
      ols_interval_score = mean(interval_score(ols_lower, ols_upper, truth)),
      .groups = "drop"
    )
}

## The same with what explains the score
per_fit <- function(results) {
  results |>
    group_by(method, dataset) |>
    summarise(
      width = mean(upper - lower),
      prediction_error = first(prediction_error),
      ols_width = mean(ols_upper - ols_lower),
      ols_prediction_error = first(ols_prediction_error),
      divergent = first(divergent),
      .groups = "drop"
    ) |>
    left_join(scores_per_fit(results), by = c("method", "dataset"))
}

## The mean of a column as a share of OLS's mean. The MCSE is that of a ratio of
## two means over the same datasets.
against_ols <- function(fits, column) {
  fits |>
    rename(value = all_of(column), ols = all_of(paste0("ols_", column))) |>
    summarise(
      expected = 1,
      estimate = mean(value) / mean(ols),
      mcse = sd(value - estimate * ols) / sqrt(n()) / mean(ols),
      .by = method
    )
}


## ---- The results tables -----------------------------------------------------

## The interval score is the main result; the others explain it
estimate_tables <- function(results) {
  estimates <- results |>
    group_by(k, n, correlation, slopes) |>
    group_modify(function(results, kind) {
      fits <- per_fit(results)
      x1 <- with_ols_once(filter(results, slope == "x1"))
      bind_rows(
        "interval score / OLS" = against_ols(fits, "interval_score"),
        "interval width / OLS" = against_ols(fits, "width"),
        "prediction error / OLS" = against_ols(fits, "prediction_error"),
        "bias of x1 (share of its slope)" = bias(x1),
        "coverage of x1's 95% interval" = coverage(x1),
        .id = "quantity"
      ) |>
        left_join(
          summarise(
            x1,
            datasets = n(),
            divergent = sum(divergent),
            .by = method
          ),
          by = "method"
        )
    }) |>
    ungroup() |>
    mutate(distance_in_mcse = (estimate - expected) / mcse)
  list(estimates = estimates)
}

## OLS as a method of its own. It is next to every method with the same numbers,
## so from one
with_ols_once <- function(x1) {
  one <- filter(x1, method == first(method))
  ols <- transmute(
    one,
    method = "OLS",
    truth,
    estimate = ols_estimate,
    lower = ols_lower,
    upper = ols_upper,
    divergent = NA
  )
  bind_rows(x1, ols)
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
    estimate = mean(lower <= truth & truth <= upper),
    mcse = SimScheduler::mcse_proportion(lower <= truth & truth <= upper),
    .by = method
  )
}


## ---- What runs --------------------------------------------------------------

## x2: the true slope of x2; others: that of every predictor after it (NA: there
## are none)
with_slopes <- function(
  name,
  k,
  x2,
  others = NA,
  n = c(50, 200),
  correlation = c(0, 0.7)
) {
  create_design(
    n = n,
    k = k,
    correlation = correlation,
    x1 = 0.2,
    x2 = x2,
    others = others,
    label_slopes = name
  )
}

design <- rbind(
  with_slopes("sparse", k = 2, x2 = 0.3),
  with_slopes("dense", k = 2, x2 = 0.1),
  with_slopes("sparse", k = 10, x2 = 0.3, others = 0),
  with_slopes("dense", k = 10, x2 = 0.1, others = 0.1)
)

## For the smoke test: two and ten predictors, and one dataset so large that
## every method must find its slopes
small <- rbind(
  with_slopes("sparse", k = 2, x2 = 0.3, n = 50, correlation = 0),
  with_slopes("dense", k = 2, x2 = 0.1, n = 50, correlation = 0),
  with_slopes("sparse", k = 10, x2 = 0.3, others = 0, n = 50, correlation = 0),
  with_slopes("sparse", k = 2, x2 = 0.3, n = 10000, correlation = 0)
)

## Why these numbers: README.md in this folder
simulation(
  design = design,
  generate = known_slopes,
  analyse = estimated_slopes,
  stop_rule = mcse_of_score,
  target = 0.0255,
  first_datasets = 475,
  batch = 25,
  summarise = estimate_tables,
  methods = all_models,
  small = small
)
