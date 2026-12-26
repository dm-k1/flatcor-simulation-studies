## =====================================================================
##  Study 2b: how close are the estimates to a known truth?
##  What is expected and why: docs/validation_tests.md, study 2b
##
##  A row of the plan (plan/2b_estimation.csv) is one method on one kind of data:
##  flatcor's four priors, the defaults JZS and Zellner-Siow, and least squares (OLS).
##    1. data with known slopes                                 known_slopes()
##    2. every slope's estimate and 95% interval                analyse()
##    3. enough datasets to know the interval score             mcse_of_score()
##    4. each method against OLS; bias and coverage             summarise_study()
##  The seven methods get the same datasets and are measured together, because they are
##  compared with OLS.
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/seeds.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/flatcor.R", local = TRUE)

draws <- 1000 # per chain
methods <- c(flatcor_priors, "JZS default", "Zellner-Siow", "OLS")


## ---- The data --------------------------------------------------------------------------

## Fixed true slopes, noise SD 1: x1's is given; the others are "sparse" (one of
## 0.3, the rest 0) or "dense" (all 0.1)
known_slopes <- function(condition, dataset) {
  k <- condition$k
  others <- if (condition$others == "sparse") c(0.3, rep(0, k - 2)) else rep(0.1, k - 1)
  slopes <- c(condition$slope_x1, others)
  with_seed_of("data", without(condition, "method"), dataset, code = {
    x <- correlated_predictors(condition$n, k, condition$correlation)
    list(x = x, y = drop(x %*% slopes) + rnorm(condition$n), slopes = slopes)
  })
}


## ---- One dataset -----------------------------------------------------------------------

## A row per slope, with everything the results are calculated from: the true value, the
## estimate (posterior mean), its SD (OLS: standard error) and the 95% interval. The same in
## every row of a fit: the error in predicting new data, (b - beta)' Sigma (b - beta).
analyse <- function(condition, data, dataset) {
  frame <- data.frame(data$x, y = data$y)
  formula <- reformulate(colnames(data$x), response = "y")
  seed <- seed_of("fit", condition, dataset)
  slopes <- switch(
    condition$method,
    `JZS default` = with_bayesfactor(formula, frame, sqrt(2) / 4, seed),
    `Zellner-Siow` = with_bayesfactor(formula, frame, 1, seed),
    OLS = with_least_squares(formula, frame),
    with_flatcor(formula, frame, condition$method, seed)
  )

  covariance <- matrix(condition$correlation, condition$k, condition$k)
  diag(covariance) <- 1
  error <- slopes$estimate - data$slopes
  tibble(
    seed,
    slope = colnames(data$x),
    truth = data$slopes,
    slopes,
    prediction_error = drop(t(error) %*% covariance %*% error)
  )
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


## ---- How precise -----------------------------------------------------------------------

## Of every method's interval score as a share of OLS's (`precision_measure` in the plan)
mcse_of_score <- function(results) against_ols(per_fit(results), "interval_score")$mcse

## The score of a 95% interval (Gneiting & Raftery, 2007, eq. 43): its width, plus a
## penalty of 2 / 0.05 = 40 times the distance by which it misses the true value. Lower is
## better.
interval_score <- function(lower, upper, truth) {
  missed_by <- pmax(lower - truth, truth - upper, 0)
  (upper - lower) + 2 / 0.05 * missed_by
}

## A row per fit: the means over all its slopes
per_fit <- function(results) {
  results |>
    group_by(method, dataset) |>
    summarise(
      interval_score = mean(interval_score(lower, upper, truth)),
      width = mean(upper - lower),
      prediction_error = first(prediction_error),
      divergent = first(divergent),
      .groups = "drop"
    )
}

## The mean of a column as a share of OLS's mean, on the datasets that no method failed
## on. The MCSE is that of a ratio of two means over the same datasets.
against_ols <- function(fits, column) {
  complete <- names(which(table(fits$dataset) == length(methods)))
  fits <- arrange(filter(fits, dataset %in% complete), dataset)
  values <- split(fits[[column]], fits$method)
  bind_rows(lapply(setdiff(methods, "OLS"), function(method) {
    ratio <- mean(values[[method]]) / mean(values$OLS)
    tibble(
      method,
      expected = 1,
      estimate = ratio,
      mcse = sd(values[[method]] - ratio * values$OLS) / sqrt(length(values$OLS)) / mean(values$OLS)
    )
  }))
}


## ---- The results tables ----------------------------------------------------------------

## The interval score is the main result; the others explain it
summarise_study <- function(results) {
  estimates <- results |>
    group_by(k, n, correlation, others) |>
    group_modify(function(results, kind) {
      fits <- per_fit(results)
      bind_rows(
        "interval score / OLS" = against_ols(fits, "interval_score"),
        "interval width / OLS" = against_ols(fits, "width"),
        "prediction error / OLS" = against_ols(fits, "prediction_error"),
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
    mcse = mcse_of_proportion(estimate, n()),
    .by = method
  )
}

## The Agresti-Coull adjusted proportion: a share of 0 or 1 does not get an MCSE of 0
mcse_of_proportion <- function(p, n) {
  adjusted <- (p * n + 2) / (n + 4)
  sqrt(adjusted * (1 - adjusted) / (n + 4))
}
