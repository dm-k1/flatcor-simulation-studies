## =====================================================================
##  Study 2b: how close are the estimates to a known truth?
##  What is expected and why: docs/validation_tests.md, study 2b
##
##  The plan (plan/2b_estimation.csv) has a row per kind of data and method:
##  flatcor's four priors, the defaults JZS and Zellner-Siow, and least squares. The
##  seven methods get the same datasets and are measured together, because the
##  prediction error is compared with that of least squares.
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/seeds.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/flatcor.R", local = TRUE)
source("project_1_validation/shared/summaries.R", local = TRUE)

draws <- 1000 # per chain
methods <- c(names(names_in_seeds), "OLS")


## ---- The data --------------------------------------------------------------------------

## Fixed true slopes, noise SD 1: x1's is given; the others are "sparse" (one of
## 0.3, the rest 0) or "dense" (all 0.1)
known_slopes <- function(design, dataset) {
  k <- design$k
  id <- sprintf(
    "known-slopes-k%d-n%d-rho%.1f-%s-slope%.1f-r%d",
    k, design$n, design$correlation, design$others, design$slope_x1, dataset
  )
  others <- if (design$others == "sparse") c(0.3, rep(0, k - 2)) else rep(0.1, k - 1)
  slopes <- c(design$slope_x1, others)
  with_stream_of(id, {
    x <- correlated_predictors(design$n, k, design$correlation)
    list(id = id, x = x, y = drop(x %*% slopes) + rnorm(design$n), slopes = slopes)
  })
}


## ---- One dataset -----------------------------------------------------------------------

## x1's estimate and 95% interval by one method, and the error in predicting new
## data, (b - beta)' Sigma (b - beta)
analyse <- function(data, design, dataset) {
  frame <- data.frame(data$x, y = data$y)
  formula <- reformulate(colnames(data$x), response = "y")
  fitted <- switch(design$method,
    `JZS default` = with_bayesfactor(formula, frame, sqrt(2) / 4, paste(data$id, "JZS")),
    `Zellner-Siow` = with_bayesfactor(formula, frame, 1, paste(data$id, "ZS")),
    OLS = with_least_squares(formula, frame),
    with_flatcor(formula, frame, design$method, seed_of(data$id, names_in_seeds[[design$method]]))
  )

  covariance <- matrix(design$correlation, design$k, design$k)
  diag(covariance) <- 1
  error <- fitted$slopes - data$slopes
  tibble(
    id = data$id, estimate = fitted$slopes[[1]],
    lower = fitted$interval[1], upper = fitted$interval[2],
    prediction_error = drop(t(error) %*% covariance %*% error),
    divergent = fitted$divergent, variables = list(fitted$variables)
  )
}

with_flatcor <- function(formula, data, prior, seed) {
  fit <- fit_model(formula, data, prior, seed, draws)
  slopes <- posterior::as_draws_matrix(fit)[, paste0("b_", all.vars(formula)[-1])]
  of_draws(slopes, all_draws_of(fit), divergent = sum(sampler_by_chain(fit)$divergent))
}

with_bayesfactor <- function(formula, data, scale, id) {
  posterior <- with_stream_of(id, as.matrix(BayesFactor::lmBF(
    formula, data,
    rscaleCont = scale, posterior = TRUE, iterations = 4 * draws, progress = FALSE
  )))
  of_draws(posterior[, all.vars(formula)[-1]], posterior::as_draws_matrix(posterior))
}

with_least_squares <- function(formula, data) {
  fit <- lm(formula, data)
  table <- cbind(summary(fit)$coefficients, confint(fit))
  colnames(table) <- c("mean", "sd", "t", "p", "q2.5", "q97.5")
  list(
    slopes = coef(fit)[-1], interval = unname(confint(fit)["x1", ]), divergent = NA,
    variables = data.frame(variable = rownames(table), table, row.names = NULL)
  )
}

of_draws <- function(slopes, all_draws, divergent = NA) {
  slopes <- unclass(slopes)
  list(
    slopes = colMeans(slopes), interval = quantile(slopes[, 1], c(0.025, 0.975), names = FALSE),
    divergent = divergent, variables = summary_of_draws(all_draws)
  )
}


## ---- How precise -----------------------------------------------------------------------

## How precise are the bias, the coverage and the prediction error of every
## method now? (`precision_measure` in the plan) Each has its own target.
mcse_of_estimates <- function(rows) {
  table <- estimates_of(rows)
  targets <- c(
    bias = rows$precision_target_bias[1], coverage = rows$precision_target_coverage[1],
    prediction = rows$precision_target_prediction[1]
  )
  data.frame(precision = table$mcse, target = unname(targets[table$measure]))
}

estimates_of <- function(rows) {
  rows |>
    group_by(k, n, correlation, others) |>
    group_modify(function(rows, cell) {
      bind_rows(bias_and_coverage(rows), prediction(rows, cell))
    }) |>
    ungroup() |>
    mutate(distance_in_mcse = (estimate - expected) / mcse)
}

bias_and_coverage <- function(rows) {
  truth <- rows$slope_x1[1]
  per_method <- rows |>
    group_by(method = factor(method, methods)) |>
    summarise(
      datasets = n(), bias = (mean(estimate) - truth) / truth,
      bias_mcse = sd(estimate) / sqrt(n()) / truth, covered = mean(lower <= truth & truth <= upper)
    )
  bind_rows(
    transmute(
      per_method, method = as.character(method), measure = "bias",
      quantity = "bias of x1 (share of its slope)", expected = 0, estimate = bias, mcse = bias_mcse
    ),
    transmute(
      per_method, method = as.character(method), measure = "coverage",
      quantity = "coverage of x1's 95% interval", expected = 0.95, estimate = covered,
      mcse = mcse_of_proportion(covered, datasets)
    )
  )
}

## The Agresti-Coull adjusted proportion: a share of 0 or 1 does not get an MCSE of 0
mcse_of_proportion <- function(p, n) {
  adjusted <- (p * n + 2) / (n + 4)
  sqrt(adjusted * (1 - adjusted) / (n + 4))
}

## The mean prediction error, as a share of least squares'. The MCSE is from
## resampling datasets, the same ones for every method; every cell has its own
## random stream.
prediction <- function(rows, cell) {
  in_all <- names(which(table(rows$dataset) == length(methods))) # none failed
  rows <- rows |>
    filter(dataset %in% in_all) |>
    arrange(dataset)
  errors <- split(rows$prediction_error, rows$method)
  label <- with(cell, sprintf("k = %d, n = %d, rho = %.1f, %s", k, n, correlation, others))
  resamples <- with_stream_of(paste("2b-bootstrap", label), {
    replicate(1000, sample(length(errors$OLS), replace = TRUE), simplify = FALSE)
  })
  bind_rows(lapply(setdiff(methods, "OLS"), function(method) {
    ratio <- function(i) mean(errors[[method]][i]) / mean(errors$OLS[i])
    tibble(
      method, measure = "prediction", quantity = "prediction error / OLS", expected = 1,
      estimate = ratio(seq_along(errors$OLS)), mcse = sd(vapply(resamples, ratio, numeric(1)))
    )
  }))
}


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(rows) {
  estimates <- estimates_of(rows)
  list(
    estimates = select(estimates, -measure),
    beyond_reference = beyond_reference(estimates, by = c("quantity", "method")),
    divergences = rows |>
      filter(method %in% flatcor_priors) |>
      group_by(method) |>
      summarise(
        fits = n(), fits_with_divergences = sum(divergent > 0),
        divergent_transitions = sum(divergent)
      )
  )
}
