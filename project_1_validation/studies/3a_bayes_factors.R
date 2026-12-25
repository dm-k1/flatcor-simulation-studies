## =====================================================================
##  Study 3a: are the Bayes factors right?
##  What is expected and why: docs/validation_tests.md, study 3a
##
##  The plan (plan/3a_bayes_factors.csv) has a row per prior, size and part. The
##  data come from the prior itself, and the Bayes factor is for x1.
##    half_without_x1   part A, calibration: half the datasets come from the model
##                      without x1, so its posterior probability should be 1/2 on
##                      average
##    all_with_x1       part B: every Bayes factor computed five times, to see
##                      whether bridge sampling's reported error is the real spread
## =====================================================================
library(flatcor)
library(bridgesampling)
library(dplyr)

source("project_1_validation/shared/seeds.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/summaries.R", local = TRUE)
source("project_1_validation/shared/standalone-bayes-factor.R", local = TRUE) # BridgeStan's density

draws <- 10000 # per chain: for bridge sampling ten times those for estimation


## ---- The data (`data` in the plan) ------------------------------------------------------

## Part A: the odd datasets come from the model without x1
half_without_x1 <- function(design, dataset) {
  without_x1 <- dataset %% 2 == 1
  data <- data_from_prior(
    design$prior, design$k, design$n,
    purpose = "calibration", dataset = dataset, without_x1 = without_x1
  )
  c(data, part = "calibration", without_x1 = without_x1)
}

## Part B
all_with_x1 <- function(design, dataset) {
  data <- data_from_prior(
    design$prior, design$k, design$n, purpose = "repeats", dataset = dataset
  )
  c(data, part = "repeats", without_x1 = FALSE)
}


## ---- What is done with one dataset ------------------------------------------------------

## The model with x1 against the model without it: once, or `runs` times with
## fresh posterior draws
analyse <- function(data, design, dataset) {
  frame <- data.frame(y = data$y, data$x)
  with <- reformulate(colnames(data$x), response = "y")
  without <- reformulate(colnames(data$x)[-1], response = "y")

  bind_rows(lapply(seq_len(design$runs), function(run) {
    id <- paste("3a", data$part, design$prior, design$k, design$n, dataset, run)
    bind_cols(
      tibble(
        id, seed = seed_of(id), run, without_x1 = data$without_x1,
        true_r_squared = data$r_squared, true_x1 = data$slopes[[1]]
      ),
      bayes_factor_of(with, without, frame, design$prior, seed_of(id))
    )
  }))
}

## Fit both models, get both marginal likelihoods, and divide them
bayes_factor_of <- function(with, without, data, prior, seed) {
  fit_a <- fit_model(with, data, prior, seed)
  fit_b <- fit_model(without, data, prior, seed + 1)
  bridge_a <- bridge_sampler(bridgestan_density(fit_a, dir = models_folder()), seed = seed)
  bridge_b <- bridge_sampler(bridgestan_density(fit_b, dir = models_folder()), seed = seed + 1)
  log_bf <- bayes_factor(bridge_a, bridge_b, log = TRUE)$bf
  result_row(fit_a, fit_b, bridge_a, bridge_b, log_bf)
}

fit_model <- function(formula, data, prior, seed) {
  clean_fit(flatcor_brm(
    formula, data,
    prior = prior, # flat intercept, 1/sigma: flatcor's reference_priors()
    backend = "cmdstanr", chains = 4, cores = 4, warmup = 1000, iter = 1000 + draws,
    control = list(adapt_delta = 0.95), seed = seed, refresh = 0, silent = 2,
    sig_figs = 18 # with fewer digits a draw near R = 1 is rounded to the bound
  ))
}


## ---- Part A: calibration ----------------------------------------------------------------

## How precise is the mean posterior probability now? (`precision_measure` in the plan)
mcse_of_posterior <- function(rows) mean_posterior(rows)$mcse

## The posterior probability of the model without x1, 1 / (1 + BF10), averaged over
## the datasets: expected 1/2, its prior probability (Schad et al., 2023)
mean_posterior <- function(rows) {
  rows |>
    mutate(posterior_without_x1 = plogis(-log_bf)) |>
    group_by(prior, k, n) |>
    summarise(
      datasets = n(), quantity = "data-averaged posterior", expected = 0.5,
      estimate = mean(posterior_without_x1), mcse = sd(posterior_without_x1) / sqrt(n()),
      .groups = "drop"
    ) |>
    mutate(distance_in_mcse = (estimate - expected) / mcse)
}

## Descriptive: the share of datasets without x1 per bin of log BF10, against the
## mean of 1 / (1 + BF10) there. Bins with fewer than 10 datasets are left out.
calibration_bins <- function(rows) {
  edges <- c(-Inf, -2.5, -2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2, 3, 4, 6, Inf)
  rows |>
    mutate(bin = cut(log_bf, edges), predicted = plogis(-log_bf)) |>
    group_by(prior, k, n, bin) |>
    summarise(
      datasets = n(), quantity = "share without x1, per bin of log BF10",
      expected = mean(predicted), estimate = mean(without_x1),
      mcse = sqrt(sum(predicted * (1 - predicted))) / n(), .groups = "drop"
    ) |>
    filter(datasets >= 10) |>
    mutate(bin = as.character(bin), distance_in_mcse = (estimate - expected) / mcse)
}

## Descriptive: a logistic line of "without x1" on log BF01, expected intercept 0
## and slope 1. Only datasets with a Bayes factor near 1 inform it.
calibration_line <- function(rows) {
  rows |>
    group_by(prior, k, n) |>
    group_modify(function(rows, key) {
      # extreme Bayes factors give fitted probabilities of 0 or 1: harmless
      fit <- suppressWarnings(glm(without_x1 ~ I(-log_bf), family = binomial, data = rows))
      coefficients <- summary(fit)$coefficients
      tibble(
        datasets = nrow(rows), quantity = c("calibration intercept", "calibration slope"),
        expected = c(0, 1), estimate = coefficients[, 1], mcse = coefficients[, 2]
      )
    }) |>
    ungroup() |>
    mutate(distance_in_mcse = (estimate - expected) / mcse)
}


## ---- Part B: bridge sampling's error ----------------------------------------------------

## How precise is the ratio of real and reported error now? (`precision_measure` in the plan)
mcse_of_spread <- function(rows) spread_of_runs(rows)$mcse

## The spread over the runs (pooled SD) against the reported error (root mean
## square): expected ratio 1. Its MCSE is the relative SE of a pooled SD.
spread_of_runs <- function(rows) {
  rows |>
    group_by(prior, k, n, runs, dataset) |>
    summarise(variance = var(log_bf), squared_error = mean(error^2), .groups = "drop") |>
    group_by(prior, k, n, runs) |>
    summarise(
      datasets = n(), pooled_sd = sqrt(mean(variance)),
      reported_error = sqrt(mean(squared_error)), .groups = "drop"
    ) |>
    mutate(
      quantity = "spread of repeated log BFs / reported error", expected = 1,
      estimate = pooled_sd / reported_error, mcse = estimate / sqrt(2 * datasets * (runs - 1)),
      distance_in_mcse = (estimate - expected) / mcse
    )
}

## One factor over every row of part B: studies 1b and 3b correct their
## reported errors with it
bridge_shortfall <- function(rows) {
  per_dataset <- rows |>
    group_by(prior, k, n, dataset) |>
    summarise(variance = var(log_bf), squared_error = mean(error^2), .groups = "drop")
  sqrt(mean(per_dataset$variance)) / sqrt(mean(per_dataset$squared_error))
}


## ---- The results tables -----------------------------------------------------------------

summarise_study <- function(rows) {
  calibration <- filter(rows, data == "half_without_x1")
  repeats <- filter(rows, data == "all_with_x1")
  tables <- list(
    data_averaged_posterior = mean_posterior(calibration),
    calibration_bins = calibration_bins(calibration),
    calibration_line = calibration_line(calibration),
    repeated_runs = spread_of_runs(repeats)
  )
  c(tables, list(
    bridge_shortfall = bridge_shortfall(repeats),
    beyond_reference = beyond_reference(bind_rows(tables)),
    diagnostics = calibration |>
      group_by(prior, k, n) |>
      summarise(
        datasets = n(), median_error = median(error), largest_error = max(error),
        fits_with_divergences = sum(divergent > 0), divergent_transitions = sum(divergent),
        .groups = "drop"
      )
  ))
}
