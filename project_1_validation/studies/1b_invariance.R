## =====================================================================
##  Study 1b: is the Bayes factor invariant to units and coding?
##  What is expected and why: docs/validation_tests.md, study 1b
##
##  The plan (plan/1b_invariance.csv) has a row per prior. Every dataset is
##  rescaled and recoded, which should leave its Bayes factors unchanged.
## =====================================================================
library(flatcor)
library(bridgesampling)
library(dplyr)

source("project_1_validation/shared/seeds.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/flatcor.R", local = TRUE)
source("project_1_validation/shared/summaries.R", local = TRUE)
source("project_1_validation/shared/standalone-bayes-factor.R", local = TRUE) # BridgeStan's density


## ---- The data --------------------------------------------------------------------------

## An ordinary regression like the package's example, in three versions: predictors
## with correlation .4, slopes 0.3, 0.2 and 0, noise SD 1
ordinary_regression <- function(design, dataset) {
  stopifnot(design$k == 3) # three slopes
  original <- with_stream_of(sprintf("example-r%d", dataset), {
    x <- correlated_predictors(design$n, design$k, 0.4)
    list(x = x, y = drop(x %*% c(0.3, 0.2, 0)) + rnorm(design$n))
  })
  list(original = original, rescaled = rescaled(original), recoded = recoded(original))
}

## Other units: x1 -> 100 x1 + 7, x2 -> -0.01 x2, x3 -> x3 - 50, y -> 1000 y - 3
rescaled <- function(data) {
  list(
    x = cbind(x1 = 100 * data$x[, 1] + 7, x2 = -0.01 * data$x[, 2], x3 = data$x[, 3] - 50),
    y = 1000 * data$y - 3
  )
}

## Other coding of the same model space: x1, x2 -> x1 + x2, x1 - x2
recoded <- function(data) {
  list(
    x = cbind(
      x1 = data$x[, 1] + data$x[, 2], x2 = data$x[, 1] - data$x[, 2], x3 = data$x[, 3]
    ),
    y = data$y
  )
}


## ---- One dataset -----------------------------------------------------------------------

## Five Bayes factors
analyse <- function(data, design, dataset) {
  log_bf <- function(version, against, comparison, label) {
    frame <- data.frame(y = data[[version]]$y, data[[version]]$x)
    id <- paste("1b", design$method, dataset, label, version)
    bind_cols(
      tibble(bayes_factor = comparison, version, id, seed = seed_of(id)),
      bayes_factor_of(y ~ x1 + x2 + x3, against, frame, design$method, seed_of(id))
    )
  }

  whole <- "whole model against intercept only"
  term <- "x1: with it against without it"
  bind_rows(
    log_bf("original", y ~ 1, whole, "whole"),
    log_bf("rescaled", y ~ 1, whole, "whole"),
    log_bf("recoded", y ~ 1, whole, "whole"),
    log_bf("original", y ~ x2 + x3, term, "x1"),
    log_bf("rescaled", y ~ x2 + x3, term, "x1")
  )
}


## ---- How precise -----------------------------------------------------------------------

## Per dataset: the log Bayes factor after rescaling or recoding, minus the
## original one. `mcse`: from bridge sampling's own errors, which are too small:
## `bridge_shortfall` is the factor that study 3a finds (1: not corrected).
changes_of <- function(rows, bridge_shortfall = 1) {
  key <- c("method", "dataset", "bayes_factor")
  original <- rows[rows$version == "original", c(key, "log_bf", "error")]
  rows |>
    filter(version != "original") |>
    inner_join(original, by = key, suffix = c("", "_original")) |>
    transmute(
      method, dataset, bayes_factor,
      quantity = paste("change in log BF,", version), expected = 0,
      estimate = log_bf - log_bf_original,
      mcse = bridge_shortfall * sqrt(error^2 + error_original^2),
      distance_in_mcse = (estimate - expected) / mcse
    ) |>
    arrange(method, dataset, bayes_factor, quantity)
}

## The mean change. Its MCSE comes from the spread over the datasets, so it holds
## every source of noise.
mean_changes <- function(changes) {
  changes |>
    group_by(method, bayes_factor, quantity) |>
    summarise(
      datasets = n(), expected = 0, mcse = sd(estimate) / sqrt(n()), estimate = mean(estimate),
      .groups = "drop"
    ) |>
    mutate(distance_in_mcse = (estimate - expected) / mcse)
}

## How precise is each mean change now? (`precision_measure` in the plan)
mcse_of_change <- function(rows) mean_changes(changes_of(rows))$mcse


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(rows, bridge_shortfall = 1) {
  changes <- changes_of(rows, bridge_shortfall)
  list(
    mean_changes = mean_changes(changes), changes = changes,
    beyond_reference = beyond_reference(changes)
  )
}
