## =====================================================================
##  Study 3a, part B: how much noise is in the Bayes factors?
##  What is expected and why: docs/validation_tests.md, study 3a
##
##  A row of the plan (plan/3a_noise.csv) is one prior and size.
##    1. data from the prior; x1 has an effect                  data_from_prior()
##    2. the same Bayes factor for x1 several times, each with
##       new posterior draws                                    repeated_bayes_factor()
##    3. enough datasets to know the size of the noise          mcse_of_spread()
##    4. the noise, next to the error that is reported          summarise_study()
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/bayes_factors.R", local = TRUE)


## ---- The data -------------------------------------------------------------------------

## data_from_prior(), in shared/data.R

## ---- The analysis ---------------------------------------------------------------------

## The model with x1 against the model without it, `runs` times on the same data
repeated_bayes_factor <- function(data, prior, runs) {
  observed <- data.frame(y = data$y, data$x)
  # every fit has a seed of its own
  results <- bind_rows(lapply(seq_len(runs), function(run) {
    with <- fit_flatcor(reformulate(colnames(data$x), "y"), observed, prior)
    without <- fit_flatcor(
      reformulate(colnames(data$x)[-1], "y"),
      observed,
      prior
    )
    tibble(run, log_bayes_factor(with, without))
  }))
  list(
    measured = select(results, run, log_bf),
    other = tibble(
      true_r_squared = data$r_squared,
      true_x1 = data$slopes[[1]],
      select(results, -run, -log_bf)
    )
  )
}


## ---- How precise -----------------------------------------------------------------------

## Of the SD of repeated log Bayes factors, as a share of that SD (`target_type` in the plan)
mcse_of_spread <- function(results, target) {
  tibble(
    precision = mcse_of_pooled_sd(results),
    target,
    needed = SimScheduler::datasets_needed(
      precision,
      target,
      n_distinct(results$dataset)
    )
  )
}

## Measured from the variances of the datasets, because some datasets give far more
## noise than others.
mcse_of_pooled_sd <- function(results) {
  variances <- vapply(split(results$log_bf, results$dataset), var, 1)
  mcse <- sd(variances) / sqrt(length(variances))
  mcse / mean(variances) / 2 # the SD is a square root: half the relative error
}


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(results) {
  list(
    noise = results |>
      group_by(prior, k, n, runs) |>
      group_modify(~ noise(.x)) |>
      ungroup()
  )
}

## The SD of repeated log Bayes factors (pooled over the datasets), and how many
## times larger it is than the error bridge sampling reports (root mean square)
noise <- function(results) {
  per_dataset <- split(results$log_bf, results$dataset)
  sd_of_log_bf <- sqrt(mean(vapply(per_dataset, var, 1)))
  reported_error <- sqrt(mean(results$error^2))
  tibble(
    datasets = n_distinct(results$dataset),
    divergent = sum(results$divergent),
    sd_of_log_bf,
    relative_mcse_of_sd = mcse_of_pooled_sd(results),
    reported_error,
    times_reported = sd_of_log_bf / reported_error
  )
}
