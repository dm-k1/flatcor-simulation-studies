## =====================================================================
##  Study 3a, part B: how much noise is in the Bayes factors?
##  What is expected and why: docs/validation_tests.md, study 3a
##
##  What runs is at the end: simulation(). A row of its design is one prior and
##  size.
##    1. data from the prior; x1 has an effect                 data_from_prior()
##    2. the same Bayes factor for x1 several times, each with
##       new posterior draws                             repeated_bayes_factor()
##    3. enough datasets to know the size of the noise          mcse_of_spread()
##    4. the noise, next to the error that is reported          noise_tables()
## =====================================================================
library(SimScheduler)
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/bayes_factors.R", local = TRUE)


## ---- The data ---------------------------------------------------------------

## data_from_prior(), in shared/data.R

## ---- The analysis -----------------------------------------------------------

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


## ---- How precise ------------------------------------------------------------

## Of the SD of repeated log Bayes factors, as a share of that SD
mcse_of_spread <- function(results) mcse_of_pooled_sd(results)

## Measured from the variances of the datasets, because some datasets give far
## more noise than others.
mcse_of_pooled_sd <- function(results) {
  variances <- vapply(split(results$log_bf, results$dataset), var, 1)
  mcse <- sd(variances) / sqrt(length(variances))
  mcse / mean(variances) / 2 # the SD is a square root: half the relative error
}


## ---- The results tables -----------------------------------------------------

noise_tables <- function(results) {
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


## ---- What runs --------------------------------------------------------------

priors <- c(
  "independent_partial_r",
  "joint_partial_r",
  "flat_r",
  "flat_r_squared"
)

design <- rbind(
  create_design(prior = priors, n = 50, k = 3, runs = 5),
  create_design(prior = priors, n = 200, k = 8, runs = 5)
)

## For the smoke test: the small size
small <- create_design(prior = priors, n = 50, k = 3, runs = 5)

## Why these numbers: README.md in this folder
simulation(
  design = design,
  generate = data_from_prior,
  analyse = repeated_bayes_factor,
  stop_rule = mcse_of_spread,
  target = 0.2,
  first_datasets = 15,
  batch = 5,
  summarise = noise_tables,
  small = small
)
