## =====================================================================
##  Study 3a, part B: how much noise is in the Bayes factors?
##  What is expected and why: docs/validation_tests.md, study 3a
##
##  A row of the plan (plan/3a_noise.csv) is one prior and size.
##    1. data from the prior; x1 has an effect
##    2. the same Bayes factor for x1 several times, each with
##       new posterior draws                                    repeated_bayes_factor()
##    3. enough datasets to know the size of the noise          mcse_of_spread()
##    4. the noise, next to the error that is reported          summarise_study()
## =====================================================================
library(flatcor)
library(bridgesampling)
library(dplyr)

source("project_1_validation/shared/methods.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/bayes_factors.R", local = TRUE)
source("project_1_validation/shared/standalone-bayes-factor.R", local = TRUE) # BridgeStan's density


## ---- One dataset -----------------------------------------------------------------------

## The model with x1 against the model without it, `runs` times on the same data
repeated_bayes_factor <- function(method, n, k, runs) {
  data <- data_from_prior(method, n, k)
  with <- reformulate(colnames(data$x), response = "y")
  without <- reformulate(colnames(data$x)[-1], response = "y")
  frame <- data.frame(y = data$y, data$x)
  # a new seed each time
  results <- bind_rows(lapply(seq_len(runs), function(run) {
    tibble(run, log_bayes_factor(with, without, frame, method))
  }))
  list(
    measured = select(results, run, log_bf),
    other = tibble(
      true_r_squared = data$r_squared,
      true_x1 = data$slopes[[1]],
      select(results, -run, -log_bf)
    ),
    data = data
  )
}


## ---- How precise -----------------------------------------------------------------------

## Of the SD of repeated log Bayes factors, as a share of that SD (`target_type` in the
## plan). Measured from the variances of the datasets, because some datasets give far more
## noise than others.
mcse_of_spread <- function(results) {
  variances <- vapply(split(results$log_bf, results$dataset), var, 1)
  mcse <- sd(variances) / sqrt(length(variances))
  mcse / mean(variances) / 2 # the SD is a square root: half the relative error
}


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(results) {
  list(
    noise = results |>
      group_by(method, k, n, runs) |>
      group_modify(~ noise(.x)) |>
      ungroup()
  )
}

## The SD of repeated log Bayes factors (pooled over the datasets), and how many
## times larger it is than the error bridge sampling reports (root mean square)
noise <- function(results) {
  sd_of_log_bf <- sqrt(mean(vapply(split(results$log_bf, results$dataset), var, 1)))
  reported_error <- sqrt(mean(results$error^2))
  tibble(
    datasets = n_distinct(results$dataset),
    divergent = sum(results$divergent),
    sd_of_log_bf,
    relative_mcse_of_sd = mcse_of_spread(results),
    reported_error,
    times_reported = sd_of_log_bf / reported_error
  )
}
