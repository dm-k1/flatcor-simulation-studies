## =====================================================================
##  Study 3a: are the Bayes factors right?
##  What is expected and why: docs/validation_tests.md, study 3a
##
##  A row of the plan (plan/3a_bayes_factors.csv) is one prior and size, in part A or B.
##  Part A, are they right?
##    1. data from the prior, half of them without x1           half_without_x1()
##    2. the Bayes factor for x1                                analyse()
##    3. enough datasets to know the mean probability           mcse_of_posterior()
##    4. that mean is 1/2, and the calibration slope 1          calibration()
##  Part B, how much noise is in them?
##    1. data from the prior                                    all_with_x1()
##    2. the same Bayes factor five times                       analyse()
##    3. enough datasets to know the size of the noise          mcse_of_spread()
##    4. the noise, next to the error that is reported          noise()
## =====================================================================
library(flatcor)
library(bridgesampling)
library(dplyr)

source("project_1_validation/shared/seeds.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/flatcor.R", local = TRUE)
source("project_1_validation/shared/standalone-bayes-factor.R", local = TRUE) # BridgeStan's density


## ---- The data --------------------------------------------------------------------------

## Part A: the odd datasets come from the model without x1
half_without_x1 <- function(condition, dataset) {
  without_x1 <- dataset %% 2 == 1
  c(data_from_prior(condition, dataset, without_x1), without_x1 = without_x1)
}

## Part B
all_with_x1 <- function(condition, dataset) {
  c(data_from_prior(condition, dataset), without_x1 = FALSE)
}


## ---- One dataset -----------------------------------------------------------------------

## The model with x1 against the model without it: once, or `runs` times with
## fresh posterior draws
analyse <- function(condition, data, dataset) {
  frame <- data.frame(y = data$y, data$x)
  with <- reformulate(colnames(data$x), response = "y")
  without <- reformulate(colnames(data$x)[-1], response = "y")

  bind_rows(lapply(seq_len(condition$runs), function(run) {
    seed <- seed_of(paste("fit, run", run), condition, dataset)
    bind_cols(
      tibble(
        seed,
        run,
        without_x1 = data$without_x1,
        true_r_squared = data$r_squared,
        true_x1 = data$slopes[[1]]
      ),
      bayes_factor_of(with, without, frame, condition$method, seed)
    )
  }))
}


## ---- How precise -----------------------------------------------------------------------

## Part A: of the mean posterior probability (`precision_measure` in the plan)
mcse_of_posterior <- function(results) mcse_of_mean(probability_without_x1(results$log_bf))

## 1 / (1 + BF10): the models with and without x1 are equally likely beforehand
probability_without_x1 <- function(log_bf) plogis(-log_bf)

mcse_of_mean <- function(x) sd(x) / sqrt(length(x))

## Part B: of the SD of repeated log Bayes factors, as a share of that SD
## (`precision_measure` in the plan). Measured from the variances of the datasets,
## because some datasets give far more noise than others.
mcse_of_spread <- function(results) {
  variances <- vapply(split(results$log_bf, results$dataset), var, 1)
  mcse_of_mean(variances) / mean(variances) / 2 # the SD is a square root: half the relative error
}


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(results) {
  list(
    calibration = results |>
      filter(generate == "half_without_x1") |>
      group_by(method, k, n) |>
      group_modify(~ calibration(.x)) |>
      ungroup() |>
      mutate(distance_in_mcse = (estimate - expected) / mcse),
    noise = results |>
      filter(generate == "all_with_x1") |>
      group_by(method, k, n, runs) |>
      group_modify(~ noise(.x)) |>
      ungroup()
  )
}

## Part A. The mean probability is off when all Bayes factors are too high or too low
## (Schad et al., 2023). The slope, of a logistic line of "without x1" on log BF01, is below 1
## when the evidence is too strong in both directions, and above 1 when it is too weak.
calibration <- function(results) {
  probability <- probability_without_x1(results$log_bf)
  # extreme Bayes factors give fitted probabilities of 0 or 1: harmless
  line <- suppressWarnings(glm(without_x1 ~ I(-log_bf), family = binomial, data = results))
  slope <- summary(line)$coefficients[2, ]
  tibble(
    datasets = nrow(results),
    divergent = sum(results$divergent),
    largest_error = max(results$error),
    quantity = c("mean probability without x1", "calibration slope"),
    expected = c(0.5, 1),
    estimate = c(mean(probability), slope[["Estimate"]]),
    mcse = c(mcse_of_mean(probability), slope[["Std. Error"]])
  )
}

## Part B. The SD of repeated log Bayes factors (pooled over the datasets), and how many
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
