## =====================================================================
##  Study 3a, part A: are the Bayes factors right?
##  What is expected and why: docs/validation_tests.md, study 3a
##
##  A row of the plan (plan/3a_calibration.csv) is one prior and size.
##    1. data from the prior; in half of them x1 has no effect  half_without_x1()
##    2. the Bayes factor for x1, and with it the probability
##       that x1 has no effect                                  probability_without_x1()
##    3. enough datasets to know the mean probability (`mcse` in the plan)
##    4. that mean is 1/2, and the calibration slope 1          summarise_study()
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/bayes_factors.R", local = TRUE)


## ---- The data -------------------------------------------------------------------------

## x1 has no effect in the odd datasets, which come from the model without it
half_without_x1 <- function(prior, n, k, dataset) {
  without_x1 <- dataset %% 2 == 1
  c(data_from_prior(prior, n, k, without_x1), without_x1 = without_x1)
}


## ---- The analysis ---------------------------------------------------------------------

## The model with x1 against the model without it. Both are equally likely beforehand, so
## the probability of the one without x1 is 1 / (1 + BF10).
probability_without_x1 <- function(data, prior) {
  observed <- data.frame(y = data$y, data$x)
  with <- fit_flatcor(reformulate(colnames(data$x), "y"), observed, prior)
  without <- fit_flatcor(
    reformulate(colnames(data$x)[-1], "y"),
    observed,
    prior
  )
  result <- log_bayes_factor(with, without)
  list(
    measured = tibble(probability_without_x1 = plogis(-result$log_bf)),
    other = tibble(
      without_x1 = data$without_x1,
      true_r_squared = data$r_squared,
      true_x1 = data$slopes[[1]],
      result
    )
  )
}


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(results) {
  list(
    calibration = results |>
      group_by(prior, k, n) |>
      group_modify(~ calibration(.x)) |>
      ungroup() |>
      mutate(distance_in_mcse = (estimate - expected) / mcse)
  )
}

## The mean probability is off when all Bayes factors are too high or too low
## (Schad et al., 2023). The slope, of a logistic line of "without x1" on log BF01, is below 1
## when the evidence is too strong in both directions, and above 1 when it is too weak.
calibration <- function(results) {
  probability <- results$probability_without_x1
  # extreme Bayes factors give fitted probabilities of 0 or 1: harmless
  line <- suppressWarnings(glm(
    without_x1 ~ I(-log_bf),
    family = binomial,
    data = results
  ))
  slope <- summary(line)$coefficients[2, ]
  tibble(
    datasets = nrow(results),
    divergent = sum(results$divergent),
    largest_error = max(results$error),
    quantity = c("mean probability without x1", "calibration slope"),
    expected = c(0.5, 1),
    estimate = c(mean(probability), slope[["Estimate"]]),
    mcse = c(sd(probability) / sqrt(length(probability)), slope[["Std. Error"]])
  )
}
