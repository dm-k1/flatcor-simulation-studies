## =====================================================================
##  Study 3a, part A: are the Bayes factors right?
##  What is expected and why: docs/validation_tests.md, study 3a
##
##  A row of the plan (plan/3a_calibration.csv) is one prior and size.
##    1. data from the prior; in half of them x1 has no effect
##    2. the Bayes factor for x1, and with it the probability
##       that x1 has no effect                                  bayes_factor_for_x1()
##    3. enough datasets to know the mean probability (`mcse` in the plan)
##    4. that mean is 1/2, and the calibration slope 1          summarise_study()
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

## The model with x1 against the model without it. x1 has no effect in the odd datasets,
## which come from the model without it. Both models are equally likely beforehand, so the
## probability of the one without x1 is 1 / (1 + BF10).
bayes_factor_for_x1 <- function(method, n, k, dataset) {
  without_x1 <- dataset %% 2 == 1
  data <- data_from_prior(method, n, k, without_x1)
  result <- bayes_factors(
    reformulate(colnames(data$x), response = "y"),
    reformulate(colnames(data$x)[-1], response = "y"),
    data.frame(y = data$y, data$x),
    method
  )
  list(
    measured = tibble(probability_without_x1 = plogis(-result$log_bf)),
    other = tibble(
      without_x1,
      true_r_squared = data$r_squared,
      true_x1 = data$slopes[[1]],
      select(result, -method)
    ),
    data = data
  )
}


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(results) {
  list(
    calibration = results |>
      group_by(method, k, n) |>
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
  line <- suppressWarnings(glm(without_x1 ~ I(-log_bf), family = binomial, data = results))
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
