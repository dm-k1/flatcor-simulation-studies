## =====================================================================
##  Study 3b, criterion 7: does the prior settle down as n grows?
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  The prior depends on the predictors' covariance in the sample. With more people that
##  gets closer to the covariance in the population, and so should the prior. No fits.
##  A row of the plan (plan/3b_prior_as_n_grows.csv) is one prior.
##    1. a sample of predictors that grows, with correlation .5      growing_sample()
##    2. at every step, draws from the prior with the sample's covariance and with
##       the population's, and the largest gap between them          gap_to_limit()
##    3. that gap, next to the gap that chance explains              summarise_study()
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)

draws <- 26569 # as in study 1a: chance explains 1 percentage point for one set of draws


## ---- The data -------------------------------------------------------------------------

correlation <- 0.5

## Every step keeps the people it had
growing_sample <- function(from_n, to_n, steps, k) {
  list(
    x = correlated_predictors(to_n, k, correlation),
    n = growing_n(from_n, to_n, steps)
  )
}


## ---- The analysis ---------------------------------------------------------------------

gap_to_limit <- function(data, prior) {
  x1 <- function(covariance) {
    draw_coefficients_from_prior(draws, covariance, prior = prior)[, 1]
  }
  population <- correlation_matrix(ncol(data$x), correlation)
  gap <- vapply(
    data$n,
    function(n) {
      sample <- covariance_of(data$x[seq_len(n), ])
      suppressWarnings(ks.test(x1(sample), x1(population))$statistic)
    },
    numeric(1)
  )
  list(
    measured = tibble(n = data$n, gap),
    other = tibble(chance_gap = rep(gap_by_chance(draws, draws), length(gap)))
  )
}


## ---- The results tables ----------------------------------------------------------------

## For a large n the gap should be below chance's. By chance alone, 1 in 100 is above it
summarise_study <- function(results) {
  list(
    intrinsic_consistency = results |>
      group_by(prior, k, n) |>
      summarise(
        datasets = n(),
        mean_gap = mean(gap),
        chance_gap = first(chance_gap),
        share_below_chance = mean(gap < chance_gap),
        .groups = "drop"
      )
  )
}
