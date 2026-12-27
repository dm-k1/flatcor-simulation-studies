## =====================================================================
##  Study 3b, criterion 7: does the prior settle down as n grows?
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  The prior depends on the predictors' covariance in the sample. With more people that
##  gets closer to the covariance in the population, and so should the prior. No fits.
##  A row of the plan (plan/3b_prior_as_n_grows.csv) is one prior and n.
##    1. predictors with correlation .5                         sample_of_predictors()
##    2. draws from the prior with the sample's covariance and
##       with the population's, and the largest gap between them gap_to_limit()
##    3. that gap, next to the gap that chance explains         summarise_study()
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)

draws <- 26569 # as in study 1a: chance explains 1 percentage point for one set of draws


## ---- The data -------------------------------------------------------------------------

correlation <- 0.5

sample_of_predictors <- function(n, k) correlated_predictors(n, k, correlation)


## ---- The analysis ---------------------------------------------------------------------

gap_to_limit <- function(data, prior) {
  x1 <- function(covariance) draw_coefficients_from_prior(draws, covariance, prior = prior)[, 1]
  population <- correlation_matrix(ncol(data), correlation)
  gap <- suppressWarnings(ks.test(x1(covariance_of(data)), x1(population))$statistic)
  list(
    measured = tibble(gap = unname(gap)),
    other = tibble(chance_gap = gap_by_chance(draws, draws))
  )
}


## ---- The results tables ----------------------------------------------------------------

## The gap should be below chance's for a large n
summarise_study <- function(results) {
  list(intrinsic_consistency = select(results, prior, k, n, gap, chance_gap))
}
