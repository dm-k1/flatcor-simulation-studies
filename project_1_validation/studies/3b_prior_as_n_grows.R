## =====================================================================
##  Study 3b, criterion 7: does the prior settle down as n grows?
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  The prior depends on the predictors' covariance in the sample. With more people that
##  gets closer to the covariance in the population, and so should the prior. No fits.
##  A row of the plan (plan/3b_prior_as_n_grows.csv) is one n.
##    1. predictors with correlation .5
##    2. per prior, draws with the sample's covariance and with the population's
##    3. the largest gap between the two, next to the gap that chance explains
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/flatcor.R", local = TRUE)

draws <- 26569 # as in study 1a: chance explains 1 percentage point for one set of draws


## ---- One dataset -----------------------------------------------------------------------

prior_against_limit <- function(n, k) {
  x <- correlated_predictors(n, k, 0.5)
  sample <- crossprod(scale(x, scale = FALSE)) / n
  population <- correlation_matrix(k, 0.5)
  gaps <- vapply(
    flatcor_priors,
    function(method) {
      x1 <- function(covariance) {
        draw_coefficients_from_prior(draws, covariance, prior = method)[, 1]
      }
      suppressWarnings(unname(ks.test(x1(sample), x1(population))$statistic))
    },
    numeric(1)
  )
  list(
    measured = tibble(method = flatcor_priors, gap = unname(gaps)),
    other = tibble(chance_gap = rep(1.63 * sqrt(2 / draws), length(gaps))),
    data = x
  )
}


## ---- The results tables ----------------------------------------------------------------

## The gap should be below chance's for a large n
summarise_study <- function(results) {
  list(intrinsic_consistency = select(results, method, k, n, gap, chance_gap))
}
