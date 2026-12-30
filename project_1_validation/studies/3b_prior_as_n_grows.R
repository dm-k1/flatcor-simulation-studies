## =====================================================================
##  Study 3b, criterion 7: does the prior settle down as n grows?
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  The prior depends on the predictors' covariance in the sample. With more
##  people that gets closer to the covariance in the population, and so should
##  the prior. No fits. What runs is at the end: simulation(). A row of its
##  design is one prior.
##    1. a sample of predictors that grows, with
##       correlation .5                                   growing_sample()
##    2. at every step, draws from the prior with the
##       sample's covariance and with the population's,
##       and the largest gap between them                 gap_to_limit()
##    3. that gap, next to the gap that chance explains   prior_gap_tables()
## =====================================================================
library(SimScheduler)
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)

# as in study 1a: chance explains 1 percentage point for one set of draws
draws <- 26569


## ---- The data ---------------------------------------------------------------

correlation <- 0.5

## Every step keeps the people it had
growing_sample <- function(from_n, to_n, steps, k) {
  list(
    x = correlated_predictors(to_n, k, correlation),
    n = growing_n(from_n, to_n, steps)
  )
}


## ---- The analysis -----------------------------------------------------------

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


## ---- The results tables -----------------------------------------------------

## For a large n the gap should be below chance's. By chance alone, 1 in 100 is
## above it
prior_gap_tables <- function(results) {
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


## ---- What runs --------------------------------------------------------------

priors <- c(
  "independent_partial_r",
  "joint_partial_r",
  "flat_r",
  "flat_r_squared"
)

grows <- function(to_n, steps) {
  create_design(
    prior = priors,
    from_n = 30,
    to_n = to_n,
    steps = steps,
    k = 3,
    label_criterion = "3b.7"
  )
}

design <- grows(to_n = 100000, steps = 4)

## For the smoke test
small <- grows(to_n = 300, steps = 3)

## Why these numbers: README.md in this folder
simulation(
  design = design,
  generate = growing_sample,
  analyse = gap_to_limit,
  datasets_needed = 20,
  batch = 5,
  summarise = prior_gap_tables,
  small = small
)
