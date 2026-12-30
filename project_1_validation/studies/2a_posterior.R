## =====================================================================
##  Study 2a: is the posterior computed correctly?
##  What is expected and why: docs/validation_tests.md, study 2a
##
##  Simulation-based calibration. What runs is at the end: simulation(). A row
##  of its design is one prior and size.
##    1. true values drawn from the prior, and data
##       from them                                        truth_and_data()
##    2. the posterior, and the rank of each true
##       value in it                                      ranks_in_posterior()
##    3. enough datasets to know the mean rank            mcse_of_means()
##    4. ranks spread evenly?                             rank_tables()
## =====================================================================
library(SimScheduler)
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)

draws <- 1000 # one chain
thin <- 10 # every tenth draw is ranked, so the draws are nearly independent
# 99 draws are ranked: ranks 0 to 99, an even number of them
highest_rank <- draws / thin - 1


## ---- The data ---------------------------------------------------------------

## The slopes, intercept and noise SD come from the prior the model gets
truth_and_data <- function(prior, n, k) {
  data_from_prior(prior, n, k, draw_intercept_and_sd = TRUE)
}


## ---- The analysis -----------------------------------------------------------

## A row each for x1's slope, sigma, R-squared and the log likelihood: the true
## value and its rank among 99 draws, from 0 (below all of them) to 99 (above
## all). The first three would have even ranks too if the posterior ignored the
## data and was just the prior: the log likelihood shows that (Modrák et al.,
## 2025)
ranks_in_posterior <- function(data, prior) {
  formula <- reformulate(colnames(data$x), response = "y")
  fit <- fit_flatcor(
    formula,
    data.frame(y = data$y, data$x),
    prior,
    other_priors = proper_priors(),
    chains = 1,
    iter = 1000 + draws,
    adapt_delta = 0.8
  )
  truth <- true_values(data)
  posterior <- values_per_draw(draws_with_r_squared(fit), data)[, names(truth)]
  ranks <- ranks_among(posterior, truth)
  list(
    measured = tibble(
      variable = names(truth),
      scaled_rank = ranks / highest_rank
    ),
    other = tibble(
      seed = attr(fit, "seed"),
      true_value = unname(truth),
      rank = ranks,
      ess = posterior::summarise_draws(posterior, "ess_bulk")$ess_bulk,
      divergent = divergent_transitions(fit)
    )
  )
}

true_values <- function(data) {
  c(
    b_x1 = data$slopes[[1]],
    sigma = data$noise_sd,
    R_squared = data$r_squared,
    log_likelihood = log_likelihood(
      data,
      data$intercept,
      t(data$slopes),
      data$noise_sd
    )
  )
}

## The same for every draw, next to everything else in the draws
values_per_draw <- function(draws, data) {
  draws <- unclass(posterior::as_draws_matrix(draws))
  slopes <- draws[, paste0("b_", colnames(data$x)), drop = FALSE]
  log_likelihood <- log_likelihood(
    data,
    draws[, "b_Intercept"],
    slopes,
    draws[, "sigma"]
  )
  posterior::as_draws_matrix(cbind(draws, log_likelihood))
}

## How many of the ranked draws are below the true value
ranks_among <- function(posterior, truth) {
  ranked <- posterior::as_draws_matrix(posterior::thin_draws(posterior, thin))
  ranked <- ranked[seq_len(highest_rank), ]
  as.vector(SBC::calculate_ranks_draws_matrix(truth, ranked))
}

## Of the whole dataset, for every draw. `slopes`: a row per draw
log_likelihood <- function(data, intercept, slopes, noise_sd) {
  errors <- outer(-intercept, data$y, "+") - slopes %*% t(data$x)
  unname(rowSums(dnorm(errors, sd = noise_sd, log = TRUE)))
}


## ---- The results tables -----------------------------------------------------

## The ranks of a variable against evenly spread ones. A mean away from 0.5: the
## estimates are too high or too low. An SD too large: the posterior is too
## narrow; too small: too wide. For the log likelihood any difference means that
## the posterior is wrong.
rank_tables <- function(results) {
  even <- (0:highest_rank) / highest_rank
  even_sd <- sqrt(mean((even - 0.5)^2))
  even_kurtosis <- mean((even - 0.5)^4) / even_sd^4
  ranks <- results |>
    group_by(prior, k, n, variable) |>
    reframe(
      datasets = n(),
      divergent = sum(divergent),
      lowest_ess = min(ess),
      quantity = c("mean rank", "SD of the ranks"),
      expected = c(0.5, even_sd),
      estimate = c(mean(scaled_rank), sd(scaled_rank)),
      mcse = c(sd(scaled_rank), even_sd * sqrt((even_kurtosis - 1) / 4)) /
        sqrt(datasets)
    ) |>
    mutate(distance_in_mcse = (estimate - expected) / mcse)
  list(ranks = ranks)
}


## ---- What runs --------------------------------------------------------------

design <- rbind(
  create_design(prior = flatcor_priors, n = 60, k = 8),
  create_design(prior = flatcor_priors, n = 50, k = 3)
)

## For the smoke test: the small size
small <- create_design(prior = flatcor_priors, n = 50, k = 3)

## Why these numbers: README.md in this folder
simulation(
  design = design,
  generate = truth_and_data,
  analyse = ranks_in_posterior,
  stop_rule = mcse_of_means,
  target = 0.01275,
  first_datasets = 500,
  batch = 25,
  summarise = rank_tables,
  small = small
)
