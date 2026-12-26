## =====================================================================
##  Study 2a: is the posterior computed correctly?
##  What is expected and why: docs/validation_tests.md, study 2a
##
##  Simulation-based calibration. A row of the plan (plan/2a_posterior.csv) is one
##  prior and size.
##    1. true values drawn from the prior, and data from them
##    2. the posterior, and the rank of each true value in it   ranks_in_posterior()
##    3. enough datasets to know the mean rank (`mcse` in the plan)
##    4. ranks spread evenly?                            summarise_study()
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)

draws <- 1000 # one chain
thin <- 10 # every tenth draw is ranked, so the draws are nearly independent


## ---- One dataset -----------------------------------------------------------------------

## A row each for x1's slope, sigma and R-squared: the true value and its rank among
## 99 draws, from 0 (below all of them) to 99 (above all). The slopes, intercept and noise SD come from the prior the
## model gets.
ranks_in_posterior <- function(method, n, k) {
  data <- data_from_prior(method, n, k, draw_intercept_and_sd = TRUE)
  seed <- new_seeds(1)
  formula <- reformulate(colnames(data$x), response = "y")
  fit <- fit_model(formula, data.frame(y = data$y, data$x), method, seed)

  truth <- c(b_x1 = data$slopes[[1]], sigma = data$noise_sd, R_squared = data$r_squared)
  posterior <- posterior::subset_draws(all_draws_of(fit), variable = names(truth))
  ranked <- posterior::as_draws_matrix(posterior::thin_draws(posterior, thin))
  ranked <- ranked[-nrow(ranked), ] # 99 draws: ranks 0 to 99, an even number of them
  ranks <- SBC::calculate_ranks_draws_matrix(truth, ranked)

  list(
    measured = tibble(variable = names(truth), scaled_rank = as.vector(ranks) / 99),
    other = tibble(
      seed,
      true_value = unname(truth),
      rank = as.vector(ranks),
      ess = posterior::summarise_draws(posterior, "ess_bulk")$ess_bulk,
      divergent = divergent_transitions(fit)
    ),
    data = data
  )
}

fit_model <- function(formula, data, prior, seed) {
  fit_and_clean_up(flatcor_brm(
    formula,
    data,
    prior = prior,
    other_priors = proper_priors(),
    backend = "cmdstanr",
    chains = 1,
    warmup = 1000,
    iter = 1000 + draws,
    seed = seed,
    refresh = 0,
    silent = 2
  ))
}


## ---- The results tables ----------------------------------------------------------------

## The ranks of a variable against evenly spread ones. A mean away from 0.5: the estimates
## are too high or too low. An SD too large: the posterior is too narrow; too small: too wide.
summarise_study <- function(results) {
  even <- (0:99) / 99
  even_sd <- sqrt(mean((even - 0.5)^2))
  even_kurtosis <- mean((even - 0.5)^4) / even_sd^4
  ranks <- results |>
    group_by(method, k, n, variable) |>
    reframe(
      datasets = n(),
      divergent = sum(divergent),
      lowest_ess = min(ess),
      quantity = c("mean rank", "SD of the ranks"),
      expected = c(0.5, even_sd),
      estimate = c(mean(scaled_rank), sd(scaled_rank)),
      mcse = c(sd(scaled_rank), even_sd * sqrt((even_kurtosis - 1) / 4)) / sqrt(datasets)
    ) |>
    mutate(distance_in_mcse = (estimate - expected) / mcse)
  list(ranks = ranks)
}
