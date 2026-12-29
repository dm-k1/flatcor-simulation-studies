## =====================================================================
##  Study 2a: is the posterior computed correctly?
##  What is expected and why: docs/validation_tests.md, study 2a
##
##  Simulation-based calibration. A row of the plan (plan/2a_posterior.csv) is one
##  prior and size.
##    1. true values drawn from the prior, and data from them   truth_and_data()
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


## ---- The data -------------------------------------------------------------------------

## The slopes, intercept and noise SD come from the prior the model gets
truth_and_data <- function(prior, n, k) {
  data_from_prior(prior, n, k, draw_intercept_and_sd = TRUE)
}


## ---- The analysis ---------------------------------------------------------------------

## A row each for x1's slope, sigma, R-squared and the log likelihood: the true value and its
## rank among 99 draws, from 0 (below all of them) to 99 (above all). The first three would
## have even ranks too if the posterior ignored the data and was just the prior: the log
## likelihood shows that (Modrák et al., 2025)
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

  truth <- c(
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
  all <- unclass(posterior::as_draws_matrix(draws_with_r_squared(fit)))
  slopes <- all[, paste0("b_", colnames(data$x))]
  all <- cbind(
    all,
    log_likelihood = log_likelihood(
      data,
      all[, "b_Intercept"],
      slopes,
      all[, "sigma"]
    )
  )
  posterior <- posterior::as_draws_matrix(all[, names(truth)])
  ranked <- posterior::as_draws_matrix(posterior::thin_draws(posterior, thin))
  ranked <- ranked[-nrow(ranked), ] # 99 draws: ranks 0 to 99, an even number of them
  ranks <- SBC::calculate_ranks_draws_matrix(truth, ranked)

  list(
    measured = tibble(
      variable = names(truth),
      scaled_rank = as.vector(ranks) / 99
    ),
    other = tibble(
      seed = attr(fit, "seed"),
      true_value = unname(truth),
      rank = as.vector(ranks),
      ess = posterior::summarise_draws(posterior, "ess_bulk")$ess_bulk,
      divergent = divergent_transitions(fit)
    )
  )
}

## Of the whole dataset, for every draw. `slopes`: a row per draw
log_likelihood <- function(data, intercept, slopes, noise_sd) {
  errors <- outer(-intercept, data$y, "+") - slopes %*% t(data$x)
  unname(rowSums(dnorm(errors, sd = noise_sd, log = TRUE)))
}


## ---- The results tables ----------------------------------------------------------------

## The ranks of a variable against evenly spread ones. A mean away from 0.5: the estimates
## are too high or too low. An SD too large: the posterior is too narrow; too small: too wide.
## For the log likelihood any difference means that the posterior is wrong.
summarise_study <- function(results) {
  even <- (0:99) / 99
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
