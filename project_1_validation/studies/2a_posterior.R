## =====================================================================
##  Study 2a: is the posterior computed correctly?
##  What is expected and why: docs/validation_tests.md, study 2a
##
##  Simulation-based calibration. The plan (plan/2a_posterior.csv) has a row per
##  prior and size. Every dataset has its true values drawn from the prior; the
##  rank of a true value among its posterior draws should then be uniform.
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/seeds.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/summaries.R", local = TRUE)

draws <- 1000 # one chain
thin <- 10 # every tenth draw is ranked, so the draws are nearly independent


## ---- The data --------------------------------------------------------------------------

## Slopes, intercept and noise SD drawn from the prior the model gets
from_prior <- function(design, dataset) {
  data_from_prior(
    design$method, design$k, design$n,
    purpose = "sbc", dataset = dataset, draw_intercept_and_sd = TRUE
  )
}


## ---- One dataset -----------------------------------------------------------------------

## A row each for x1's slope, sigma and R-squared: the true value and its rank
analyse <- function(data, design, dataset) {
  id <- paste("2a", design$method, design$k, dataset)
  formula <- reformulate(colnames(data$x), response = "y")
  fit <- fit_model(formula, data.frame(y = data$y, data$x), design$method, seed_of(id))

  truth <- c(b_x1 = data$slopes[[1]], sigma = data$noise_sd, R_squared = data$r_squared)
  posterior <- posterior::subset_draws(all_draws_of(fit), variable = names(truth))
  ranked <- posterior::as_draws_matrix(posterior::thin_draws(posterior, thin))
  ranked <- ranked[-nrow(ranked), ] # 99 draws: ranks 0 to 99, an even number of them
  ranks <- SBC::calculate_ranks_draws_matrix(truth, ranked)

  chains <- sampler_by_chain(fit)
  bind_cols(
    tibble(
      id, seed = seed_of(id), true_value = unname(truth), rank = as.vector(ranks),
      max_rank = attr(ranks, "max_rank"), divergent = chains$divergent, chains = list(chains)
    ),
    summary_of_draws(posterior)
  )
}

fit_model <- function(formula, data, prior, seed) {
  clean_fit(flatcor_brm(
    formula, data,
    prior = prior, other_priors = proper_priors(),
    backend = "cmdstanr", chains = 1, warmup = 1000, iter = 1000 + draws,
    seed = seed, refresh = 0, silent = 2
  ))
}


## ---- How precise -----------------------------------------------------------------------

## Not measured: how much a rank varies is known beforehand, so the number of
## datasets is fixed (`precision_measure` is none; plan/README.md)


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(rows) {
  ranks <- rows |>
    group_by(method, k, n, variable) |>
    group_modify(~ rank_summaries(.x$rank, .x$max_rank[1])) |>
    ungroup() |>
    mutate(distance_in_mcse = (estimate - expected) / mcse)
  list(
    ranks = ranks,
    beyond_reference = beyond_reference(ranks),
    divergences = rows |>
      distinct(method, k, n, dataset, divergent) |>
      group_by(method, k, n) |>
      summarise(
        fits = n(), fits_with_divergences = sum(divergent > 0),
        divergent_transitions = sum(divergent), .groups = "drop"
      )
  )
}

## Ranks scaled to 0-1: their mean and SD against a uniform rank's, and a
## chi-square over 20 bins (expected 19, its SD under uniformity as the MCSE)
rank_summaries <- function(rank, max_rank) {
  scaled <- rank / max_rank
  fits <- length(scaled)
  uniform_sd <- sqrt(((max_rank + 1)^2 - 1) / 12) / max_rank
  bins <- table(cut(scaled, breaks = seq(0, 1, length.out = 21), include.lowest = TRUE))
  tibble(
    quantity = c("mean scaled rank", "SD of the scaled rank", "chi-square over 20 rank bins"),
    expected = c(0.5, uniform_sd, 19),
    estimate = c(mean(scaled), sd(scaled), sum((bins - fits / 20)^2 / (fits / 20))),
    mcse = c(
      uniform_sd / sqrt(fits), sqrt((1 / 80 - 1 / 144) / (4 / 12 * fits)), sqrt(2 * 19)
    )
  )
}
