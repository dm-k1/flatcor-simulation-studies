## =====================================================================
##  Study 1a: does the software draw the prior it claims?
##  What is expected and why: docs/validation_tests.md, study 1a
##
##  The plan (plan/1a_prior_sampling.csv) has a row per prior and set of
##  predictors. flatcor's model runs with the data switched off, so its draws
##  should follow the prior. A "dataset" is a run of four chains: a row whose
##  percentiles are not precise enough gets another run.
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/seeds.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/summaries.R", local = TRUE)

draws <- 2500 # per chain
recipe_draws <- 200000 # of the prior as a recipe, the second route
percentiles <- c(0.05, 0.25, 0.5, 0.75, 0.95)


## ---- The data (`data` in the plan) ------------------------------------------------------

## The same predictors in every run
prior_only <- function(design, dataset) {
  data_prior_only(design$predictors, design$k, design$n, design$correlation)
}


## ---- What is done with one dataset ------------------------------------------------------

## A row per quantity, with its draws (iterations x chains)
analyse <- function(data, design, dataset) {
  id <- paste("1a", design$prior, design$predictors)
  seed <- seed_of(id) + dataset - 1
  formula <- reformulate(colnames(data$x), response = "y")
  fit <- fit_model(formula, data.frame(y = data$y, data$x), design$prior, seed)

  quantities <- quantities_of(posterior::as_draws_array(fit), covariance_of(data$x))
  chains <- sampler_by_chain(fit)
  tibble(
    id, seed, quantity = names(quantities),
    mean = vapply(quantities, mean, 1), sd = vapply(quantities, function(x) sd(as.vector(x)), 1),
    ess = vapply(quantities, posterior::ess_bulk, 1), draws = unname(quantities),
    divergent = sum(chains$divergent), chains = list(chains)
  )
}

fit_model <- function(formula, data, prior, seed) {
  clean_fit(flatcor_brm(
    formula, data,
    prior = prior, other_priors = proper_priors(), sample_prior = "only",
    backend = "cmdstanr", chains = 4, cores = 4, warmup = 1000, iter = 1000 + draws,
    control = list(adapt_delta = 0.8), seed = seed, refresh = 0, silent = 2, sig_figs = 18
  ))
}

## R-squared, and with three predictors each partial correlation
quantities_of <- function(draws, covariance) {
  k <- ncol(covariance)
  as_matrix <- function(variable) {
    as.matrix(posterior::extract_variable_array(draws, variable)[, , 1])
  }
  sigma <- as_matrix("sigma")
  slopes <- lapply(sprintf("b_x%d", seq_len(k)), as_matrix)

  r_squared <- r_squared_of(do.call(cbind, lapply(slopes, as.vector)), as.vector(sigma), covariance)
  quantities <- list(`R-squared` = matrix(r_squared, ncol = ncol(sigma)))
  if (k == 3) {
    left <- spread_left(covariance)
    for (j in 1:3) {
      quantities[[partial_name(j)]] <- as_partial(slopes[[j]] / sigma * left[j])
    }
  }
  quantities
}

## As the Stan model computes it
covariance_of <- function(x) crossprod(scale(x, scale = FALSE)) / nrow(x)

## A partial correlation: the slope in noise units, times the spread its
## predictor has left after the others, as a correlation
spread_left <- function(covariance) sqrt(1 / diag(solve(covariance)))
as_partial <- function(f) f / sqrt(1 + f^2)
partial_name <- function(j) paste0("partial correlation of x", j)


## ---- Over the datasets ------------------------------------------------------------------

## How precise is each percentile now, in SDs of its quantity? (`stop` in the plan)
mcse_of_percentiles <- function(rows) {
  unlist(lapply(split(rows$draws, rows$quantity), function(runs) {
    x <- do.call(cbind, runs)
    mcse_at_percentiles(x) / sd(as.vector(x))
  }))
}

mcse_at_percentiles <- function(x) {
  vapply(percentiles, function(p) posterior::mcse_quantile(x, probs = p), numeric(1))
}

summarise_study <- function(rows) {
  quantities <- rows |>
    group_by(prior, predictors, k, n, correlation, quantity) |>
    summarise(draws = list(do.call(cbind, draws)), .groups = "drop")
  # three groups of rows, each against what is known about the prior
  exact <- Map(reference_of, seq_len(nrow(quantities)), list(quantities))
  compared <- bind_rows(Map(function(i, references) {
    row <- quantities[i, ]
    bind_rows(lapply(references, function(reference) {
      compare(row$draws[[1]], reference, row[c("prior", "predictors", "quantity")])
    }))
  }, seq_len(nrow(quantities)), exact))

  distances <- c("ks_distance", "critical_at_01", "ess")
  percentile_rows <- select(compared, -all_of(distances))
  list(
    percentiles = percentile_rows,
    beyond_reference = beyond_reference(percentile_rows),
    ks = distinct(compared[c("prior", "predictors", "quantity", "against", distances)]),
    runs = rows |>
      distinct(prior, predictors, dataset, divergent) |>
      group_by(prior, predictors) |>
      summarise(runs = n(), divergent_transitions = sum(divergent), .groups = "drop")
  )
}

## What a quantity's draws are compared with: a distribution where one is known,
## and else draws of the prior as a recipe (draw_coefficients_from_prior())
##   R-squared             Beta(a, 1); for independent_partial_r with more than one
##                         predictor no formula is known: the recipe
##   partial correlation   the recipe; for independent_partial_r also exactly U(-1, 1)
reference_of <- function(i, quantities) {
  row <- quantities[i, ]
  independent <- row$prior == "independent_partial_r"
  if (row$quantity == "R-squared" && (!independent || row$k == 1)) {
    a <- switch(row$prior,
      independent_partial_r = , flat_r = 1 / 2, joint_partial_r = row$k / 2, flat_r_squared = 1
    )
    return(list(list(
      against = sprintf("Beta(%g, 1)", a), quantile = function(p) qbeta(p, a, 1),
      cdf = function(x) pbeta(x, a, 1)
    )))
  }
  recipe <- list(against = "the recipe", draws = recipe_of(row))
  uniform <- list(
    against = "U(-1, 1)", quantile = function(p) qunif(p, -1, 1),
    cdf = function(x) punif(x, -1, 1)
  )
  if (independent && row$quantity != "R-squared") list(recipe, uniform) else list(recipe)
}

recipe_of <- function(row) {
  covariance <- covariance_of(prior_only(row)$x)
  name <- if (row$predictors == "three_correlated") "three" else row$predictors
  slopes <- with_stream_of(
    paste0("prior-recipe-", row$prior, "-", name),
    draw_coefficients_from_prior(recipe_draws, covariance, prior = row$prior)
  )
  if (row$quantity == "R-squared") return(as.vector(attr(slopes, "R_squared")))
  j <- match(row$quantity, partial_name(1:3))
  as_partial(slopes[, j] * spread_left(covariance)[j])
}

## The percentiles against the expected ones, and the KS distance between the two
## distributions next to its .01 critical value
compare <- function(x, reference, labels) {
  ess <- posterior::ess_bulk(x)
  mcse <- mcse_at_percentiles(x)
  if (is.null(reference$draws)) {
    expected <- reference$quantile(percentiles)
    other <- reference$cdf
    critical <- 1.63 / sqrt(ess)
  } else {
    expected <- quantile(reference$draws, percentiles, names = FALSE)
    mcse <- sqrt(mcse^2 + mcse_at_percentiles(reference$draws)^2)
    other <- reference$draws
    critical <- 1.63 * sqrt((ess + recipe_draws) / (ess * recipe_draws))
  }
  tibble(
    labels, against = reference$against, percentile = 100 * percentiles, expected,
    estimate = quantile(as.vector(x), percentiles, names = FALSE), mcse,
    distance_in_mcse = (estimate - expected) / mcse,
    ks_distance = unname(suppressWarnings(ks.test(as.vector(x), other)$statistic)),
    critical_at_01 = critical, ess = round(ess)
  )
}
