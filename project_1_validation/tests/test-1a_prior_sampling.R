test_that("1a: every run has the same covariance, exactly the design's", {
  study <- study_of("1a_prior_sampling")$functions
  for (seed in 1:2) {
    x <- withr::with_seed(seed, study$exact_predictors(60, 3, 0.4))[-1]
    expect_equal(
      unname(study$covariance_of(x)),
      study$correlation_matrix(3, 0.4)
    )
  }
})

test_that("1a: the model only draws from the prior, with proper priors", {
  study <- study_of("1a_prior_sampling")$functions
  data <- withr::with_seed(1, study$exact_predictors(60, 3, 0))
  with_made_up_draws(
    study,
    cbind(b_x1 = 1:8, b_x2 = 0, b_x3 = 0, sigma = 1, R_squared = 0.5)
  )
  study$prior_draws(data, study$flatcor_models$flat_r)
  asked <- study$asked_model
  expect_equal(deparse1(asked$formula), "y ~ x1 + x2 + x3")
  expect_equal(asked$data, data)
  expect_equal(asked$settings$sample_prior, "only")
  expect_equal(asked$settings$other_priors, study$proper_priors())
})

test_that("1a: a row per quantity, with the slopes in noise units", {
  study <- study_of("1a_prior_sampling")$functions
  # uncorrelated with variance 1: a partial correlation is f / sqrt(1 + f^2),
  # with f the slope divided by sigma
  data <- withr::with_seed(1, study$exact_predictors(60, 2, 0))
  f <- withr::with_seed(2, matrix(rnorm(80), 40))
  sigma <- withr::with_seed(3, rlnorm(40))
  r_squared <- (1:40) / 41
  draws <- cbind(
    b_x1 = f[, 1] * sigma,
    b_x2 = f[, 2] * sigma,
    sigma,
    R_squared = r_squared
  )
  with_made_up_draws(study, in_chains(draws, 4))
  one <- study$prior_draws(data, study$flatcor_models$flat_r)
  expect_equal(
    one$measured$quantity,
    c("R_squared", "partial_correlations", "partial_correlations")
  )
  expected <- cbind(r_squared, f / sqrt(1 + f^2))
  expect_equal(
    one$measured$draws,
    lapply(1:3, function(i) matrix(expected[, i], ncol = 4))
  )
  expect_equal(unique(one$other$seed), 7)
  expect_equal(unique(one$other$divergent), 2)

  expect_equal(
    one$measured$variable[1:2],
    c("R_squared", "partial correlation of x1")
  )

  # one predictor: only R-squared
  data <- withr::with_seed(1, study$exact_predictors(60, 1, 0))
  one <- study$prior_draws(data, study$flatcor_models$flat_r)
  expect_equal(one$measured$variable, "R_squared")
})

test_that("1a: the effective draws are those of the least certain quartile", {
  study <- study_of("1a_prior_sampling")$functions
  # which quarter a draw is in changes slowly in the lower half only, so the
  # first quartile is the least certain
  draws <- withr::with_seed(1, {
    quarter <- rep(sample(c(0, 1), 100, replace = TRUE), each = 10)
    upper <- rbinom(1000, 1, 0.5)
    matrix(ifelse(upper == 1, 2, quarter) + runif(1000), ncol = 4)
  })
  ess <- function(p) unname(posterior::ess_quantile(draws, p))
  expect_lt(ess(0.25), 0.7 * ess(0.75))
  expect_equal(study$effective_draws(draws), ess(0.25))
})

test_that("1a: the largest gap between the distributions, next to chance's", {
  study <- study_of("1a_prior_sampling")$functions
  x <- withr::with_seed(1, matrix(runif(40000), ncol = 40))
  check <- list(distribution = "beta", beta_a = 1)
  expect_lt(study$largest_gap(x, check), study$gap_by_chance(40000))
  expect_equal(study$largest_gap(x * 0.97, check) / 0.03, 1, tolerance = 0.2)
  expect_equal(
    study$largest_gap(2 * x - 1, list(distribution = "uniform")),
    study$largest_gap(x, check)
  )
})

test_that("1a: chance explains 1 point at 26,569 draws, less with more runs", {
  study <- study_of("1a_prior_sampling")$functions
  expect_equal(study$gap_by_chance(26569), 0.01)
  # compared with the recipe it takes more
  recipe <- study$draws_expected(list(distribution = "recipe"))
  expect_equal(study$gap_by_chance(30636, recipe), 0.01, tolerance = 1e-4)
  expect_equal(study$draws_expected(list(distribution = "beta")), Inf)

  run <- function(seed) withr::with_seed(seed, matrix(runif(4000), 1000))
  results <- tibble::tibble(
    method = "flat_r",
    k = 3,
    quantity = "R_squared",
    variable = "R_squared",
    draws = lapply(1:4, run)
  )
  now <- study$chance_gap(results)
  expect_equal(now$precision / (1.63 / sqrt(16000)), 1, tolerance = 0.1)
  # as many runs as give 26,569 draws of 4,000 each
  needed <- SimScheduler::needed_for_mcse(now$precision, 0.01, 4)
  expect_equal(needed, 7, tolerance = 0.2)
  # the table counts over all runs
  results <- cbind(results, n = 60, correlation = 0, divergent = 1:4)
  gaps <- study$gap_tables(tibble::as_tibble(results))$gaps
  expect_equal(c(gaps$runs, gaps$divergent), c(4, 10))
  # the rule does not look at whether the draws are right
  wrong <- results
  wrong$draws <- lapply(results$draws, function(x) x / 2)
  expect_equal(study$chance_gap(wrong), now)
})

test_that("1a: each prior drawn in R, without Stan, is as expected", {
  opened <- study_of("1a_prior_sampling")
  study <- opened$functions
  design <- opened$tasks
  expect_equal(
    paste(design$k, design$correlation),
    c("1 0", "3 0", "3 0.4", "8 0", "8 0.4")
  )

  # the draws as a run would give them: R-squared and the partial correlation of
  # x2
  settings <- merge(
    design[design$k > 1, c("k", "n", "correlation")],
    names(study$flatcor_models)
  )
  names(settings)[4] <- "method"
  results <- lapply(seq_len(nrow(settings)), function(i) {
    one <- settings[i, ]
    covariance <- study$correlation_matrix(one$k, one$correlation)
    slopes <- withr::with_seed(
      i,
      draw_coefficients_from_prior(1e5, covariance, one$method)
    )
    draws <- list(
      attr(slopes, "R_squared"),
      study$partial_correlations_of(slopes, covariance)[, 2]
    )
    quantity <- c("R_squared", "partial_correlations")
    tibble::tibble(
      one,
      quantity,
      variable = quantity,
      draws = lapply(draws, matrix, ncol = 4),
      divergent = 0
    )
  })
  gaps <- withr::with_seed(
    1,
    study$gap_tables(dplyr::bind_rows(results))$gaps
  )
  expect_equal(nrow(gaps), 2 * nrow(settings))
  # `chance_gap` holds for 99% of gaps, 1.2 times that for 99.9%
  expect_lt(max(gaps$gap / gaps$chance_gap), 1.2)

  # with one predictor R-squared is the square of a flat r, for these three
  for (method in setdiff(names(study$flatcor_models), "flat_r_squared")) {
    expect_equal(
      study$expected_distribution(method, "R_squared", 1)$beta_a,
      1 / 2
    )
  }
})

test_that("1a: the curve of a share is flat for a = k / 2, the joint prior", {
  study <- study_of("1a_prior_sampling")$functions
  at <- seq(-0.99, 0.99, by = 0.01)
  expect_equal(
    study$share_of_beta(1.5, 3)(at),
    punif(at, -1, 1),
    tolerance = 1e-4
  )
  expect_equal(
    study$share_of_beta(4, 8)(at),
    punif(at, -1, 1),
    tolerance = 1e-4
  )
})
