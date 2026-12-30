## Which models the studies fit and compare, without fitting them: the right
## formula, data, prior and settings, and the right one first

test_that("1a: the model only draws from the prior, with priors that are proper", {
  study <- study_of("1a_prior_sampling")$functions
  data <- withr::with_seed(1, study$exact_predictors(60, 3, 0))
  asked <- NULL
  method <- function(...) {
    asked <<- asked_for(...)
    stop("no fit in a test")
  }
  expect_error(study$prior_draws(data, method), "no fit in a test")
  expect_equal(deparse1(asked$formula), "y ~ x1 + x2 + x3")
  expect_equal(asked$data, data)
  expect_equal(asked$settings$sample_prior, "only")
  expect_equal(asked$settings$other_priors, study$proper_priors())
})

test_that("1b: all predictors against none, and x1, in every version that has it", {
  study <- study_of("1b_invariance")$functions
  with_recorded_models(study)
  data <- withr::with_seed(
    1,
    study$data_in_three_versions(60, 0.3, 0.2, 0, 0.4)
  )
  one <- study$bayes_factors_of_versions(data, asked_for)
  all <- "y ~ x1 + x2 + x3 against y ~ 1"
  x1 <- "y ~ x1 + x2 + x3 against y ~ x2 + x3"
  versions <- c("original", "original", "rescaled", "rescaled", "recoded")
  expect_equal(one$measured$version, versions)
  expect_equal(
    one$measured$bayes_factor,
    c("all predictors", "x1", "all predictors", "x1", "all predictors")
  )
  expect_equal(one$other$compared, c(all, x1, all, x1, all))
  # each with the data of its own version
  expect_equal(one$measured$log_bf, unname(vapply(data[versions], sum, 1)))
})

test_that("2a: the model has the prior that the true values come from", {
  study <- study_of("2a_posterior")$functions
  data <- withr::with_seed(1, study$truth_and_data("flat_r", 50, 3))
  asked <- NULL
  study$fit_flatcor <- function(...) {
    asked <<- asked_for(...)
    stop("no fit in a test")
  }
  expect_error(study$ranks_in_posterior(data, "flat_r"), "no fit in a test")
  expect_equal(deparse1(asked$formula), "y ~ x1 + x2 + x3")
  expect_equal(asked$data, data.frame(y = data$y, data$x))
  expect_equal(asked$prior, "flat_r")
  expect_equal(asked$settings$other_priors, study$proper_priors())
  # one chain, with 1,000 draws after the warmup
  expect_equal(c(asked$settings$chains, asked$settings$iter), c(1, 2000))
})

test_that("3a: the model with x1 against the one without it, with one prior", {
  x1 <- "y ~ x1 + x2 + x3 against y ~ x2 + x3"

  study <- study_of("3a_calibration")$functions
  with_recorded_models(study)
  data <- withr::with_seed(1, study$half_without_x1("flat_r", 50, 3, 2))
  one <- study$probability_without_x1(data, "flat_r")
  expect_equal(one$other$compared, x1)
  expect_equal(one$other$priors, "flat_r, flat_r")
  expect_equal(one$other$log_bf, sum(data$y, data$x))

  study <- study_of("3a_noise")$functions
  with_recorded_models(study)
  one <- study$repeated_bayes_factor(data, "flat_r", runs = 2)
  expect_equal(one$measured$run, 1:2)
  expect_equal(one$other$compared, c(x1, x1))
  expect_equal(one$other$priors, rep("flat_r, flat_r", 2))
  expect_equal(one$measured$log_bf, rep(sum(data$y, data$x), 2))
})

test_that("3b.1, 3b.2: all predictors against none, at every step", {
  study <- study_of("3b_fixed_r_squared")$functions
  with_recorded_models(study)
  data <- withr::with_seed(1, study$set_r_squared(20, 3, 0.9, 0.9999, 4))
  one <- study$evidence_for_predictors(data, asked_for)
  expect_equal(one$other$compared, rep("y ~ x1 + x2 + x3 against y ~ 1", 4))
  expect_equal(one$measured$log_bf, vapply(data$observed, sum, 1))
  # smaller steps for both models
  expect_equal(unique(unlist(one$other$settings)), 0.99)
})

test_that("without x1 the other slopes come from the prior of the model without it", {
  study <- study_of("3a_calibration")$functions
  covariance <- NULL
  study$draw_coefficients_from_prior <- function(n, given, prior) {
    covariance <<- given
    matrix(1, n, ncol(given))
  }
  without <- withr::with_seed(
    1,
    study$data_from_prior("flat_r", 50, 3, without_x1 = TRUE)
  )
  expect_equal(covariance, study$covariance_of(without$x)[-1, -1])
  expect_equal(without$slopes, c(0, 1, 1))
  with <- withr::with_seed(1, study$data_from_prior("flat_r", 50, 3))
  expect_equal(covariance, study$covariance_of(with$x))
  expect_equal(with$slopes, c(1, 1, 1))
})
