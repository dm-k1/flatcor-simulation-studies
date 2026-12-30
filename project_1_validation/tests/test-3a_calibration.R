test_that("3a: x1 has no effect in half the datasets of part A", {
  study <- study_of("3a_calibration")$functions
  with_made_up_bayes_factors(study, log(3))
  data <- lapply(1:4, function(i) {
    study$half_without_x1("flat_r", n = 50, k = 3, dataset = i)
  })
  odd <- c(TRUE, FALSE, TRUE, FALSE)
  expect_equal(vapply(data, function(one) one$slopes[[1]] == 0, NA), odd)
  ones <- lapply(data, study$probability_without_x1, prior = "flat_r")
  expect_equal(vapply(ones, function(one) one$other$without_x1, NA), odd)
  expect_equal(ones[[1]]$measured$probability_without_x1, 1 / 4)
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
})

test_that("3a: calibration sees right, too high and too strong Bayes factors", {
  study <- study_of("3a_calibration")$functions
  # probabilities of 1/2 on average, and models that follow them
  right <- withr::with_seed(1, {
    log_bf <- rnorm(5000, sd = 2)
    data.frame(
      log_bf,
      without_x1 = runif(5000) < plogis(-log_bf),
      error = rep(c(0.05, 0.01), 2500),
      divergent = 0
    )
  })
  largest <- study$calibration(transform(
    right,
    probability_without_x1 = plogis(-log_bf)
  ))$largest_error
  expect_equal(largest, c(0.05, 0.05))
  off <- function(results) {
    results$probability_without_x1 <- plogis(-results$log_bf)
    table <- study$calibration(results)
    (table$estimate - table$expected) / table$mcse
  }
  expect_lt(max(abs(off(right))), 3)
  expect_lt(off(transform(right, log_bf = log_bf + log(1.5)))[1], -5)
  expect_lt(off(transform(right, log_bf = 1.5 * log_bf))[2], -5)
  expect_gt(off(transform(right, log_bf = log_bf / 1.5))[2], 5)
})
