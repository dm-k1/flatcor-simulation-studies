one <- function(prior, ...) {
  data_from_prior(prior, k = 3, n = 50, purpose = "unit test", replication = 1, ...)
}

test_that("a dataset is the same every time, and its outcome follows from its parts", {
  data <- one("flat_r")
  expect_identical(one("flat_r"), data)
  expect_equal(dim(data$predictors), c(50, 3))
  signal <- data$intercept + drop(data$predictors %*% data$coefficients)
  expect_lt(abs(sd(data$outcome - signal) / data$noise_sd - 1), 0.5)
})

test_that("the priors share the predictors and the noise, not the coefficients", {
  all <- lapply(project_priors, one)
  for (data in all[-1]) {
    expect_identical(data$predictors, all[[1]]$predictors)
    expect_identical(data$noise_sd, all[[1]]$noise_sd)
  }
  expect_length(unique(lapply(all, `[[`, "coefficients")), length(project_priors))
})

test_that("data from the model without x1 have a slope of 0 for x1", {
  data <- one("flat_r", x1 = "reduced", location_scale = "fixed")
  expect_identical(data$coefficients[1], 0)
  expect_true(all(data$coefficients[-1] != 0))
  expect_equal(c(data$intercept, data$noise_sd), c(0, 1))
})
