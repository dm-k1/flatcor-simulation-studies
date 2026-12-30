test_that("3a: every run has the model with x1 against the one without it", {
  x1 <- "y ~ x1 + x2 + x3 against y ~ x2 + x3"

  study <- study_of("3a_noise")$functions
  with_recorded_models(study)
  data <- withr::with_seed(1, study$data_from_prior("flat_r", 50, 3))
  one <- study$repeated_bayes_factor(data, "flat_r", runs = 2)
  expect_equal(one$measured$run, 1:2)
  expect_equal(one$other$compared, c(x1, x1))
  expect_equal(one$other$priors, rep("flat_r, flat_r", 2))
  expect_equal(one$measured$log_bf, rep(sum(data$y, data$x), 2))
})

test_that("3a: the noise is that of the runs on one dataset", {
  study <- study_of("3a_noise")$functions
  # every dataset has the same noise, twice what is reported (as a root mean
  # square: 0.2^2 and 1.4^2 are 1 on average): known exactly
  results <- expand.grid(run = 1:5, dataset = 1:50)
  results$log_bf <- results$dataset + results$run
  results$error <- sd(1:5) / 2 * rep(c(0.2, 1.4), 125)
  results$divergent <- 0
  noise <- study$noise(results)
  expect_equal(
    c(noise$datasets, noise$sd_of_log_bf, noise$times_reported),
    c(50, sd(1:5), 2)
  )
  expect_equal(study$mcse_of_pooled_sd(results), 0)
  # noise that differs between datasets: the MCSE is the spread over many
  # simulations
  many <- withr::with_seed(
    1,
    replicate(1000, {
      sizes <- rep(sample(c(1, 2), 100, replace = TRUE), each = 5)
      results <- data.frame(
        dataset = rep(1:100, each = 5),
        log_bf = rnorm(500, sd = sizes)
      )
      c(
        sqrt(mean(tapply(results$log_bf, results$dataset, var))),
        study$mcse_of_pooled_sd(results)
      )
    })
  )
  expect_equal(
    mean(many[2, ]) / (sd(many[1, ]) / mean(many[1, ])),
    1,
    tolerance = 0.1
  )
})
