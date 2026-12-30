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

test_that("2a: the rank is the number of the 99 draws below the true value", {
  study <- study_of("2a_posterior")$functions
  data <- withr::with_seed(1, study$truth_and_data("flat_r", 50, 3))
  data$slopes[1] <- 0.5005
  data$noise_sd <- 10
  data$r_squared <- -1
  # 1,000 draws that rise: every tenth is ranked, without the last of the 100
  rising <- seq_len(1000) / 1000
  draws <- cbind(
    b_Intercept = 0,
    b_x1 = rising,
    b_x2 = 0,
    b_x3 = 0,
    sigma = rising + 1,
    R_squared = rising
  )
  study$fit_flatcor <- function(...) structure(list(), seed = 7)
  study$draws_with_r_squared <- function(fit) posterior::as_draws_matrix(draws)
  study$divergent_transitions <- function(fit) 2

  one <- study$ranks_in_posterior(data, "flat_r")
  expect_equal(
    one$measured$variable,
    c("b_x1", "sigma", "R_squared", "log_likelihood")
  )
  log_likelihoods <- study$log_likelihood(
    data,
    draws[, "b_Intercept"],
    draws[, c("b_x1", "b_x2", "b_x3")],
    draws[, "sigma"]
  )
  truth <- study$log_likelihood(
    data,
    data$intercept,
    t(data$slopes),
    data$noise_sd
  )
  ranked <- log_likelihoods[seq(1, 981, by = 10)]
  ranks <- c(50, 99, 0, sum(ranked < truth))
  expect_equal(one$other$rank, ranks)
  expect_equal(one$measured$scaled_rank, ranks / 99)
  expect_equal(unique(one$other$seed), 7)
  expect_equal(unique(one$other$divergent), 2)
})

test_that("2a: the log likelihood is right, and shows if data are ignored", {
  study <- study_of("2a_posterior")$functions
  withr::local_seed(1)
  data <- study$truth_and_data("flat_r", 50, 3)
  fitted <- data$intercept + drop(data$x %*% data$slopes)
  expect_equal(
    study$log_likelihood(data, data$intercept, t(data$slopes), data$noise_sd),
    sum(dnorm(data$y, fitted, data$noise_sd, log = TRUE))
  )
  # how many of 99 draws from the prior, instead of the posterior, are below the
  # truth
  share_below <- replicate(50, {
    data <- study$truth_and_data("flat_r", 50, 3)
    truth <- study$log_likelihood(
      data,
      data$intercept,
      t(data$slopes),
      data$noise_sd
    )
    noise_sd <- rlnorm(99, 0, 1)
    slopes <- noise_sd *
      matrix(
        draw_coefficients_from_prior(
          99,
          study$covariance_of(data$x),
          prior = "flat_r"
        ),
        99
      )
    draws <- study$log_likelihood(data, rnorm(99, 0, 10), slopes, noise_sd)
    mean(draws < truth)
  })
  expect_gt(mean(share_below), 0.9) # 0.5 if they came from the posterior
})

test_that("2a: even ranks are as expected, and stop at about 523 datasets", {
  study <- study_of("2a_posterior")$functions
  table <- function(rank) {
    study$rank_tables(data.frame(
      prior = "flat_r",
      k = 3,
      n = 50,
      variable = "sigma",
      scaled_rank = rank / 99,
      divergent = 0,
      ess = 500
    ))$ranks
  }
  even <- table(rep(0:99, 5))
  expect_equal(even$quantity, c("mean rank", "SD of the ranks"))
  expect_equal(even$estimate, even$expected, tolerance = 0.01)
  # the MCSE of the SD, against the SDs of many sets of even ranks
  sds <- withr::with_seed(
    1,
    replicate(4000, sd(sample(0:99, 500, replace = TRUE) / 99))
  )
  expect_equal(even$mcse[2] / sd(sds), 1, tolerance = 0.05)
  # too high, and a posterior that is too narrow
  expect_gt(table(rep(20:99, 5))$distance_in_mcse[1], 5)
  expect_gt(table(rep(c(0:30, 69:99), 5))$distance_in_mcse[2], 5)

  now <- sd(rep(0:99, 5) / 99) / sqrt(500) # as mcse_of_means()
  expect_equal(ceiling(500 * (now / 0.01275)^2), 523, tolerance = 0.005)
})
