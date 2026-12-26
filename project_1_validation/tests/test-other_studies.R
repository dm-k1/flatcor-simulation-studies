root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
open_plan <- function(name) withr::with_dir(root, SimScheduler::read_study(name))

test_that("2a, 3a: data from the prior have the size that is asked for", {
  study <- open_plan("2a_posterior")$functions
  for (method in c("independent_partial_r", "flat_r")) {
    data <- withr::with_seed(1, study$data_from_prior(method, n = 50, k = 3))
    expect_equal(dim(data$x), c(50, 3))
    expect_length(data$y, 50)
    expect_length(data$slopes, 3)
  }
})

test_that("1a: the gap is the largest one between the distributions, next to chance's", {
  study <- open_plan("1a_prior_sampling")$functions
  x <- withr::with_seed(1, matrix(runif(40000), ncol = 40))
  check <- list(distribution = "beta", beta_a = 1)
  expect_lt(study$largest_gap(x, check), study$gap_by_chance(40000, "beta"))
  expect_equal(study$largest_gap(x * 0.97, check), 0.03, tolerance = 0.2)
  expect_equal(
    study$largest_gap(2 * x - 1, list(distribution = "uniform")),
    study$largest_gap(x, check)
  )
})

test_that("1a: chance explains 1 percentage point at 26,569 draws, and less with more runs", {
  study <- open_plan("1a_prior_sampling")$functions
  expect_equal(study$gap_by_chance(26569, "beta"), 0.01)
  expect_equal(study$gap_by_chance(26569, "uniform"), 0.01)
  expect_gt(study$gap_by_chance(26569, "recipe"), 0.01)
  expect_equal(study$gap_by_chance(30636, "recipe"), 0.01, tolerance = 1e-4)

  run <- function(seed) withr::with_seed(seed, matrix(runif(4000), 1000))
  results <- tibble::tibble(
    method = "flat_r",
    k = 3,
    quantity = "R_squared",
    variable = "R_squared",
    draws = lapply(1:4, run)
  )
  expect_equal(unname(study$chance_gap(results)), 1.63 / sqrt(16000), tolerance = 0.1)
  # the rule does not look at whether the draws are right
  wrong <- results
  wrong$draws <- lapply(results$draws, function(x) x / 2)
  expect_equal(study$chance_gap(wrong), study$chance_gap(results))
})

test_that("1a: drawing each prior in R, without Stan, gives the expected distributions", {
  opened <- open_plan("1a_prior_sampling")
  study <- opened$functions
  plan <- opened$plan
  names(plan) <- sub("^arg_", "", names(plan))
  expect_equal(paste(plan$k, plan$correlation), c("1 0", "3 0", "3 0.4", "8 0", "8 0.4"))

  quantities <- c("R_squared", "partial_correlations")
  checks <- merge(plan, expand.grid(method = study$flatcor_priors, quantity = quantities))
  checks <- checks[checks$k > 1, ]
  for (i in seq_len(nrow(checks))) {
    check <- as.list(checks[i, ])
    check[c("method", "quantity")] <- lapply(check[c("method", "quantity")], as.character)
    check <- c(check, study$expected_distribution(check$method, check$quantity, check$k))
    if (check$distribution == "recipe") {
      next # that is this same draw
    }
    covariance <- study$correlation_matrix(check$k, check$correlation)
    slopes <- withr::with_seed(i, {
      draw_coefficients_from_prior(1e5, covariance, prior = check$method)
    })
    x <- if (check$quantity == "R_squared") {
      attr(slopes, "R_squared")
    } else {
      study$partial_correlations(slopes, covariance)[, 2]
    }
    # chance stays below this in 99.9% of cases
    expect_lt(study$largest_gap(as.vector(x), check), 1.95 / sqrt(1e5))
  }
  # with one predictor R-squared is the square of a flat r, for these three
  for (method in setdiff(study$flatcor_priors, "flat_r_squared")) {
    expect_equal(study$expected_distribution(method, "R_squared", 1)$beta_a, 1 / 2)
  }
})

test_that("1a: the results table has every prior and quantity, below chance's gap when right", {
  withr::local_seed(1) # also for the recipe's draws
  study <- open_plan("1a_prior_sampling")$functions
  covariance <- study$correlation_matrix(3, 0.4)
  results <- dplyr::bind_rows(lapply(study$flatcor_priors, function(method) {
    slopes <- draw_coefficients_from_prior(20000, covariance, method)
    x <- cbind(
      R_squared = as.vector(attr(slopes, "R_squared")),
      study$partial_correlations(slopes, covariance)
    )
    dplyr::bind_rows(lapply(colnames(x), function(variable) {
      tibble::tibble(
        k = 3,
        n = 60,
        correlation = 0.4,
        method,
        quantity = if (variable == "R_squared") variable else "partial_correlations",
        variable,
        divergent = 1,
        draws = lapply(1:2, function(run) {
          matrix(x[seq_len(10000) + 10000 * (run - 1), variable], ncol = 4)
        })
      )
    }))
  }))
  expect_length(study$chance_gap(results), 16)
  gaps <- study$summarise_study(results)$gaps
  expect_equal(nrow(gaps), 16)
  expect_equal(gaps$runs, rep(2, 16))
  expect_equal(gaps$divergent, rep(2, 16))
  expect_true(all(gaps$gap < gaps$chance_gap))
})

test_that("1a: the exact curve of a share is flat for a = k / 2, the joint prior", {
  study <- open_plan("1a_prior_sampling")$functions
  at <- seq(-0.99, 0.99, by = 0.01)
  expect_equal(study$share_of_beta(1.5, 3)(at), punif(at, -1, 1), tolerance = 1e-4)
  expect_equal(study$share_of_beta(4, 8)(at), punif(at, -1, 1), tolerance = 1e-4)
})

test_that("2a: evenly spread ranks are as expected, and stop at about 523 datasets", {
  study <- open_plan("2a_posterior")$functions
  table <- function(rank) {
    study$summarise_study(data.frame(
      method = "flat_r",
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
  sds <- withr::with_seed(1, replicate(4000, sd(sample(0:99, 500, replace = TRUE) / 99)))
  expect_equal(even$mcse[2], sd(sds), tolerance = 0.05)
  # too high, and a posterior that is too narrow
  expect_gt(table(rep(20:99, 5))$distance_in_mcse[1], 5)
  expect_gt(table(rep(c(0:30, 69:99), 5))$distance_in_mcse[2], 5)

  now <- sd(rep(0:99, 5) / 99) / sqrt(500) # as `mcse` in the plan
  expect_equal(ceiling(500 * (now / 0.01275)^2), 523, tolerance = 0.005)
})

test_that("2b: every method is compared with OLS on the same datasets", {
  study <- open_plan("2b_estimation")$functions
  results <- expand.grid(
    slope = c("x1", "x2"),
    dataset = 1:20,
    method = study$methods,
    stringsAsFactors = FALSE
  )
  half <- ifelse(results$method == "OLS", 0.4, 0.1) * results$dataset / 10 # half an interval's width
  results <- transform(
    results,
    k = 2,
    n = 50,
    correlation = 0,
    slopes = "sparse",
    truth = 0.2,
    estimate = 0.3,
    lower = 0.2 - half,
    upper = 0.2 + half,
    prediction_error = ifelse(method == "OLS", 2, 1) * dataset,
    divergent = 1
  )
  table <- study$summarise_study(results)$estimates
  of <- function(quantity) table$estimate[startsWith(table$quantity, quantity)]
  expect_equal(of("interval score"), rep(0.25, 6))
  expect_equal(of("interval width"), rep(0.25, 6))
  expect_equal(of("prediction error"), rep(0.5, 6))
  expect_equal(of("bias"), rep(0.5, 7))
  expect_equal(of("coverage"), rep(1, 7))
  expect_true(all(table$mcse[startsWith(table$quantity, "coverage")] > 0)) # not 0
  expect_equal(unique(table$divergent), 20) # per fit, not per slope
  expect_equal(as.vector(study$estimates(results)), rep(0.25, 6))
})

test_that("the bootstrap MCSE is the spread of the estimates over many simulations", {
  # per study: made-up results of one simulation, whose estimates vary as in the study
  spread_and_mcse <- function(study, simulated) {
    many <- replicate(400, study$estimates(simulated())[1])
    mcse <- replicate(30, SimScheduler::bootstrap_mcse(simulated(), study$estimates, 200)[1])
    c(sd(many), mean(mcse))
  }
  score <- open_plan("2b_estimation")$functions
  noise <- open_plan("3a_noise")$functions
  slope <- open_plan("3b_nested_models")$functions
  withr::with_seed(1, {
    # OLS and the others on the same 100 datasets
    of_2b <- spread_and_mcse(score, function() {
      fits <- expand.grid(dataset = 1:100, method = score$methods, stringsAsFactors = FALSE)
      width <- rexp(100)[fits$dataset] * ifelse(fits$method == "OLS", 1, 0.8) + rexp(700) / 2
      data.frame(fits, lower = 0, upper = width, truth = 0)
    })
    # noise that differs between datasets
    of_3a <- spread_and_mcse(noise, function() {
      sizes <- rep(sample(c(1, 2), 100, replace = TRUE), each = 5)
      data.frame(dataset = rep(1:100, each = 5), log_bf = rnorm(500, sd = sizes))
    })
    of_3b <- spread_and_mcse(slope, function() {
      n <- rep(c(50, 200, 1000), each = 60)
      data.frame(task = n, n, dataset = 1:60, method = "flat_r", log_bf_true = log(n) + rnorm(180))
    })
  })
  expect_equal(of_2b[2], of_2b[1], tolerance = 0.12)
  expect_equal(of_3a[2], of_3a[1], tolerance = 0.12)
  expect_equal(of_3b[2], of_3b[1], tolerance = 0.12)
})

test_that("2b: the interval score is the width, plus 40 times the miss", {
  study <- open_plan("2b_estimation")$functions
  # contains the truth; just below it; far above it
  expect_equal(study$interval_score(c(0, -0.5, 1), c(1, 0.1, 2), 0.2), c(1, 0.6 + 4, 1 + 32))
  # the 95% interval itself scores best: a narrower or a wider one is worse
  truth <- qnorm(ppoints(1e5))
  scores <- vapply(c(1.6, 1.96, 2.4), function(z) mean(study$interval_score(-z, z, truth)), 1)
  expect_equal(which.min(scores), 2)
})

test_that("2b: least squares' score is over all slopes", {
  opened <- open_plan("2b_estimation")
  study <- opened$functions
  study$methods <- "OLS"
  arguments <- opened$arguments[[which(opened$plan$arg_k == 10)[1]]]
  one <- withr::with_seed(1, do.call(study$estimated_slopes, arguments))
  results <- cbind(one$measured, one$other)
  true_slopes <- c(0.2, 0.3, rep(0, 8)) # sparse
  expect_equal(dim(one$data), c(arguments$n, 11))
  fit <- lm(y ~ ., one$data)
  interval <- unname(confint(fit)[-1, ])
  expect_equal(results$slope, paste0("x", 1:10))
  expect_equal(results$truth, true_slopes)
  expect_equal(cbind(results$lower, results$upper), interval)
  expect_equal(results$sd, unname(summary(fit)$coefficients[-1, "Std. Error"]))
  missed <- pmax(interval[, 1] - true_slopes, true_slopes - interval[, 2], 0)
  score <- mean(study$interval_score(results$lower, results$upper, results$truth))
  expect_equal(score, mean(interval[, 2] - interval[, 1] + 40 * missed))
})

test_that("3a: x1 has no effect in half the datasets of part A", {
  study <- open_plan("3a_calibration")$functions
  study$bayes_factor_of <- function(...) tibble::tibble(log_bf = log(3), error = 0) # no fits
  ones <- lapply(1:4, function(i) study$bayes_factor_for_x1("flat_r", n = 50, k = 3, dataset = i))
  odd <- c(TRUE, FALSE, TRUE, FALSE)
  expect_equal(vapply(ones, function(one) one$other$without_x1, NA), odd)
  expect_equal(vapply(ones, function(one) one$data$slopes[[1]] == 0, NA), odd)
  expect_equal(ones[[1]]$measured$probability_without_x1, 1 / 4)
})

test_that("3a: the noise is that of the runs on one dataset", {
  study <- open_plan("3a_noise")$functions
  study$bayes_factor_of <- function(...) tibble::tibble(log_bf = 0, error = 0) # no fits
  one <- study$repeated_bayes_factor("flat_r", n = 50, k = 3, runs = 5)
  expect_equal(one$measured$run, 1:5)
  expect_equal(nrow(one$other), 5)
  expect_false(anyDuplicated(one$other$seed) > 0)

  # every dataset has the same noise, twice what is reported: known exactly
  results <- expand.grid(run = 1:5, dataset = 1:50)
  results$log_bf <- results$dataset + results$run
  results$error <- sd(1:5) / 2
  results$divergent <- 0
  noise <- study$noise(results)
  expect_equal(c(noise$datasets, noise$sd_of_log_bf, noise$times_reported), c(50, sd(1:5), 2))
  expect_equal(noise$relative_mcse_of_sd, 0)
})

test_that("3a: calibration finds right Bayes factors, too high ones and too strong ones", {
  study <- open_plan("3a_calibration")$functions
  # probabilities of 1/2 on average, and models that follow them
  right <- withr::with_seed(1, {
    log_bf <- rnorm(5000, sd = 2)
    data.frame(log_bf, without_x1 = runif(5000) < plogis(-log_bf), error = 0.01, divergent = 0)
  })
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

test_that("every study has the same parts, and every CSV is what its R file makes", {
  files <- withr::with_dir(root, normalizePath(Sys.glob("project_1_validation/plan/*.csv")))
  expect_length(files, 9)
  for (file in files) {
    code <- readLines(sub("csv$", "R", sub("/plan/", "/studies/", file, fixed = TRUE)))
    parts <- gsub("^## ---- | -+$", "", grep("^## ----", code, value = TRUE))
    expect_identical(parts[c(1, length(parts))], c("One dataset", "The results tables"))
    # not the mean of a column, or not an MCSE
    expect_true(all(parts %in% c(parts[c(1, length(parts))], "The estimates", "How precise")))

    # run the R file in an empty folder, and compare
    folder <- withr::local_tempdir()
    dir.create(file.path(folder, "project_1_validation", "plan"), recursive = TRUE)
    withr::with_dir(folder, sys.source(sub("csv$", "R", file), new.env()))
    made <- file.path(folder, "project_1_validation", "plan", basename(file))
    expect_identical(readLines(made), readLines(file))
  }
})

test_that("1a: every run has the same covariance, exactly the plan's", {
  study <- open_plan("1a_prior_sampling")$functions
  for (seed in 1:2) {
    x <- withr::with_seed(seed, study$predictors_with_exactly(60, 3, 0.4))$x
    expect_equal(unname(study$covariance_of(x)), study$correlation_matrix(3, 0.4))
  }
})
