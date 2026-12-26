root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
open_plan <- function(name) withr::with_dir(root, SimScheduler::read_study(name))

test_that("every plan's data function gives data of the row's size", {
  for (name in c("1a_prior_sampling", "2a_posterior", "2b_estimation", "3a_bayes_factors")) {
    opened <- open_plan(name)
    for (i in seq_len(nrow(opened$plan))) {
      condition <- opened$conditions[[i]]
      data <- opened$functions[[condition$generate]](condition, 1)
      expect_equal(dim(data$x), c(condition$n, condition$k))
      expect_length(data$y, condition$n)
      expect_identical(opened$functions[[condition$generate]](condition, 1), data)
    }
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
  results <- tibble::tibble(variable = "R-squared", distribution = "beta", draws = lapply(1:4, run))
  expect_equal(unname(study$chance_gap(results)), 1.63 / sqrt(16000), tolerance = 0.1)
  # the rule does not look at whether the draws are right
  wrong <- results
  wrong$draws <- lapply(results$draws, function(x) x / 2)
  expect_equal(study$chance_gap(wrong), study$chance_gap(results))
})

test_that("1a: every prior has the same checks, with the right expected distribution", {
  opened <- open_plan("1a_prior_sampling")
  plan <- opened$plan
  settings <- unique(plan[c("k", "correlation")])
  expect_equal(paste(settings$k, settings$correlation), c("1 0", "3 0", "3 0.4", "8 0", "8 0.4"))
  r_squared <- plan[plan$quantity == "R_squared", ]
  expect_true(all(table(r_squared$method, paste(r_squared$k, r_squared$correlation)) == 1))
  partial <- unique(plan[plan$quantity != "R_squared", c("method", "k", "correlation")])
  expect_equal(nrow(partial), 16)

  # drawing each prior in R, without Stan, gives the plan's `distribution` and `beta_a`
  known <- plan[plan$distribution != "recipe" & plan$k > 1, ]
  for (i in seq_len(nrow(known))) {
    check <- known[i, ]
    covariance <- opened$functions$covariance_of(opened$functions$prior_only(check, 1)$x)
    slopes <- withr::with_seed(i, {
      draw_coefficients_from_prior(1e5, covariance, prior = check$method)
    })
    x <- if (check$quantity == "R_squared") {
      attr(slopes, "R_squared")
    } else {
      opened$functions$partial_correlations(slopes, covariance)[, 2]
    }
    # chance stays below this in 99.9% of cases
    expect_lt(opened$functions$largest_gap(as.vector(x), check), 1.95 / sqrt(1e5))
  }
})

test_that("1a: the results table has every check, with right draws below chance's gap", {
  opened <- open_plan("1a_prior_sampling")
  study <- opened$functions
  checks <- opened$plan[!duplicated(opened$plan[c("quantity", "distribution")]), ]
  results <- dplyr::bind_rows(lapply(seq_len(nrow(checks)), function(i) {
    check <- checks[i, ]
    covariance <- study$covariance_of(study$prior_only(check, 1)$x)
    slopes <- withr::with_seed(i, draw_coefficients_from_prior(20000, covariance, check$method))
    x <- if (check$quantity == "R_squared") {
      cbind(R_squared = as.vector(attr(slopes, "R_squared")))
    } else {
      study$partial_correlations(slopes, covariance)
    }
    runs <- lapply(1:2, function(run) matrix(x[seq_len(10000) + 10000 * (run - 1), 1], ncol = 4))
    tibble::tibble(check, variable = colnames(x)[1], divergent = 1, draws = runs)
  }))
  gaps <- study$summarise_study(results)$gaps
  expect_equal(nrow(gaps), 4)
  expect_equal(gaps$runs, rep(2, 4))
  expect_equal(gaps$divergent, rep(2, 4))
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
      rank,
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

  results <- data.frame(rank = rep(0:99, 5), variable = "sigma")
  now <- study$mcse_of_rank(results)[["sigma"]]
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
    others = "sparse",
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
  expect_length(study$mcse_of_score(results), 6)
  # a dataset that one method could not fit is left out of the comparison
  fewer <- results[!(results$method == "OLS" & results$dataset == 3), ]
  expect_equal(study$against_ols(study$per_fit(fewer), "width")$estimate, rep(0.25, 6))
})

test_that("2b: the MCSE of a ratio is the spread of ratios over many simulations", {
  study <- open_plan("2b_estimation")$functions
  simulated <- function() {
    shared <- rexp(100)
    fits <- expand.grid(dataset = 1:100, method = study$methods, stringsAsFactors = FALSE)
    fits$score <- shared[fits$dataset] * ifelse(fits$method == "OLS", 1, 0.8) + rexp(nrow(fits)) / 2
    unlist(study$against_ols(fits, "score")[1, c("estimate", "mcse")])
  }
  many <- withr::with_seed(1, replicate(500, simulated()))
  expect_equal(mean(many["mcse", ]), sd(many["estimate", ]), tolerance = 0.1)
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
  condition <- opened$conditions[[which(opened$plan$method == "OLS" & opened$plan$k == 10)[1]]]
  data <- opened$functions$known_slopes(condition, 1)
  results <- opened$functions$analyse(condition, data, 1)
  fit <- lm(data$y ~ data$x)
  interval <- unname(confint(fit)[-1, ])
  expect_equal(results$slope, paste0("x", 1:10))
  expect_equal(results$truth, data$slopes)
  expect_equal(cbind(results$lower, results$upper), interval)
  expect_equal(results$sd, unname(summary(fit)$coefficients[-1, "Std. Error"]))
  missed <- pmax(interval[, 1] - data$slopes, data$slopes - interval[, 2], 0)
  score <- opened$functions$per_fit(cbind(results, method = "OLS", dataset = 1))$interval_score
  expect_equal(score, mean(interval[, 2] - interval[, 1] + 40 * missed))
})

test_that("3a: half the datasets of part A lack x1, and the spread is that of the runs", {
  study <- open_plan("3a_bayes_factors")$functions
  condition <- list(generate = "half_without_x1", method = "flat_r", k = 3, n = 50)
  without <- lapply(1:4, function(i) study$half_without_x1(condition, i))
  odd <- c(TRUE, FALSE, TRUE, FALSE)
  expect_equal(vapply(without, `[[`, NA, "without_x1"), odd)
  expect_equal(vapply(without, function(data) data$slopes[[1]] == 0, NA), odd)

  # every dataset has the same noise, twice what is reported: known exactly
  results <- expand.grid(run = 1:5, dataset = 1:50)
  results$log_bf <- results$dataset + results$run
  results$error <- sd(1:5) / 2
  results$divergent <- 0
  noise <- study$noise(results)
  expect_equal(c(noise$datasets, noise$sd_of_log_bf, noise$times_reported), c(50, sd(1:5), 2))
  expect_equal(study$mcse_of_spread(results), 0)
  # noise that differs between datasets: the MCSE is the spread over many simulations
  many <- withr::with_seed(
    1,
    replicate(1000, {
      sizes <- rep(sample(c(1, 2), 100, replace = TRUE), each = 5)
      results <- data.frame(dataset = rep(1:100, each = 5), log_bf = rnorm(500, sd = sizes))
      c(sqrt(mean(tapply(results$log_bf, results$dataset, var))), study$mcse_of_spread(results))
    })
  )
  expect_equal(mean(many[2, ]), sd(many[1, ]) / mean(many[1, ]), tolerance = 0.1)
})

test_that("3a: calibration finds right Bayes factors, too high ones and too strong ones", {
  study <- open_plan("3a_bayes_factors")$functions
  # probabilities of 1/2 on average, and models that follow them
  right <- withr::with_seed(1, {
    log_bf <- rnorm(5000, sd = 2)
    data.frame(log_bf, without_x1 = runif(5000) < plogis(-log_bf), error = 0.01, divergent = 0)
  })
  off <- function(results) {
    table <- study$calibration(results)
    (table$estimate - table$expected) / table$mcse
  }
  expect_lt(max(abs(off(right))), 3)
  expect_lt(off(transform(right, log_bf = log_bf + log(1.5)))[1], -5)
  expect_lt(off(transform(right, log_bf = 1.5 * log_bf))[2], -5)
  expect_gt(off(transform(right, log_bf = log_bf / 1.5))[2], 5)
})

test_that("every plan has the same first columns, and every study the same parts", {
  files <- withr::with_dir(root, normalizePath(Sys.glob("project_1_validation/plan/*.csv")))
  expect_length(files, 6)
  for (file in files) {
    expect_identical(names(read.csv(file))[1:4], c("generate", "method", "k", "n"))
    code <- readLines(sub("csv$", "R", sub("/plan/", "/studies/", file, fixed = TRUE)))
    parts <- gsub("^## ---- | -+$", "", grep("^## ----", code, value = TRUE))
    expect_identical(parts, c("The data", "One dataset", "How precise", "The results tables"))
  }
})

test_that("a seed depends on the master seed, its use, the condition and the dataset", {
  study <- open_plan("1b_invariance")$functions
  condition <- list(method = "flat_r", n = 60, blank = NA)
  seed <- study$seed_of("fit", condition, 1)
  expect_identical(study$seed_of("fit", condition[1:2], 1), seed) # blanks do not count
  others <- c(
    study$seed_of("data", condition, 1),
    study$seed_of("fit", condition, 2),
    study$seed_of("fit", list(method = "flat_r", n = 61), 1),
    study$seed_of("fit", study$without(condition, "method"), 1)
  )
  expect_length(unique(c(seed, others)), 5)
  study$master_seed <- 1L
  expect_false(study$seed_of("fit", condition, 1) == seed)
})

test_that("every method gets the same data, and only priors' own effects differ", {
  for (name in c("1b_invariance", "2b_estimation", "3b_default_criteria", "2a_posterior")) {
    opened <- open_plan(name)
    plan <- opened$plan
    conditions <- opened$conditions
    same <- vapply(conditions, function(d) deparse1(opened$functions$without(d, "method")), "")
    for (i in which(duplicated(same))) {
      data <- function(i) opened$functions[[plan$generate[i]]](conditions[[i]], 2)
      shared <- if (name == "2a_posterior") c("x", "noise_sd") else TRUE
      expect_identical(data(i)[shared], data(match(same[i], same))[shared])
    }
  }
  # another R-squared, the same predictors
  study <- open_plan("3b_default_criteria")$functions
  condition <- list(
    generate = "set_r_squared",
    method = "flat_r",
    k = 3,
    n = 20,
    k_small = 0,
    item = "3b.2"
  )
  x <- function(r_squared) study$set_r_squared(c(condition, r_squared = r_squared), 1)$x
  expect_identical(x(0.9), x(0.99))
})
