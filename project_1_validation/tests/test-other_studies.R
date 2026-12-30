test_that("1a: the gap is the largest one between the distributions, next to chance's", {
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

test_that("1a: chance explains 1 percentage point at 26,569 draws, and less with more runs", {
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
  # the rule does not look at whether the draws are right
  wrong <- results
  wrong$draws <- lapply(results$draws, function(x) x / 2)
  expect_equal(study$chance_gap(wrong), now)
})

test_that("1a: drawing each prior in R, without Stan, gives the expected distributions", {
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

test_that("1a: the exact curve of a share is flat for a = k / 2, the joint prior", {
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

test_that("2a: evenly spread ranks are as expected, and stop at about 523 datasets", {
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

test_that("2a: the log likelihood is that of the data, and notices a posterior that is the prior", {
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

test_that("2b: every method is compared with OLS on the same datasets", {
  study <- study_of("2b_estimation")$functions
  results <- expand.grid(
    slope = c("x1", "x2"),
    dataset = 1:20,
    method = names(study$all_models),
    stringsAsFactors = FALSE
  )
  # half an interval's width; OLS's is 4 times as wide
  half <- 0.1 * results$dataset / 10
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
    prediction_error = dataset,
    divergent = 1,
    ols_estimate = 0.2,
    ols_lower = 0.2 - 4 * half,
    ols_upper = 0.2 + 4 * half,
    ols_prediction_error = 2 * dataset
  )
  table <- study$estimate_tables(results)$estimates
  of <- function(quantity) table$estimate[startsWith(table$quantity, quantity)]
  expect_equal(of("interval score"), rep(0.25, 6))
  expect_equal(of("interval width"), rep(0.25, 6))
  expect_equal(of("prediction error"), rep(0.5, 6))
  expect_equal(of("bias"), c(rep(0.5, 6), 0)) # OLS once, as the last
  expect_equal(of("coverage"), rep(1, 7))
  # not 0
  expect_true(all(table$mcse[startsWith(table$quantity, "coverage")] > 0))
  expect_equal(unique(table$divergent), c(20, NA)) # per fit, not per slope
  expect_equal(unique(table$datasets), 20)
  all <- study$mcse_of_score(results)
  expect_length(all, 6)
  # a method is measured without the others
  one <- results[results$method == "flat_r", ]
  flat_r <- match("flat_r", sort(unique(results$method)))
  expect_equal(study$mcse_of_score(one), all[flat_r])
})

test_that("2b: the MCSE of a ratio is the spread of ratios over many simulations", {
  study <- study_of("2b_estimation")$functions
  simulated <- function() {
    shared <- rexp(100)
    fits <- data.frame(
      method = "flat_r",
      score = 0.8 * shared + rexp(100) / 2,
      ols_score = shared + rexp(100) / 2
    )
    unlist(study$against_ols(fits, "score")[c("estimate", "mcse")])
  }
  many <- withr::with_seed(1, replicate(500, simulated()))
  expect_equal(
    mean(many["mcse", ]) / sd(many["estimate", ]),
    1,
    tolerance = 0.1
  )
})

test_that("2b: the interval score is the width, plus 40 times the miss", {
  study <- study_of("2b_estimation")$functions
  # contains the truth; just below it; far above it
  expect_equal(
    study$interval_score(c(0, -0.5, 1), c(1, 0.1, 2), 0.2),
    c(1, 0.6 + 4, 1 + 32)
  )
  # the 95% interval itself scores best: a narrower or a wider one is worse
  truth <- qnorm(ppoints(1e5))
  scores <- vapply(
    c(1.6, 1.96, 2.4),
    function(z) mean(study$interval_score(-z, z, truth)),
    1
  )
  expect_equal(which.min(scores), 2)
})

test_that("2b: a fit has least squares next to it, and its score is over all slopes", {
  opened <- study_of("2b_estimation")
  study <- opened$functions
  task <- which(vapply(
    opened$arguments,
    function(one) one$k == 10 && one$correlation > 0,
    NA
  ))[1]
  data <- withr::with_seed(1, data_of(opened, task))
  study$slopes_of <- function(model, slopes) {
    tibble::add_column(model, seed = 1, divergent = 0)
  }
  one <- analysis_of(opened, task, data, method = function(f, data, ...) {
    study$with_least_squares(f, data)
  }) # no fits
  results <- cbind(one$measured, one$other, method = "flat_r", dataset = 1)
  true_slopes <- c(0.2, 0.3, rep(0, 8)) # sparse
  expect_equal(dim(data$observed), c(50, 11))
  fit <- lm(y ~ ., data$observed)
  interval <- unname(confint(fit)[-1, ])
  expect_equal(results$slope, paste0("x", 1:10))
  expect_equal(results$truth, true_slopes)
  expect_equal(cbind(results$ols_lower, results$ols_upper), interval)
  expect_equal(
    results$ols_sd,
    unname(summary(fit)$coefficients[-1, "Std. Error"])
  )
  missed <- pmax(interval[, 1] - true_slopes, true_slopes - interval[, 2], 0)
  # the error in predicting new people, whose predictors correlate .7
  wrong_by <- coef(fit)[-1] - true_slopes
  error <- 0.3 * sum(wrong_by^2) + 0.7 * sum(wrong_by)^2
  expect_equal(results$ols_prediction_error, rep(error, 10))
  # the method is least squares here
  expect_equal(results$prediction_error, rep(error, 10))
  score <- study$per_fit(results)$ols_interval_score
  expect_equal(score, mean(interval[, 2] - interval[, 1] + 40 * missed))
})

test_that("JZS and Zellner-Siow give Bayes factors and estimates from one model", {
  bayes <- study_of("3b_nested_models")$functions
  estimates <- study_of("2b_estimation")$functions
  data <- withr::with_seed(1, data.frame(x1 = rnorm(60), x2 = rnorm(60)))
  data$y <- withr::with_seed(2, 0.4 * data$x1 + rnorm(60))
  against_none <- function(formula, k, scale) {
    r_squared <- summary(lm(formula, data))$r.squared
    BayesFactor::linearReg.R2stat(
      60,
      k,
      r_squared,
      rscale = scale,
      simple = FALSE
    )$bf
  }
  scales <- c(`JZS default` = sqrt(2) / 4, `Zellner-Siow` = 1)
  for (name in names(scales)) {
    method <- bayes$all_models[[name]]
    both <- method(y ~ x1 + x2, data)
    log_bf <- function(a, b) bayes$log_bayes_factor(a, b)$log_bf
    x1_only <- against_none(y ~ x1, 1, scales[[name]])
    expect_equal(log_bf(method(y ~ x1, data), method(y ~ 1, data)), x1_only)
    expect_equal(log_bf(method(y ~ 1, data), method(y ~ x1, data)), -x1_only)
    difference <- against_none(y ~ x1 + x2, 2, scales[[name]]) - x1_only
    expect_equal(log_bf(both, method(y ~ x1, data)), difference)

    slopes <- withr::with_seed(1, estimates$slopes_of(both, c("x1", "x2")))
    # near least squares, and a little closer to zero
    ratio <- slopes$estimate[1] / coef(lm(y ~ x1 + x2, data))[["x1"]]
    expect_gt(ratio, 0.6)
    expect_lt(ratio, 1)
  }
})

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

test_that("3a: the noise is that of the runs on one dataset", {
  study <- study_of("3a_noise")$functions
  # every dataset has the same noise, twice what is reported: known exactly
  results <- expand.grid(run = 1:5, dataset = 1:50)
  results$log_bf <- results$dataset + results$run
  results$error <- sd(1:5) / 2
  results$divergent <- 0
  noise <- study$noise(results)
  expect_equal(
    c(noise$datasets, noise$sd_of_log_bf, noise$times_reported),
    c(50, sd(1:5), 2)
  )
  expect_equal(study$mcse_of_spread(results), 0)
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

test_that("3a: calibration finds right Bayes factors, too high ones and too strong ones", {
  study <- study_of("3a_calibration")$functions
  # probabilities of 1/2 on average, and models that follow them
  right <- withr::with_seed(1, {
    log_bf <- rnorm(5000, sd = 2)
    data.frame(
      log_bf,
      without_x1 = runif(5000) < plogis(-log_bf),
      error = 0.01,
      divergent = 0
    )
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

test_that("every study reads, with the tasks of its design", {
  files <- Sys.glob(file.path(root, "project_1_validation", "studies", "*.R"))
  expect_length(files, 9)
  tasks <- lapply(sub("[.]R$", "", basename(files)), function(name) {
    study_of(name)$arguments
  })
  expect_length(unlist(tasks, recursive = FALSE), 248)
})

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
