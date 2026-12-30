test_that("2b: least squares is next to a fit; its score is over all slopes", {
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

test_that("2b: the MCSE of a ratio is its spread over many simulations", {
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

test_that("2b: a fit with Stan is summarised with its own seed", {
  study <- study_of("2b_estimation")$functions
  study$divergent_transitions <- function(fit) 2
  # even draws, so the quantiles are known
  draws <- posterior::as_draws_matrix(cbind(
    b_Intercept = 9,
    b_x1 = 0:1000,
    b_x2 = -(0:1000)
  ))
  model <- structure(draws, class = c(class(draws), "brmsfit"), seed = 7)
  slopes <- study$slopes_of(model, c("x1", "x2"))
  expect_equal(slopes$estimate, c(500, -500))
  expect_equal(slopes$sd, rep(sd(0:1000), 2))
  expect_equal(slopes$lower, c(25, -975))
  expect_equal(slopes$upper, c(975, -25))
  expect_equal(unique(slopes$seed), 7)
  expect_equal(unique(slopes$divergent), 2)
})

test_that("2b: an interval on either side of the truth does not cover it", {
  study <- study_of("2b_estimation")$functions
  covered <- study$coverage(data.frame(
    method = "flat_r",
    truth = 0.2,
    lower = c(0.1, 0.2, 0.3, -0.2, 0),
    upper = c(0.4, 0.5, 0.6, 0.1, 0.3)
  ))
  expect_equal(covered$estimate, 3 / 5) # above and below: not
})
