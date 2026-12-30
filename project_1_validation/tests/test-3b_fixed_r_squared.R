test_that("3b.1, 3b.2: the data have exactly the R-squared of the design", {
  opened <- study_of("3b_fixed_r_squared")
  for (task in names(opened$arguments)) {
    arguments <- opened$arguments[[task]]
    data <- data_of(opened, task)
    expect_equal(
      range(data$r_squared),
      c(arguments$from_r_squared, arguments$to_r_squared)
    )
    r_squared <- vapply(
      data$observed,
      function(observed) {
        suppressWarnings(summary(lm(y ~ ., observed)))$r.squared
      },
      numeric(1)
    )
    expect_equal(r_squared, data$r_squared)
    # the same people and predictors at every step
    predictors <- lapply(data$observed, function(observed) observed[-1])
    expect_length(unique(predictors), 1)
    expect_equal(dim(predictors[[1]]), c(arguments$n, arguments$k))
  }
  # 3b.2 goes up in the steps .9, .99, .999 and .9999
  expect_equal(1 - data$r_squared, 10^-(1:4))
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

test_that("3b.1: the table has the mean over the datasets, with its MCSE", {
  study <- study_of("3b_fixed_r_squared")$functions
  results <- data.frame(
    criterion = c("3b.1", "3b.1", "3b.1", "3b.1", "3b.2"),
    method = "flat_r",
    k = 2,
    n = 3,
    r_squared = 1,
    dataset = 1:5,
    log_bf = c(-1, 0, 2, 5, 100),
    divergent = c(1, 0, 0, 2, 50)
  )
  table <- study$evidence_tables(results)$predictive_matching
  expect_equal(c(table$datasets, table$divergent), c(4, 3))
  expect_equal(c(table$lowest, table$estimate, table$highest), c(-1, 1.5, 5))
  expect_equal(table$mcse, sqrt(7) / 2) # the variance is 7
  expect_equal(table$distance_in_mcse, 1.5 / (sqrt(7) / 2))
})

test_that("3b.2: the table says in how many datasets the evidence rose", {
  functions <- study_of("3b_fixed_r_squared")$functions
  results <- expand.grid(r_squared = c(0.999, 0.9, 0.99), dataset = 1:4)
  results$log_bf <- 10 * results$r_squared
  # in one dataset it goes down at the last step
  results$log_bf[results$dataset == 2 & results$r_squared == 0.999] <- 0
  results <- cbind(
    results,
    criterion = "3b.2",
    method = "flat_r",
    k = 3,
    n = 20,
    divergent = 0
  )
  results <- rbind(results, transform(results[1, ], criterion = "3b.1"))
  table <- functions$evidence_tables(results)$information_consistency
  expect_equal(table$r_squared, c(0.9, 0.99, 0.999))
  expect_equal(table$share_that_rose, c(NA, 1, 0.75))
  expect_equal(table$lowest, c(9, 9.9, 0))
})

test_that("3b.2: the rate is a dataset's slope against -log(1 - R-squared)", {
  functions <- study_of("3b_fixed_r_squared")$functions
  results <- expand.grid(r_squared = c(0.9, 0.99, 0.999), dataset = 1:3)
  results$log_bf <- results$dataset +
    (5 + results$dataset) * -log(1 - results$r_squared)
  results <- merge(
    results,
    data.frame(method = c("flat_r", "independent_partial_r"))
  )
  results <- cbind(results, criterion = "3b.2", k = 3, n = 20, divergent = 0)
  results <- rbind(results, transform(results[1, ], criterion = "3b.1"))
  table <- functions$evidence_tables(results)$information_rate
  expect_equal(table$datasets, c(3, 3))
  expect_equal(table$estimate, c(7, 7))
  expect_equal(table$lowest, c(6, 6))
  expect_equal(table$highest, c(8, 8))
  expect_equal(table$expected, c(7, NA)) # flat_r, independent_partial_r
})
