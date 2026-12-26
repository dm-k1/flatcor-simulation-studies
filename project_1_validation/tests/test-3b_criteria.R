nested <- open_plan("3b_nested_models")
study <- nested$functions
plan <- nested$plan
methods <- names(study$all_models)

test_that("3b.1, 3b.2: the data have exactly the R-squared of the plan", {
  opened <- open_plan("3b_fixed_r_squared")
  with_made_up_bayes_factors(opened$functions, 0)
  expect_length(opened$arguments, 4 * nrow(opened$plan)) # each with every prior
  for (task in names(opened$arguments)) {
    arguments <- opened$arguments[[task]]
    data <- data_of(opened, task)
    expect_equal(dim(data), c(arguments$n, arguments$k + 1))
    fit <- suppressWarnings(summary(lm(y ~ ., data)))
    expect_equal(fit$r.squared, arguments$r_squared)
    one <- analysis_of(opened, task, data, method = no_model)
    expect_equal(nrow(one$measured), 1)
  }
})

test_that("every slope is measured over several n, and only n differs, or n and k", {
  groups <- split(plan, plan$measured_together)
  expect_length(groups, 12)
  for (group in groups) {
    expect_gt(nrow(group), 2)
    expect_false(anyDuplicated(group$arg_n) > 0)
    grows <- group$label_criterion[1] %in% c("3b.8", "3b.9")
    same <- setdiff(names(group), c("arg_n", "task", if (grows) "arg_tested"))
    expect_true(all(vapply(group[same], function(x) length(unique(x)) == 1, NA)))
  }
})

test_that("the two models are nested, and the evidence is for the true one", {
  opened <- open_plan("3b_nested_models") # its functions change here
  with_made_up_bayes_factors(opened$functions, 2)
  for (i in which(!duplicated(plan$measured_together))) {
    row <- plan[i, ]
    slopes <- as.list(row[c("arg_x1", "arg_x2", "arg_x3")])
    names(slopes) <- c("x1", "x2", "x3")
    slopes <- Filter(Negate(is.na), slopes)
    data <- do.call(
      study$nested_models,
      c(list(n = row$arg_n, tested = row$arg_tested, tested_slope = row$arg_tested_slope), slopes)
    )
    predictors <- paste0("x", seq_len(length(slopes) + row$arg_tested))
    expect_identical(names(data$observed), c("y", predictors))
    expect_equal(nrow(data$observed), row$arg_n)
    expect_identical(all.vars(data$without_tested)[-1], head(predictors, length(slopes)))
    expect_identical(all.vars(data$with_tested)[-1], predictors)
    one <- opened$functions$evidence_for_true_model(data, no_model, row$arg_tested_slope)
    expect_equal(one$measured$log_bf_true, if (row$arg_tested_slope == 0) 2 else -2)
  }
})

test_that("the slopes in the data are those of the plan", {
  data <- withr::with_seed(
    1,
    study$nested_models(1e5, x1 = 0.2, x2 = 0, tested = 1, tested_slope = 0.15)
  )
  expect_equal(unname(coef(lm(y ~ ., data$observed))), c(0, 0.2, 0, 0.15), tolerance = 0.05)
})

## Log Bayes factors that grow with log n, with this slope, for each of these methods
group_rows <- function(criterion, slope, methods = "flat_r") {
  group <- plan[plan$label_criterion == criterion, ]
  group <- group[group$measured_together == group$measured_together[1], ]
  names(group) <- sub("^(arg|label)_", "", names(group))
  results <- group[rep(seq_len(nrow(group)), each = 50), ]
  results$log_bf_true <- slope * log(results$n) + rep(qnorm(ppoints(50)), nrow(group))
  dplyr::bind_rows(lapply(methods, function(method) cbind(method, results)))
}

test_that("a target is a tenth of the rate, or of the slope when only its sign matters", {
  target <- function(...) study$mcse_of_slope(group_rows(...), 0.051)$target
  expect_equal(target("3b.6", 2), 0.1 * 2)
  expect_equal(target("3b.6", -2), 0.1 * 2)
  expect_equal(target("3b.6", 0.1), 0.051)
  expect_equal(target("3b.3", 2), 0.051 / 2) # the rate is 1/2, whatever the slope
  # every method has its own rate
  expect_equal(target("3b.5", 2, c("flat_r", "flat_r_squared")), 0.051 * c(1 / 2, 1))
  # what is needed is the number per n, not that of all n together
  now <- study$mcse_of_slope(group_rows("3b.3", 2), 0.051)
  expect_equal(now$needed, SimScheduler::datasets_needed(now$precision, now$target, 50))
})

test_that("the slope and its MCSE are the same every time", {
  results <- group_rows("3b.8", 0.7)
  slope <- study$slope_of_medians(results)
  expect_equal(slope$estimate, 0.7)
  expect_gt(slope$mcse, 0)
  expect_identical(study$slope_of_medians(results), slope)
})

test_that("the results table has every slope, next to the rate that is expected", {
  results <- merge(plan, data.frame(method = methods))
  names(results) <- sub("^(arg|label)_", "", names(results))
  results <- results[rep(seq_len(nrow(results)), each = 3), ]
  results$log_bf_true <- 0.5 * log(results$n) + c(-1, 0, 1)
  results$divergent <- 0
  slopes <- study$summarise_study(results)$slopes
  expect_equal(nrow(slopes), 12 * length(methods))
  expect_equal(slopes$estimate, rep(0.5, nrow(slopes)))
  expected <- function(together, method) {
    slopes$expected[slopes$measured_together == together & slopes$method == method]
  }
  expect_equal(expected("3b.4 tests 3", "flat_r"), 1.5)
  expect_equal(expected("3b.5 tests 3", "flat_r"), 0.5)
  expect_equal(expected("3b.5 tests 3", "flat_r_squared"), 1)
  for (method in setdiff(methods, c("flat_r", "flat_r_squared"))) {
    expect_equal(expected("3b.5 tests 3", method), 1.5)
  }
  expect_true(all(is.na(slopes$expected[slopes$criterion %in% c("3b.6", "3b.8", "3b.9")])))
})

test_that("3b.7: the prior settles down as n grows, for every prior", {
  opened <- open_plan("3b_prior_as_n_grows")
  largest <- names(which(vapply(opened$arguments, function(one) one$n == 100000, NA)))
  expect_length(largest, 4)
  withr::local_seed(3)
  for (task in largest) {
    one <- analysis_of(opened, task, data_of(opened, task))
    expect_lt(one$measured$gap, 1.2 * one$other$chance_gap) # 1 in 100 is just above it
  }
})
