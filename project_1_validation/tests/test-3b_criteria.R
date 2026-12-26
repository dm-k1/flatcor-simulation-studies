root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
read <- function(study) withr::with_dir(root, SimScheduler::read_study(study))
nested <- read("3b_nested_models")
study <- nested$functions
plan <- nested$plan
methods <- study$priors_and_defaults

test_that("3b.1, 3b.2: the data have exactly the R-squared of the plan", {
  opened <- read("3b_fixed_r_squared")
  opened$functions$log_bayes_factor <- function(model_a, model_b, data, method) {
    tibble::tibble(seed = 1, log_bf = 0, error = 0, divergent = 0)
  } # no fits
  for (arguments in opened$arguments) {
    one <- do.call(opened$functions$fixed_r_squared, arguments)
    expect_equal(nrow(one$measured), 1)
    expect_equal(dim(one$data), c(arguments$n, arguments$k + 1))
    fit <- suppressWarnings(summary(lm(y ~ ., one$data)))
    expect_equal(fit$r.squared, arguments$r_squared)
  }
  expect_length(opened$arguments, 4 * nrow(opened$plan)) # each with every prior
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
  asked <- list()
  answer <- function(model_a, model_b, data, method) {
    asked <<- list(a = all.vars(model_a)[-1], b = all.vars(model_b)[-1])
    tibble::tibble(seed = 1, log_bf = 2, error = 0, divergent = 0)
  }
  original <- study$log_bayes_factor
  withr::defer(study$log_bayes_factor <- original)
  study$log_bayes_factor <- answer
  first <- plan$task[!duplicated(plan$measured_together)]
  for (arguments in nested$arguments[paste0(first, "/flat_r")]) {
    one <- do.call(study$nested_models, arguments)
    in_both <- sum(names(arguments) %in% c("x1", "x2", "x3"))
    predictors <- paste0("x", seq_len(in_both + arguments$tested))
    expect_identical(names(one$data), c("y", predictors))
    expect_equal(nrow(one$data), arguments$n)
    expect_identical(asked$a, head(predictors, in_both))
    expect_identical(asked$b, predictors)
    expect_equal(one$measured$log_bf_true, if (arguments$tested_slope == 0) 2 else -2)
  }
})

test_that("the slopes in the data are those of the plan", {
  study_fits <- study$log_bayes_factor
  withr::defer(study$log_bayes_factor <- study_fits)
  study$log_bayes_factor <- function(model_a, model_b, data, method) {
    tibble::tibble(seed = 1, log_bf = 0, error = 0, divergent = 0)
  }
  ones <- lapply(methods, function(method) {
    withr::with_seed(
      1,
      study$nested_models(1e5, x1 = 0.2, x2 = 0, tested = 1, tested_slope = 0.15, method = method)
    )
  })
  one <- ones[[1]]
  for (other in ones) {
    expect_identical(other$data, one$data) # every method gets the same data
  }
  expect_equal(unname(coef(lm(y ~ ., one$data))), c(0, 0.2, 0, 0.15), tolerance = 0.05)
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
  target <- function(...) study$mcse_of_slope(group_rows(...))$target
  expect_equal(target("3b.6", 2), 0.1 * 2)
  expect_equal(target("3b.6", -2), 0.1 * 2)
  expect_equal(target("3b.6", 0.1), 0.051)
  expect_equal(target("3b.3", 2), 0.051 / 2) # the rate is 1/2, whatever the slope
  # every method has its own rate
  expect_equal(target("3b.5", 2, c("flat_r", "flat_r_squared")), 0.051 * c(1 / 2, 1))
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
  opened <- read("3b_prior_as_n_grows")
  one <- withr::with_seed(3, do.call(opened$functions$prior_against_limit, opened$arguments[[3]]))
  expect_equal(opened$arguments[[3]]$n, 100000)
  expect_length(one$measured$gap, 4)
  expect_true(all(one$measured$gap < 1.2 * one$other$chance_gap)) # 1 in 100 is just above it
})
