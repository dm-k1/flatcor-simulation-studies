root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
open_plan <- function(name) {
  withr::with_dir(root, {
    file <- file.path("project_1_validation", "plan", paste0(name, ".csv"))
    list(study = load_study(file), plan = read_plan(file))
  })
}

test_that("every plan's data function gives data of the row's size", {
  for (name in c("1a_prior_sampling", "2a_posterior", "2b_estimation", "3a_bayes_factors")) {
    opened <- open_plan(name)
    for (i in seq_len(nrow(opened$plan))) {
      design <- design_of(opened$plan, i)
      data <- opened$study[[design$data]](design, 1)
      expect_equal(dim(data$x), c(design$n, design$k))
      expect_length(data$y, design$n)
      expect_identical(opened$study[[design$data]](design, 1), data)
    }
  }
})

test_that("1a: the gap is the largest one between the distributions, next to chance's", {
  study <- open_plan("1a_prior_sampling")$study
  x <- withr::with_seed(1, matrix(runif(40000), ncol = 40))
  check <- tibble::tibble(distribution = "beta")
  expected <- study$expected_of(list(distribution = "beta", beta_a = 1))
  fair <- study$compare(x, expected, check)$gaps
  expect_lt(fair$gap, fair$chance_gap)
  shifted <- study$compare(x * 0.97, expected, check)$gaps
  expect_equal(shifted$gap, 0.03, tolerance = 0.2)
  expect_gt(shifted$gap, shifted$chance_gap)
})

test_that("1a: chance explains 1 percentage point at 26,569 draws, and less with more runs", {
  study <- open_plan("1a_prior_sampling")$study
  expect_equal(study$gap_by_chance(26569, "beta"), 0.01)
  expect_equal(study$gap_by_chance(26569, "uniform"), 0.01)
  expect_gt(study$gap_by_chance(26569, "recipe"), 0.01)
  expect_equal(study$gap_by_chance(30636, "recipe"), 0.01, tolerance = 1e-4)

  run <- function(seed) withr::with_seed(seed, matrix(runif(4000), 1000))
  rows <- tibble::tibble(variable = "R-squared", distribution = "beta", draws = lapply(1:4, run))
  expect_equal(unname(study$chance_gap(rows)), 1.63 / sqrt(16000), tolerance = 0.05)
  # the rule does not look at whether the draws are right
  wrong <- rows
  wrong$draws <- lapply(rows$draws, function(x) x / 2)
  expect_equal(study$chance_gap(wrong), study$chance_gap(rows))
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

  # the recipe is a second route to the same distribution, so it checks the plan's `beta_a`
  known <- r_squared[r_squared$distribution == "beta" & r_squared$k > 1, ]
  for (i in seq_len(nrow(known))) {
    p <- opened$study$expected_of(known[i, ])$cdf(opened$study$recipe_of(known[i, ]))
    expect_lt(abs(mean(p) - 0.5), 0.004)
    expect_lt(abs(sd(p) - sqrt(1 / 12)), 0.004)
  }
})

test_that("2a: uniform ranks give the expected mean and SD", {
  study <- open_plan("2a_posterior")$study
  ranks <- study$rank_summaries(rep(0:99, 2), 99)
  expect_equal(ranks$estimate[1:2], ranks$expected[1:2], tolerance = 0.01)
  expect_equal(ranks$estimate[3], 0)
})

test_that("2b: each measure has its own target", {
  study <- open_plan("2b_estimation")$study
  rows <- expand.grid(dataset = 1:20, method = study$methods, stringsAsFactors = FALSE)
  rows <- cbind(
    rows, k = 2, n = 50, correlation = 0, others = "sparse", slope_x1 = 0.2,
    precision_target_bias = 1, precision_target_coverage = 2, precision_target_prediction = 3
  )
  rows$estimate <- 0.2 + rows$dataset / 100
  rows$lower <- 0
  rows$upper <- 0.35 # covers 0.2 always
  rows$prediction_error <- ifelse(rows$method == "OLS", 2, 1) * rows$dataset
  now <- study$mcse_of_estimates(rows)
  expect_equal(as.vector(table(now$target)), c(7, 7, 6))
  expect_true(all(now$precision[now$target == 2] > 0)) # full coverage has an MCSE too
  table <- study$summarise_study(transform(rows, divergent = 0))$estimates
  # a dataset that one method could not fit is left out of the comparison
  fewer <- rows[!(rows$method == "OLS" & rows$dataset == 3), ]
  ratios <- study$mcse_of_estimates(transform(fewer, prediction_error = prediction_error + dataset))
  expect_true(all(is.finite(ratios$precision)))
  expect_equal(table$estimate[table$quantity == "prediction error / OLS"], rep(0.5, 6))
})

test_that("3a: half the datasets of part A lack x1, and the spread is that of the runs", {
  study <- open_plan("3a_bayes_factors")$study
  design <- list(method = "flat_r", k = 3, n = 50)
  without <- lapply(1:4, function(i) study$half_without_x1(design, i))
  odd <- c(TRUE, FALSE, TRUE, FALSE)
  expect_equal(vapply(without, `[[`, NA, "without_x1"), odd)
  expect_equal(vapply(without, function(data) data$slopes[[1]] == 0, NA), odd)

  rows <- expand.grid(run = 1:5, dataset = 1:50, method = "flat_r", k = 3, n = 50, runs = 5)
  rows$log_bf <- rows$dataset + rows$run
  rows$error <- sd(1:5) / 2
  expect_equal(study$spread_of_runs(rows)$estimate, 2)
  expect_equal(study$mcse_of_spread(rows), 2 / sqrt(2 * 50 * 4))
  expect_equal(study$bridge_shortfall(rows), 2)
})

test_that("every plan has the same first columns, and every study the same parts", {
  files <- withr::with_dir(root, normalizePath(Sys.glob("project_1_validation/plan/*.csv")))
  expect_length(files, 6)
  for (file in files) {
    expect_identical(names(read_plan(file))[1:4], c("data", "method", "k", "n"))
    code <- readLines(sub("csv$", "R", sub("/plan/", "/studies/", file, fixed = TRUE)))
    parts <- gsub("^## ---- | -+$", "", grep("^## ----", code, value = TRUE))
    expect_identical(parts, c("The data", "One dataset", "How precise", "The results tables"))
  }
})
