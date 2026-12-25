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

test_that("1a: more runs of a row make its percentiles more precise", {
  study <- open_plan("1a_prior_sampling")$study
  run <- function(seed) withr::with_seed(seed, matrix(runif(1000), 250))
  rows <- tibble::tibble(variable = "R-squared", draws = lapply(1:4, run))
  expect_length(study$mcse_of_percentiles(rows), 5)
  ratio <- max(study$mcse_of_percentiles(rows)) / max(study$mcse_of_percentiles(rows[1, ]))
  expect_equal(ratio, 1 / 2, tolerance = 0.2)
})

test_that("1a: every prior has the same checks, with the right expected distribution", {
  opened <- open_plan("1a_prior_sampling")
  plan <- opened$plan
  settings <- unique(plan[c("k", "correlation")])
  expect_equal(paste(settings$k, settings$correlation), c("1 0", "3 0", "3 0.4", "8 0", "8 0.4"))
  r_squared <- plan[plan$quantity == "R_squared", ]
  expect_true(all(table(r_squared$prior, paste(r_squared$k, r_squared$correlation)) == 1))
  partial <- unique(plan[plan$quantity != "R_squared", c("prior", "k", "correlation")])
  expect_equal(nrow(partial), 16)

  # the recipe is a second route to the same distribution, so it checks the plan's `a`
  known <- r_squared[r_squared$expected == "beta" & r_squared$k > 1, ]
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
    rows, k = 2, n = 50, rho = 0, others = "sparse", slope_x1 = 0.2,
    target_bias = 1, target_coverage = 2, target_prediction = 3
  )
  rows$estimate <- 0.2 + rows$dataset / 100
  rows$lower <- 0
  rows$upper <- 0.35 # covers 0.2 always
  rows$prediction_error <- ifelse(rows$method == "OLS", 2, 1) * rows$dataset
  now <- study$mcse(rows)
  expect_equal(as.vector(table(now$target)), c(7, 7, 6))
  expect_true(all(now$mcse[now$target == 2] > 0)) # full coverage has an MCSE too
  table <- study$summarise_study(transform(rows, divergent = 0))$estimates
  # a dataset that one method could not fit is left out of the comparison
  fewer <- rows[!(rows$method == "OLS" & rows$dataset == 3), ]
  ratios <- study$mcse(transform(fewer, prediction_error = prediction_error + dataset))
  expect_true(all(is.finite(ratios$mcse)))
  expect_equal(table$estimate[table$quantity == "prediction error / OLS"], rep(0.5, 6))
})

test_that("3a: half the datasets of part A lack x1, and the spread is that of the runs", {
  study <- open_plan("3a_bayes_factors")$study
  design <- list(prior = "flat_r", k = 3, n = 50)
  without <- lapply(1:4, function(i) study$half_without_x1(design, i))
  odd <- c(TRUE, FALSE, TRUE, FALSE)
  expect_equal(vapply(without, `[[`, NA, "without_x1"), odd)
  expect_equal(vapply(without, function(data) data$slopes[[1]] == 0, NA), odd)

  rows <- expand.grid(run = 1:5, dataset = 1:50, prior = "flat_r", k = 3, n = 50, runs = 5)
  rows$log_bf <- rows$dataset + rows$run
  rows$error <- sd(1:5) / 2
  expect_equal(study$spread_of_runs(rows)$estimate, 2)
  expect_equal(study$mcse_of_spread(rows), 2 / sqrt(2 * 50 * 4))
  expect_equal(study$bridge_shortfall(rows), 2)
})
