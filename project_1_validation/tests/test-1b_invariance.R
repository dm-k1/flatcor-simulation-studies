root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
study <- withr::with_dir(root, SimScheduler::read_study("1b_invariance"))$functions

test_that("rescaling and recoding keep the model space: the fit stays as good", {
  x <- withr::with_seed(1, matrix(rnorm(180), 60))
  original <- list(x = x, y = drop(x %*% c(0.3, 0.2, 0)) + withr::with_seed(2, rnorm(60)))
  data <- list(rescaled = study$rescaled(original), recoded = study$recoded(original))
  r_squared <- function(data) summary(lm(data$y ~ data$x))$r.squared
  expect_equal(r_squared(data$rescaled), r_squared(original))
  expect_equal(r_squared(data$recoded), r_squared(original))
})

test_that("the changes are per dataset, and their size shows when their mean is 0", {
  results <- expand.grid(
    dataset = 1:3,
    version = c("original", "rescaled", "recoded"),
    bayes_factor = c("all predictors", "x1"),
    stringsAsFactors = FALSE
  )
  results <- results[!(results$bayes_factor == "x1" & results$version == "recoded"), ]
  results$method <- "flat_r"
  # rescaled: 0.2 less, the same and 0.2 more than the original; recoded: 0.1 more
  change <- ifelse(results$version == "rescaled", (results$dataset - 2) / 5, 0.1)
  results$log_bf <- results$dataset + ifelse(results$version == "original", 0, change)
  changes <- study$summarise_study(results)$changes
  expect_equal(
    paste(changes$bayes_factor, changes$version),
    c(
      "all predictors recoded",
      "all predictors rescaled",
      "x1 rescaled"
    )
  )
  expect_equal(changes$estimate, c(0.1, 0, 0))
  expect_equal(changes$sd_of_change, c(0, 0.2, 0.2))
  expect_equal(changes$largest_change, c(0.1, 0.2, 0.2))
})

test_that("every prior has to be precise, for each of its three changes", {
  results <- expand.grid(
    dataset = 1:20,
    version = c("original", "rescaled", "recoded"),
    bayes_factor = c("all predictors", "x1"),
    method = study$flatcor_priors,
    stringsAsFactors = FALSE
  )
  results <- results[!(results$bayes_factor == "x1" & results$version == "recoded"), ]
  results$log_bf <- withr::with_seed(1, rnorm(nrow(results)))
  expect_length(study$mcse_of_sd(results), 12)
  expect_equal(nrow(study$summarise_study(results)$changes), 12)
})

test_that("the MCSE of the SD is the spread of SDs over many sets of changes", {
  measured_and_real <- function(draw) {
    sets <- withr::with_seed(1, replicate(4000, draw(200)))
    sds <- apply(sets, 2, sd)
    c(median(apply(sets, 2, study$relative_mcse)), sd(sds) / mean(sds))
  }
  normal <- measured_and_real(rnorm)
  expect_equal(normal[1], normal[2], tolerance = 0.05)
  # some larger changes: less certain, and the measure sees it
  mixed <- measured_and_real(function(n) rnorm(n) * sample(c(1, 2), n, replace = TRUE))
  expect_equal(mixed[1], mixed[2], tolerance = 0.1)
  expect_gt(mixed[1], 1.2 * normal[1])
})

test_that("every version is analysed with every prior", {
  fits <- study$bayes_factors
  withr::defer(study$bayes_factors <- fits)
  study$bayes_factors <- function(model_a, model_b, data, methods) {
    tibble::tibble(method = methods, seed = 1, log_bf = 0, error = 0, divergent = 0)
  }
  one <- study$bayes_factors_of_versions(60, x1 = 0.3, x2 = 0.2, x3 = 0, correlation = 0.4)
  expect_equal(dim(one$data$original$x), c(60, 3))
  expect_equal(nrow(one$measured), 20)
  expect_false(anyDuplicated(one$measured[c("method", "bayes_factor", "version")]) > 0)
})
