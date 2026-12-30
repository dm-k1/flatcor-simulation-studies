opened <- study_of("1b_invariance")
study <- opened$functions

test_that("rescaled and recoded data keep the model space: the same fit", {
  x <- withr::with_seed(1, matrix(rnorm(180), 60))
  colnames(x) <- c("x1", "x2", "x3")
  y <- drop(x %*% c(0.3, 0.2, 0)) + withr::with_seed(2, rnorm(60))
  original <- data.frame(y, x)
  data <- list(
    rescaled = study$rescaled(original),
    recoded = study$recoded(original)
  )
  r_squared <- function(data) summary(lm(y ~ ., data))$r.squared
  expect_equal(r_squared(data$rescaled), r_squared(original))
  expect_equal(r_squared(data$recoded), r_squared(original))
})

test_that("changes are per dataset; their size shows when their mean is 0", {
  results <- expand.grid(
    dataset = 1:3,
    version = c("original", "rescaled", "recoded"),
    bayes_factor = c("all predictors", "x1"),
    method = c("flat_r", "joint_partial_r"),
    stringsAsFactors = FALSE
  )
  results <- results[
    !(results$bayes_factor == "x1" & results$version == "recoded"),
  ]
  # rescaled: 0.2 less, the same and 0.2 more than the original; recoded: 0.1
  # more
  change <- ifelse(
    results$version == "rescaled",
    (results$dataset - 2) / 5,
    0.1
  )
  # the other prior: twice as much
  change <- change * ifelse(results$method == "flat_r", 1, 2)
  results$log_bf <- results$dataset +
    ifelse(results$version == "original", 0, change)
  changes <- study$change_tables(results)$changes
  expect_equal(
    paste(changes$bayes_factor, changes$version),
    rep(
      c("all predictors recoded", "all predictors rescaled", "x1 rescaled"),
      2
    )
  )
  expect_equal(changes$method, rep(c("flat_r", "joint_partial_r"), each = 3))
  expect_equal(changes$estimate, c(0.1, 0, 0, 0.2, 0, 0))
  expect_equal(changes$sd_of_change, c(0, 0.2, 0.2, 0, 0.4, 0.4))
  expect_equal(changes$largest_change, c(0.1, 0.2, 0.2, 0.2, 0.4, 0.4))
  # each of them has to be precise, not only their average
  expect_equal(nrow(study$mcse_of_sd(results)), 6)
})

test_that("the MCSE of the SD is the spread of SDs over many sets of changes", {
  measured_and_real <- function(draw) {
    sets <- withr::with_seed(1, replicate(4000, draw(200)))
    sds <- apply(sets, 2, sd)
    c(median(apply(sets, 2, study$relative_mcse)), sd(sds) / mean(sds))
  }
  normal <- measured_and_real(rnorm)
  expect_equal(normal[1] / normal[2], 1, tolerance = 0.05)
  # some larger changes: less certain, and the measure sees it
  mixed <- measured_and_real(function(n) {
    rnorm(n) * sample(c(1, 2), n, replace = TRUE)
  })
  expect_equal(mixed[1] / mixed[2], 1, tolerance = 0.1)
  expect_gt(mixed[1], 1.2 * normal[1])
})

test_that("1b: all predictors against none, and x1 where a version has it", {
  study <- study_of("1b_invariance")$functions
  with_recorded_models(study)
  data <- withr::with_seed(
    1,
    study$data_in_three_versions(60, 0.3, 0.2, 0, 0.4)
  )
  one <- study$bayes_factors_of_versions(data, asked_for)
  all <- "y ~ x1 + x2 + x3 against y ~ 1"
  x1 <- "y ~ x1 + x2 + x3 against y ~ x2 + x3"
  versions <- c("original", "original", "rescaled", "rescaled", "recoded")
  expect_equal(one$measured$version, versions)
  expect_equal(
    one$measured$bayes_factor,
    c("all predictors", "x1", "all predictors", "x1", "all predictors")
  )
  expect_equal(one$other$compared, c(all, x1, all, x1, all))
  # each with the data of its own version
  expect_equal(one$measured$log_bf, unname(vapply(data[versions], sum, 1)))
})
