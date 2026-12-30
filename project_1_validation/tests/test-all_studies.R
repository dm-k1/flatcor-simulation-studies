test_that("every study reads, with the tasks of its design", {
  files <- Sys.glob(file.path(root, "project_1_validation", "studies", "*.R"))
  expect_length(files, 9)
  tasks <- lapply(sub("[.]R$", "", basename(files)), function(name) {
    study_of(name)$arguments
  })
  expect_length(unlist(tasks, recursive = FALSE), 248)
})

test_that("JZS and Zellner-Siow: Bayes factors and estimates from one model", {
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
