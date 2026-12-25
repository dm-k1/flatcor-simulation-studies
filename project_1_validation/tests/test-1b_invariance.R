root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
study <- withr::with_dir(root, load_study("project_1_validation/plan/1b_invariance.csv"))

design <- list(method = "flat_r", k = 3, n = 60)

test_that("rescaling and recoding keep the model space: the fit stays as good", {
  data <- study$ordinary_regression(design, 1)
  r_squared <- function(data) summary(lm(data$y ~ data$x))$r.squared
  expect_equal(r_squared(data$rescaled), r_squared(data$original))
  expect_equal(r_squared(data$recoded), r_squared(data$original))
  expect_identical(study$ordinary_regression(design, 1), data)
})

test_that("the mean change of each comparison, and its MCSE", {
  rows <- expand.grid(
    dataset = 1:3, version = c("original", "rescaled", "recoded"),
    bayes_factor = c("whole", "x1"), stringsAsFactors = FALSE
  )
  rows <- rows[!(rows$bayes_factor == "x1" & rows$version == "recoded"), ]
  rows$method <- "flat_r"
  rows$error <- 0.01
  # rescaled: 0.1, 0.2, 0.3 more than the original; recoded: the same
  rows$log_bf <- rows$dataset + ifelse(rows$version == "rescaled", rows$dataset / 10, 0)
  means <- study$mean_changes(study$changes_of(rows))
  expect_equal(means$quantity, paste("change in log BF,", c("recoded", "rescaled", "rescaled")))
  expect_equal(means$estimate, c(0, 0.2, 0.2))
  expect_equal(study$mcse_of_change(rows), c(0, 0.1, 0.1) / sqrt(3))
})
