plan_file <- file.path(testthat::test_path(), "..", "plan", "1b_invariance.csv")
root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
study <- withr::with_dir(root, load_study("project_1_validation/plan/1b_invariance.csv"))

test_that("rescaling and recoding keep the model space: the fit stays as good", {
  data <- study$data_ordinary_regression(1)
  r_squared <- function(data) summary(lm(data$y ~ data$x))$r.squared
  expect_equal(r_squared(study$rescaled(data)), r_squared(data))
  expect_equal(r_squared(study$recoded(data)), r_squared(data))
  expect_identical(study$data_ordinary_regression(1), data)
})

test_that("judge() gives the mean change of each comparison, its MCSE and the target", {
  rows <- expand.grid(
    dataset = 1:3, version = c("original", "rescaled", "recoded"),
    bayes_factor = c("whole", "x1"), stringsAsFactors = FALSE
  )
  rows <- rows[!(rows$bayes_factor == "x1" & rows$version == "recoded"), ]
  rows$prior <- "flat_r"
  rows$error <- 0.01
  # rescaled: 0.1, 0.2, 0.3 more than the original; recoded: the same
  rows$log_bf <- rows$dataset + ifelse(rows$version == "rescaled", rows$dataset / 10, 0)
  plan <- read_plan(plan_file)
  judged <- study$judge(rows, plan[plan$prior == "flat_r", ])
  expect_equal(judged$quantity, paste("change in log BF,", c("recoded", "rescaled", "rescaled")))
  expect_equal(judged$estimate, c(0, 0.2, 0.2))
  expect_equal(judged$mcse, c(0, 0.1, 0.1) / sqrt(3))
  expect_equal(judged$target, rep(0.0486, 3))
})
