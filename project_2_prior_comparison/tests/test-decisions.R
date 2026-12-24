rows_with <- function(partial_r, log_bf10, p_value) {
  data.frame(
    stage = "stage 1", n = 50, k = 1, partial_r = partial_r, covariates_r_squared = 0,
    predictor_correlation = 0, method = c(rep("a prior", length(log_bf10)), "p-value"),
    log_BF10 = c(log_bf10, NA), p_value = c(rep(NA, length(log_bf10)), p_value)
  )
}
bayes_factors <- c(log(10), log(9.9), -log(10))
hits <- function(decisions, of, quantity) {
  decisions$hit[decisions$method == of & decisions$quantity == quantity]
}

test_that("with an effect, a Bayes factor of 10 finds it and 1/10 misleads", {
  decisions <- decisions_1a(rows_with(0.3, bayes_factors, 0.049))
  expect_equal(hits(decisions, "a prior", "finds the effect"), c(TRUE, FALSE, FALSE))
  expect_equal(hits(decisions, "a prior", "misleading"), c(FALSE, FALSE, TRUE))
  expect_true(hits(decisions, "p-value", "finds the effect"))
})

test_that("without an effect, 1/10 confirms the null and 10 misleads", {
  decisions <- decisions_1a(rows_with(0, bayes_factors, 0.049))
  expect_equal(hits(decisions, "a prior", "confirms the null"), c(FALSE, FALSE, TRUE))
  expect_equal(hits(decisions, "a prior", "misleading"), c(TRUE, FALSE, FALSE))
  expect_true(hits(decisions, "p-value", "misleading"))
})
