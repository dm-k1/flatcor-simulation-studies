test_that("estimates are set against their expected value in Monte Carlo SEs", {
  rows <- expectation_rows(
    prior = c("a", "b", "c"), quantity = "q", expected = 1,
    estimate = c(1, 1.25, 0.6), mcse = 0.1
  )
  expect_equal(rows$distance_in_mcse, c(0, 2.5, -4))
  counts <- beyond_reference(rows)
  expect_equal(c(counts$beyond_2_mcse, counts$beyond_3_mcse), c(2, 1))
})

test_that("a proportion of 0 or 1 still has a Monte Carlo SE", {
  expect_gt(mcse_of_proportion(0, 50), 0)
  expect_equal(mcse_of_proportion(0, 50), mcse_of_proportion(1, 50))
  expect_equal(mcse_of_proportion(0.5, 96), 0.05)
})

test_that("the check of the results finds NA, NaN and Inf, and allows declared blanks", {
  none <- c(FALSE, FALSE)
  expect_true(check_column(c(1, 2), none))
  for (bad in c(NA, NaN, Inf)) expect_type(check_column(c(1, bad), none), "character")
  expect_type(check_column(c("a", NA), none), "character")
  expect_true(check_column(c(1, NA), c(FALSE, TRUE)))
  # a declared blank is an NA, never a NaN
  expect_type(check_column(c(1, NaN), c(FALSE, TRUE)), "character")
})
