judged <- function(mcse, delta) {
  with_targets(data.frame(n = c(50, 100), quantity = "q", mcse = mcse), c(q = delta))
}
plan <- data.frame(n = c(50, 100), datasets = c(50, 50))

test_that("a quantity is done when 1.96 Monte Carlo SEs fit in its delta", {
  expect_equal(judged(c(0.05, 0.052), 0.1)$reached, c(TRUE, FALSE))
})

test_that("a quantity without a delta has nothing to wait for", {
  expect_true(all(judged(c(1, 1), NA)$reached))
})

test_that("a cell gets the datasets it lacks, in whole batches; a finished one none", {
  # twice the target: 4 x 50 datasets needed
  table <- judged(c(2, 1) * target_mcse(0.1), 0.1)
  expect_equal(next_plan(plan, table, "n", 25)$datasets, c(200, 50))
  # just short of it: one batch
  table <- judged(c(1.001, 1) * target_mcse(0.1), 0.1)
  expect_equal(next_plan(plan, table, "n", 25)$datasets, c(75, 50))
  expect_equal(next_plan(plan, table, "n", 25, one_batch = TRUE)$datasets, c(75, 50))
})

test_that("every n of a slope gets the datasets the slope lacks", {
  slopes <- data.frame(prior = c("a", "a", "b"), n = c(50, 100, 50), datasets = 50)
  table <- with_targets(
    data.frame(prior = c("a", "b"), quantity = "q", mcse = c(2, 1) * target_mcse(0.1)),
    c(q = 0.1)
  )
  expect_equal(next_plan(slopes, table, "prior", 10)$datasets, c(200, 200, 50))
})

test_that("a direction's delta is relative, with a floor, whatever its sign", {
  expect_equal(direction_delta(c(2, -2, 0.1), 0.1, 0.05), c(0.2, 0.2, 0.05))
})
