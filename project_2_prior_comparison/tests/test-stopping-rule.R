judged <- function(plan, times_target) {
  with_targets(
    data.frame(plan["n"], quantity = "q", mcse = times_target * target_mcse(0.1)), c(q = 0.1)
  )
}
plan <- data.frame(stage = "stage 1", n = c(25, 50, 100), datasets = 50)

test_that("a cell gets what it lacks, never more than its cap", {
  expect_equal(next_plan(plan, judged(plan, c(1, 1.1, 5)), "n", 25)$datasets, c(50, 75, 100))
  at_cap <- transform(plan, datasets = 100)
  expect_identical(next_plan(at_cap, judged(at_cap, c(1, 1.1, 5)), "n", 25), at_cap)
})

test_that("a stage that is not listed has no cap", {
  expect_equal(cap_of(plan), rep(100, 3))
  expect_equal(cap_of(transform(plan, stage = "stage 2")), rep(Inf, 3))
})

test_that("a cap that is not whole batches is refused", {
  expect_error(next_plan(plan, judged(plan, c(1, 1, 5)), "n", 30), "whole batches")
})

test_that("a rate of 0 has an SE, and the worst rate fits under the cap", {
  expect_equal(rate_mcse(0, 50), 0.0267, tolerance = 0.01)
  expect_lte(rate_mcse(50, 100), target_mcse(deltas_1a[["rate"]]))
  expect_gt(rate_mcse(25, 50), target_mcse(deltas_1a[["rate"]]))
})
