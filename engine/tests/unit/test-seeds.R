## The numbers are fixed on purpose: a change here changes every dataset and
## every fit of the validation
test_that("a name always gives the same seed", {
  skip_if(root_seed != 0L)
  expect_equal(seed_of("a dataset", "a prior"), 1616211778)
  expect_equal(with_stream_of("a dataset", runif(1)), 0.863130215912, tolerance = 1e-9)
})

test_that("seeds are positive whole numbers, and differ between names", {
  seeds <- vapply(1:1000, function(i) seed_of("dataset", i), numeric(1))
  expect_true(all(seeds >= 0 & seeds < .Machine$integer.max & seeds == round(seeds)))
  expect_length(unique(seeds), 1000)
})

test_that("making a dataset leaves the caller's random numbers alone", {
  withr::local_seed(1)
  undisturbed <- runif(2)
  set.seed(1)
  first <- runif(1)
  with_stream_of("a dataset", runif(10))
  expect_identical(c(first, runif(1)), undisturbed)
})
