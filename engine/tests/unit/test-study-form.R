test_that("first datasets that are not whole batches are refused", {
  part <- function(first) {
    part_until_target(
      "0x", data.frame(n = 50), "n",
      work = identity, table = identity, first_datasets = first, batch_size = 25
    )
  }
  expect_error(part(60), "not whole")
  expect_equal(part(75)$batch_size, 25)
})

test_that("replications are split in order, the rest in the last batch", {
  batches <- split_into_batches(131, 50)
  expect_equal(unname(lengths(batches)), c(50, 50, 31))
  expect_equal(unlist(batches, use.names = FALSE), 1:131)
})

test_that("each kind of run has its own results folder", {
  folders <- c(
    results_root_of(dry = TRUE, smoke = TRUE), results_root_of(dry = FALSE, smoke = TRUE),
    results_root_of(dry = FALSE, smoke = FALSE)
  )
  expect_length(unique(folders), 3)
  expect_equal(folders[3], file.path(project, "results"))
})
