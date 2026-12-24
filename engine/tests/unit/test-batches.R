plan <- data.frame(n = c(50, 100), datasets = c(50, 75))

test_that("a plan is cut in whole batches from dataset 1", {
  batches <- batches_of_plan(plan, 25)
  expect_equal(batches$n, c(50, 50, 100, 100, 100))
  expect_equal(batches$from, c(1, 26, 1, 26, 51))
  expect_equal(batches$to, c(25, 50, 25, 50, 75))
})

test_that("more datasets only add batches: those done keep their names", {
  names_of <- function(batches) {
    vapply(seq_len(nrow(batches)), function(i) batch_id(batch_row(batches, i)), "")
  }
  longer <- transform(plan, datasets = datasets + 50)
  before <- names_of(batches_of_plan(plan[1, ], 25))
  after <- names_of(batches_of_plan(longer[1, ], 25))
  expect_identical(after[seq_along(before)], before)
  expect_length(unique(after), 4)
})

test_that("a batch counts its datasets, and one without replications is 1", {
  expect_equal(datasets_in(data.frame(n = 50, from = 26, to = 50)), 25)
  expect_equal(datasets_in(data.frame(n = 50)), 1)
})

test_that("a plan is read back as written, and starts with the first datasets", {
  store <- withr::local_tempdir()
  cells <- data.frame(n = c(50, 100))
  expect_equal(read_plan("part", store, cells, 50)$datasets, c(50, 50))
  write_plan(plan, "part", store)
  expect_identical(read_plan("part", store, cells, 50), plan)
})
