## The scheduler with a made-up study, in this process (workers = 0): every
## dataset is one number, and a cell wants `wanted` datasets
fake_run <- function(store, budget = 1e6, seconds = 0, wanted = 6, ...) {
  part <- list(
    name = "fake", study = "0x", cells = data.frame(n = c(50, 100)), by = "n",
    first_datasets = 2, batch_size = 2,
    work = function(batch, model) {
      Sys.sleep(seconds)
      data.frame(n = batch$n, value = replications_of(batch))
    },
    table = function(rows) {
      # an SE that reaches its target of 1 at `wanted` datasets
      list(data.frame(
        n = rows$n[1], quantity = "q", mcse = sqrt(wanted / nrow(rows)), target_mcse = 1,
        reached = nrow(rows) >= wanted
      ))
    }
  )
  globals <- list(declared_parts = list(fake = part), worker_model = "none")
  old <- lapply(names(globals), get0, envir = globalenv(), inherits = FALSE)
  on.exit(for (i in seq_along(globals)) assign(names(globals)[i], old[[i]], envir = globalenv()))
  for (name in names(globals)) assign(name, globals[[name]], envir = globalenv())
  suppressMessages(
    run_parts(list(fake = part), list(), store, budget, workers = 0, spent_elsewhere = 0, ...)
  )
}
batches_in <- function(store) length(list.files(file.path(store, "batches", "fake")))
datasets_planned <- function(store) read_plan("fake", store, data.frame(n = 1), 0)$datasets

test_that("every cell runs until it reaches its target", {
  store <- withr::local_tempdir()
  expect_true(fake_run(store))
  expect_equal(datasets_planned(store), c(6, 6))
  expect_equal(batches_in(store), 6)
})

test_that("the first round plans what is lacking but does not run it; the next run does", {
  store <- withr::local_tempdir()
  expect_true(fake_run(store, first_round = TRUE))
  expect_equal(datasets_planned(store), c(6, 6))
  expect_equal(batches_in(store), 2)
  expect_true(fake_run(store))
  expect_equal(batches_in(store), 6)
})

test_that("the smoke test adds at most one batch per cell", {
  store <- withr::local_tempdir()
  expect_true(fake_run(store, wanted = 100, one_extension = TRUE))
  expect_equal(datasets_planned(store), c(4, 4))
})

test_that("a run over its budget stops, keeps its batches, and continues with a larger one", {
  store <- withr::local_tempdir()
  expect_false(fake_run(store, budget = 1e-9, seconds = 0.01))
  stopped_at <- batches_in(store)
  expect_gt(stopped_at, 0)
  expect_lt(stopped_at, 6)
  expect_true(fake_run(store, budget = 1))
  expect_equal(batches_in(store), 6)
})

test_that("text stays text when a cell is judged", {
  table <- data.frame(truth = c("true", "true"), x = c(1.5, NA))
  expect_identical(as_read_back(table)$truth, c("true", "true"))
  expect_identical(as_read_back(table)$x, c(1.5, NA))
})

test_that("a cell is the rows that share the columns it is judged over", {
  slopes <- data.frame(prior = c("a", "b", "a"), n = c(50, 50, 100))
  expect_equal(cells_of(slopes, "prior"), list(a = c(1L, 3L), b = 2L))
})

test_that("the cost per dataset is a median, unknown before two batches are back", {
  expect_identical(hours_per_dataset(10, 1), NA_real_)
  per_hour <- cores_per_batch / 3600
  expect_equal(hours_per_dataset(c(10, 20, 9000), c(1, 1, 1)), 20 * per_hour)
  expect_equal(hours_per_dataset(c(100, 200), c(10, 10)), 15 * per_hour)
})

test_that("what is expected is counted per part, unknown where the cost is", {
  task <- function(part, to) list(part = part, batch = data.frame(from = 1, to = to))
  tasks <- list(task("a", 10), task("a", 5), task("b", 10))
  expect_equal(
    c(expected_hours(tasks, c(a = 2, b = NA, c = 1))), c(a = 30, b = NA, c = 0),
    ignore_attr = TRUE
  )
})
