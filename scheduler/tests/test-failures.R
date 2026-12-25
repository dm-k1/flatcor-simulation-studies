failing <- function(when) {
  sub(
    "analyse <- function(data, design, dataset) ",
    paste0(
      "analyse <- function(data, design, dataset) if (",
      when,
      ") stop('no fit') else "
    ),
    fake_code,
    fixed = TRUE
  )
}

test_that("failed datasets do not count: others take their place, and the error is saved", {
  plan <- fake_project(
    "n,precision_measure,first,batch\n1,none,6,3",
    failing("dataset %in% c(2, 7)")
  )
  progress <- quiet_run(plan)
  expect_identical(progress$status, "done")
  expect_equal(progress$failed, 2)
  expect_equal(read_results(plan)$dataset, c(1, 3, 4, 5, 6, 8))
  expect_match(read_batch(plan, "number_n1", 1)$datasets$error[2], "no fit")
})

test_that("a task is not measured before it has its first number of successful datasets", {
  code <- paste(
    failing("dataset <= 2"),
    "
    mcse <- function(rows) {
      stopifnot(nrow(rows) >= 10)
      0
    }"
  )
  progress <- quiet_run(fake_project(code = code))
  expect_identical(progress$status, c("done", "done"))
  expect_equal(progress$asked_for, c(10, 10))
})

test_that("a task with too many failures is set aside and the others go on", {
  plan <- fake_project(
    "n,precision_measure,first,batch\n1,none,20,2\n2,none,4,2",
    failing("design$n == 1")
  )
  progress <- quiet_run(plan, max_failed = 3)
  expect_match(progress$status[1], "set aside: too many")
  expect_identical(progress$status[2], "done")
  expect_equal(progress$failed[1], 4) # its other batches did not run
})

test_that("failed datasets are run again only when asked", {
  flag <- tempfile()
  code <- failing(sprintf("dataset == 2 && !file.exists('%s')", flag))
  plan <- fake_project("n,precision_measure,first,batch\n1,none,4,2", code)
  quiet_run(plan)
  expect_equal(read_results(plan)$dataset, c(1, 3, 4, 5))
  file.create(flag)
  before <- saved_files(plan)
  quiet_run(plan)
  expect_identical(saved_files(plan), before)
  expect_equal(quiet_run(plan, retry_failed = TRUE)$failed, 0)
  expect_equal(read_results(plan)$dataset, 1:4)
  expect_equal(quiet_run(plan)$failed, 0)
})

test_that("results that do not fit in one table are saved, and only their group is set aside", {
  code <- sub(
    "value = data",
    paste(
      "value = if (design$n == 1 && dataset == 3) 'text' else data"
    ),
    fake_code,
    fixed = TRUE
  )
  plan <- fake_project(code = code)
  progress <- quiet_run(plan)
  expect_match(progress$status[1], "set aside: .*combine")
  expect_identical(progress$status[2], "done")
  expect_length(read_batch(plan, "number_n1", 1)$rows, 5)
})

test_that("a study cannot use the names of the columns the scheduler adds", {
  code <- sub("data.frame(n", "data.frame(dataset = 'iris', n", fake_code, fixed = TRUE)
  plan <- fake_project(code = code)
  expect_match(quiet_run(plan)$status, "too many datasets failed")
  expect_match(read_batch(plan, "number_n1", 1)$datasets$error, "the scheduler adds these")
  # without any result, the study can still be read
  expect_equal(nrow(suppressWarnings(read_results(plan))), 0)
})

test_that("a task whose folder was deleted starts again from its first datasets", {
  plan <- fake_project()
  quiet_run(plan)
  folder <- file.path(project_of(plan), "batches", "fake")
  unlink(file.path(folder, c("number_n1", "number_n2")), recursive = TRUE)
  write_code(
    project_of(plan),
    paste(
      fake_code,
      "
    mcse <- function(rows) 0"
    )
  )
  expect_equal(quiet_run(plan)$asked_for, c(10, 10))
})

test_that("a measuring function that fails or gives no MCSE never counts as done", {
  status_with <- function(body, plan = fake_plan) {
    quiet_run(fake_project(plan, paste(fake_code, "\nmcse <- function(rows)", body)))$status[1]
  }
  expect_match(status_with("stop('oops')"), "set aside: oops")
  expect_match(status_with("NA_real_"), "no usable precision")
  expect_match(status_with("'0.1'"), "no usable precision")
  expect_match(status_with("NULL"), "no usable precision")
  expect_match(status_with("data.frame(precision = 1)"), "no usable precision")
  expect_match(
    status_with("0.1", "n,precision_measure,first,batch\n1,mcse,2,2"),
    "there is no target"
  )
})

test_that("changed code or design stops the run before anything runs or is overwritten", {
  plan <- fake_project()
  quiet_run(plan, extra = "1.0")
  before <- snapshot(plan)
  stops <- function(why, ...) {
    expect_error(quiet_run(plan, ...), why)
    expect_identical(snapshot(plan), before)
  }
  stops("fake/number_n1: extra", extra = "2.0")
  # a function that analyse() calls
  write_code(project_of(plan), sub("sd = n", "sd = n + 1", fake_code, fixed = TRUE))
  stops("fake/number_n2: draw", extra = "1.0")
  # the measuring function, a comment and the target do not change saved batches
  write_code(project_of(plan), paste(fake_code, "# comment\nmcse <- function(rows) 0"))
  write_plan(project_of(plan), sub("0.4", "0.3", fake_plan))
  expect_identical(quiet_run(plan, extra = "1.0")$status, c("done", "done"))
  expect_identical(snapshot(plan), before)
})

test_that("a saved batch is never overwritten", {
  file <- file.path(tempfile(), "batch_001.rds")
  save_batch("old", file)
  expect_error(save_batch("new", file), "exists already")
  expect_identical(readRDS(file), "old")
})

test_that("a batch can be read, and rerun with the same result", {
  plan <- fake_project()
  quiet_run(plan)
  batch <- read_batch(plan, "number_n2", 2)
  expect_equal(batch$datasets$dataset, 6:10)
  again <- rerun_batch(plan, "number_n2", 2)
  expect_identical(again$rows, batch$rows)
  expect_identical(again$datasets$seed, batch$datasets$seed)
})
