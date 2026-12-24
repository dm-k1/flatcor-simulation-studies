failing <- function(when) {
  sub("run_one <- function(design, dataset) ", paste0(
    "run_one <- function(design, dataset) if (", when, ") stop('no fit') else "
  ), fake_code, fixed = TRUE)
}

test_that("failed datasets do not count: others take their place, and the error is saved", {
  plan <- fake_project("n,stop,first,batch\n1,count,6,3", failing("dataset %in% c(2, 7)"))
  progress <- quiet_run(plan)
  expect_identical(progress$status, "done")
  expect_equal(progress$failed, 2)
  expect_equal(read_results(plan)$dataset, c(1, 3, 4, 5, 6, 8))
  expect_match(read_batch(plan, "n1", 1)$datasets$error[2], "no fit")
})

test_that("a task is not judged before it has its first number of successful datasets", {
  code <- paste(failing("dataset <= 2"), "
    judge <- function(rows, plan) {
      stopifnot(nrow(rows) >= 10)
      data.frame(mcse = 0, target = 1)
    }")
  progress <- quiet_run(fake_project(code = code))
  expect_identical(progress$status, c("done", "done"))
  expect_equal(progress$asked_for, c(10, 10))
})

test_that("a task with too many failures is set aside and the others go on", {
  plan <- fake_project("n,stop,first,batch\n1,count,20,2\n2,count,4,2", failing("design$n == 1"))
  progress <- quiet_run(plan, max_failed = 3)
  expect_match(progress$status[1], "set aside: too many")
  expect_identical(progress$status[2], "done")
  expect_equal(progress$failed[1], 4) # its other batches did not run
})

test_that("failed datasets are run again only when asked", {
  flag <- tempfile()
  code <- failing(sprintf("dataset == 2 && !file.exists('%s')", flag))
  plan <- fake_project("n,stop,first,batch\n1,count,4,2", code)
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
  code <- sub("value = draw(design$n)", paste(
    "value = if (design$n == 1 && dataset == 3) 'text' else draw(design$n)"
  ), fake_code, fixed = TRUE)
  plan <- fake_project(code = code)
  progress <- quiet_run(plan)
  expect_match(progress$status[1], "set aside: judge.. failed: .*combine")
  expect_identical(progress$status[2], "done")
  expect_length(read_batch(plan, "n1", 1)$rows, 5)
})

test_that("a study cannot use the names of the columns the scheduler adds", {
  code <- sub("data.frame(n", "data.frame(dataset = 'iris', n", fake_code, fixed = TRUE)
  plan <- fake_project(code = code)
  expect_match(quiet_run(plan)$status, "too many datasets failed")
  expect_match(read_batch(plan, "n1", 1)$datasets$error, "the scheduler adds these")
  # without any result, the study can still be read
  expect_equal(nrow(suppressWarnings(read_results(plan))), 0)
})

test_that("a task whose folder was deleted starts again from its first datasets", {
  plan <- fake_project()
  quiet_run(plan)
  unlink(file.path(project_of(plan), "batches", "fake", c("n1", "n2")), recursive = TRUE)
  write_code(project_of(plan), paste(fake_code, "
    judge <- function(rows, plan) data.frame(mcse = 0, target = 1)"))
  expect_equal(quiet_run(plan)$asked_for, c(10, 10))
})

test_that("a judge() that fails or gives no MCSE never counts as done", {
  judge_is <- function(body) {
    code <- paste(fake_code, "\njudge <- function(rows, plan)", body)
    quiet_run(fake_project(code = code))$status[1]
  }
  expect_match(judge_is("stop('oops')"), "judge.. failed: oops")
  expect_match(judge_is("data.frame(mcse = NA_real_, target = 1)"), "no usable")
  expect_match(judge_is("data.frame(mcse = 1)"), "no usable")
  expect_match(judge_is("0.1"), "did not return a data frame")
  expect_match(judge_is("data.frame(mcse = numeric(), target = numeric())"), "no usable")
})

test_that("changed code or design stops the run before anything runs or is overwritten", {
  plan <- fake_project()
  quiet_run(plan, extra = "1.0")
  before <- snapshot(plan)
  stops <- function(why, ...) {
    expect_error(quiet_run(plan, ...), why)
    expect_identical(snapshot(plan), before)
  }
  stops("fake/n1: extra", extra = "2.0")
  # a function that run_one() calls
  write_code(project_of(plan), sub("sd = n", "sd = n + 1", fake_code, fixed = TRUE))
  stops("fake/n2: draw", extra = "1.0")
  # judge(), a comment and the target do not change saved batches
  write_code(project_of(plan), paste(fake_code, "# comment\njudge <- function(rows, plan)
    data.frame(mcse = 0, target = 1)"))
  write_plan(project_of(plan), sub("0.4", "0.3", fake_plan))
  expect_identical(quiet_run(plan, extra = "1.0")$status, c("done", "done"))
  expect_identical(snapshot(plan), before)
  # the target of a task that stops itself does
  inside <- fake_project("n,stop,first,max_mcse\n1,inside,10,0.1")
  quiet_run(inside)
  write_plan(project_of(inside), "n,stop,first,max_mcse\n1,inside,10,0.2")
  expect_error(quiet_run(inside), "fake/n1: design")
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
  batch <- read_batch(plan, "n2", 2)
  expect_equal(batch$datasets$dataset, 6:10)
  again <- rerun_batch(plan, "n2", 2)
  expect_identical(again$rows, batch$rows)
  expect_identical(again$datasets$seed, batch$datasets$seed)
})
