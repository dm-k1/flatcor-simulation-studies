test_that("a task runs until its MCSE is at most the target, and not further", {
  plan <- fake_project()
  progress <- quiet_run(plan)
  expect_identical(progress$status, c("done", "done"))
  expect_true(all(progress$mcse <= progress$target))
  expect_true(all(progress$asked_for > 10))
  rows <- read_results(plan)
  expect_equal(as.vector(table(rows$n)), progress$asked_for)
  # it was still short with the datasets it had first
  first <- rows$value[rows$n == 1 & rows$dataset <= 10]
  expect_gt(sd(first) / sqrt(10), 0.2)
  expect_equal(nrow(summarise_plan(plan)), 2)
  written <- read.csv(file.path(project_of(plan), "progress", "fake.csv"))
  expect_equal(written$asked_for, progress$asked_for)
})

test_that("a count task gets exactly its datasets and an inside task one, and neither is judged", {
  code <- sub("judge <- .*?\n}\n", "judge <- function(...) stop('judged')\n", fake_code)
  plan <- fake_project("n,stop,first,batch,max_mcse\n1,count,7,3,\n2,inside,1000,,0.1", code)
  progress <- quiet_run(plan)
  expect_identical(progress$status, c("done", "done"))
  expect_equal(progress$asked_for, c(7, 1))
  expect_length(saved_files(plan), 4)
})

test_that("tasks judged together are judged on all their rows and extended together", {
  code <- paste(fake_code, "
    judge <- function(rows, plan) {
      stopifnot(nrow(plan) == 2, setequal(rows$n, c(1, 2)), setequal(rows$task, plan$task))
      data.frame(mcse = 10 / nrow(rows), target = 0.5)
    }")
  plan <- fake_project(
    "n,stop,first,batch,judged_together\n1,mcse,4,2,slope\n2,mcse,6,3,slope", code
  )
  progress <- quiet_run(plan)
  expect_identical(progress$status, c("done", "done"))
  # mcse 1 of 0.5: each needs 4 times its datasets
  expect_equal(progress$asked_for, c(16, 24))
})

test_that("the results do not depend on the batch size or on the other rows", {
  one <- fake_project("n,stop,first,batch\n1,count,7,7")
  other <- fake_project("n,stop,first,batch\n5,count,2,1\n1,count,7,2")
  quiet_run(one)
  quiet_run(other)
  rows <- read_results(other)
  expect_equal(rows$value[rows$n == 1], read_results(one)$value)
})

test_that("a run that is stopped halfway ends with the same results", {
  whole <- fake_project()
  quiet_run(whole)
  halted <- fake_project()
  # stops the process's work after 1, 2, 3, ... batches, also halfway an extension
  save <- save_batch
  on.exit(assign("save_batch", save, envir = globalenv()))
  for (attempt in 1:50) {
    left <- attempt
    assign("save_batch", function(batch, file) {
      if (left == 0) stop("halted")
      left <<- left - 1
      save(batch, file)
    }, envir = globalenv())
    if (!inherits(try(quiet_run(halted), silent = TRUE), "try-error")) break
  }
  expect_gt(attempt, 3)
  expect_identical(read_results(halted), read_results(whole))
  expect_identical(saved_files(halted), saved_files(whole))
  # and once more: nothing is left to do
  before <- snapshot(halted)
  quiet_run(halted)
  expect_identical(snapshot(halted), before)
})

test_that("the order in which batches come back, lost batches and stops change nothing", {
  code <- sub("run_one <- function(design, dataset) ", paste(
    "run_one <- function(design, dataset) if (dataset %in% c(2, 11)) stop('no fit') else "
  ), fake_code, fixed = TRUE)
  rows <- "n,stop,first,batch,max_mcse,judged_together\n1,mcse,10,5,0.25,a\n2,mcse,6,4,0.25,a"
  whole <- fake_project(rows, code)
  quiet_run(whole)

  # three batches at the same time, back in any order; some are lost, some runs stop
  start <- start_workers
  on.exit(assign("start_workers", start, envir = globalenv()))
  assign("start_workers", function(workers) {
    here <- start(0)
    out <- list()
    list(
      size = 3, stop = function() NULL,
      start = function(batch) out[[length(out) + 1]] <<- batch,
      next_back = function() {
        if (runif(1) < 0.15) stop("halted")
        pick <- sample(length(out), 1)
        batch <- out[[pick]]
        out[[pick]] <<- NULL
        if (runif(1) < 0.2) return(list(id = batch$id, lost = "crash"))
        here$start(batch)
        here$next_back()
      }
    )
  }, envir = globalenv())
  halts <- 0
  for (trial in 1:8) {
    set.seed(trial)
    plan <- fake_project(rows, code)
    for (attempt in 1:100) {
      progress <- try(quiet_run(plan, max_lost = 100), silent = TRUE)
      if (!inherits(progress, "try-error")) break
      halts <- halts + 1
    }
    expect_identical(progress$status, c("done", "done"))
    expect_identical(read_results(plan), read_results(whole))
  }
  expect_gt(halts, 8)
})

test_that("a group whose last batches come back during a budget stop is still judged", {
  plan <- fake_project("n,stop,first,batch,max_mcse\n1,mcse,4,4,100")
  slow <- sub("rnorm(1, sd = n)", "{ Sys.sleep(0.02); rnorm(1, sd = n) }", fake_code, fixed = TRUE)
  write_code(project_of(plan), slow)
  expect_identical(quiet_run(plan, budget = 0.01 / 3600)$status, "done")
})

test_that("only the first round: judged, what it lacks is remembered, not run", {
  plan <- fake_project()
  progress <- quiet_run(plan, first_round_only = TRUE)
  expect_identical(progress$status, c("needs more", "needs more"))
  expect_length(saved_files(plan), 4)
  expect_true(all(progress$still_needed > 0))
  whole <- fake_project()
  quiet_run(whole)
  quiet_run(plan)
  expect_identical(read_results(plan), read_results(whole))
})

test_that("over its budget the run stops, keeps its batches, and goes on with a larger one", {
  code <- sub("rnorm(1, sd = n)", "{ Sys.sleep(0.02); rnorm(1, sd = n) }", fake_code, fixed = TRUE)
  plan <- fake_project(code = code)
  progress <- quiet_run(plan, budget = 0.1 / 3600)
  expect_identical(progress$status, c("stopped", "stopped"))
  expect_gt(length(saved_files(plan)), 0)
  before <- saved_files(plan)
  quiet_run(plan, budget = 0)
  expect_identical(saved_files(plan), before)
  expect_identical(quiet_run(plan)$status, c("done", "done"))
  whole <- fake_project()
  quiet_run(whole)
  expect_identical(read_results(plan), read_results(whole))
})

test_that("two plans share a run, and must have different names", {
  plans <- c(fake_project(name = "a"), fake_project(name = "b"))
  progress <- quiet_run(plans)
  expect_identical(progress$study, c("a", "a", "b", "b"))
  expect_true(all(progress$status == "done"))
  expect_error(quiet_run(rep(plans[1], 2)), "same name")
})
