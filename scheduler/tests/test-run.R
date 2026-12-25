test_that("a task runs until its MCSE is at most the target, and not further", {
  plan <- fake_project()
  progress <- quiet_run(plan)
  expect_identical(progress$status, c("done", "done"))
  expect_true(all(progress$precision <= progress$precision_target))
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

test_that("a task without a precision measure gets exactly its datasets and is not measured", {
  code <- sub("mcse <- .*?\n", "mcse <- function(rows) stop('measured')\n", fake_code)
  plan <- fake_project("n,precision_measure,first,batch\n1,none,7,3", code)
  progress <- quiet_run(plan)
  expect_identical(progress$status, "done")
  expect_equal(progress$asked_for, 7)
  expect_length(saved_files(plan), 3)
})

test_that("tasks measured together are measured on all their rows and extended together", {
  code <- paste(
    fake_code,
    "
    together <- function(rows) {
      stopifnot(setequal(rows$n, c(1, 2)), setequal(rows$task, c('number_n1', 'number_n2')))
      data.frame(precision = c(0, 10 / nrow(rows)), target = c(0.1, 0.5))
    }"
  )
  plan <- fake_project(
    "n,precision_measure,first,batch,measured_together\n1,together,4,2,slope\n2,together,6,3,slope",
    code
  )
  progress <- quiet_run(plan)
  expect_identical(progress$status, c("done", "done"))
  # precision 1 of 0.5: each needs 4 times its datasets
  expect_equal(progress$asked_for, c(16, 24))
})

test_that("rows have the columns of the plan, which are not saved with the batches", {
  plan <- fake_project("n,size,precision_measure,first,batch,precision_target\n1,big,mcse,4,2,100")
  quiet_run(plan)
  expect_identical(read_results(plan)$size, rep("big", 4))
  expect_named(read_batch(plan, "number_n1_big", 1)$rows, c("n", "value", "dataset"))
})

test_that("the sample size rule is a function that can be swapped in the plan", {
  expect_equal(sample_size_rules$square_root(0.2, 0.1, 50), 200)
  withr::local_options(asked = NULL)
  code <- paste(
    fake_code,
    "
    one_batch <- function(precision, target, datasets) {
      options(asked = c(getOption('asked'), datasets))
      datasets + 1
    }
    no_number <- function(precision, target, datasets) NA"
  )
  with_rule <- function(rule) {
    fake_project(
      paste0(
        "n,precision_measure,precision_target,sample_size_rule,first,batch\n",
        "1,mcse,0.2,",
        rule,
        ",10,5"
      ),
      code
    )
  }
  progress <- quiet_run(with_rule("one_batch"))
  expect_identical(progress$status, "done")
  # one batch at a time
  expect_equal(getOption("asked"), seq(10, progress$asked_for - 5, by = 5))
  expect_match(quiet_run(with_rule("no_number"))$status, "no_number.. did not give one number")
  # not in the study and not the scheduler's, although R has a function max()
  expect_error(quiet_run(with_rule("max")), "sample size rule max")
  expect_error(quiet_run(with_rule("")), "`sample_size_rule` must be blank")
})

test_that("the results do not depend on the batch size or on the other rows", {
  one <- fake_project("n,precision_measure,first,batch\n1,none,7,7")
  other <- fake_project("n,precision_measure,first,batch\n5,none,2,1\n1,none,7,2")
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
    assign(
      "save_batch",
      function(batch, file) {
        if (left == 0) {
          stop("halted")
        }
        left <<- left - 1
        save(batch, file)
      },
      envir = globalenv()
    )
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
  code <- sub(
    "analyse <- function(data, design, dataset) ",
    paste(
      "analyse <- function(data, design, dataset) if (dataset %in% c(2, 11)) stop('no fit') else "
    ),
    fake_code,
    fixed = TRUE
  )
  rows <- paste0(
    "n,precision_measure,first,batch,precision_target,measured_together\n",
    "1,mcse,10,5,0.25,a\n2,mcse,6,4,0.25,a"
  )
  whole <- fake_project(rows, code)
  quiet_run(whole)

  # three batches at the same time, back in any order; some are lost, some runs stop
  start <- start_workers
  on.exit(assign("start_workers", start, envir = globalenv()))
  assign(
    "start_workers",
    function(workers) {
      here <- start(0)
      out <- list()
      list(
        size = 3,
        stop = function() NULL,
        start = function(batch) out[[length(out) + 1]] <<- batch,
        next_back = function() {
          if (runif(1) < 0.15) {
            stop("halted")
          }
          pick <- sample(length(out), 1)
          batch <- out[[pick]]
          out[[pick]] <<- NULL
          if (runif(1) < 0.2) {
            return(list(id = batch$id, lost = "crash"))
          }
          here$start(batch)
          here$next_back()
        }
      )
    },
    envir = globalenv()
  )
  halts <- 0
  for (trial in 1:8) {
    set.seed(trial)
    plan <- fake_project(rows, code)
    for (attempt in 1:100) {
      progress <- try(quiet_run(plan, max_lost = 100), silent = TRUE)
      if (!inherits(progress, "try-error")) {
        break
      }
      halts <- halts + 1
    }
    expect_identical(progress$status, c("done", "done"))
    expect_identical(read_results(plan), read_results(whole))
  }
  expect_gt(halts, 8)
})

test_that("a group whose last batches come back during a budget stop is still measured", {
  plan <- fake_project("n,precision_measure,first,batch,precision_target\n1,mcse,4,4,100")
  slow <- sub("rnorm(1, sd = n)", "{ Sys.sleep(0.02); rnorm(1, sd = n) }", fake_code, fixed = TRUE)
  write_code(project_of(plan), slow)
  expect_identical(quiet_run(plan, budget = 0.01 / 3600)$status, "done")
})

test_that("only the first round: measured, what it lacks is remembered, not run", {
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

test_that("another master seed gives other numbers, in the study's own seeds too", {
  code <- sub(
    "draw(design$n)",
    "digest::digest2int('a name', seed = master_seed) + draw(design$n)",
    fake_code,
    fixed = TRUE
  )
  values <- function(seed) {
    plan <- fake_project(code = code)
    quiet_run(plan, seed = seed)
    expect_identical(read_batch(plan, "number_n1", 1)$master_seed, seed)
    rerun <- rerun_batch(plan, "number_n1", 1)$rows
    expect_identical(rerun, read_batch(plan, "number_n1", 1)$rows)
    rerun$value
  }
  expect_identical(values(7), values(7))
  own <- function(seed) digest::digest2int("a name", seed = seed)
  expect_gt(max(abs(values(7) - values(8) - (own(7L) - own(8L)))), 0) # the scheduler's differ
  expect_gt(abs(mean(values(7)) - mean(values(8))), 1000) # and the study's
})

test_that("batches of another master seed are not mixed", {
  plan <- fake_project()
  quiet_run(plan, seed = 1)
  before <- snapshot(plan)
  expect_error(quiet_run(plan, seed = 2), "master seed 1, not 2")
  expect_error(quiet_run(plan, seed = 1.5), "whole number")
  expect_identical(snapshot(plan), before)
  quiet_run(plan, seed = 1)
  expect_identical(snapshot(plan), before)
})

test_that("one dataset can be run again, from the final table's task and dataset", {
  plan <- fake_project()
  quiet_run(plan, seed = 3)
  table <- read.csv(file.path(project_of(plan), "results", "per_dataset", "fake.csv"))
  expect_equal(table$value, read_results(plan)$value)
  expect_named(table, c("master_seed", "task", "dataset", "data", "n", "value"))
  row <- table[nrow(table) - 1, ]
  one <- run_one(plan, row$task, row$dataset)
  expect_equal(one$rows$value, row$value)
  expect_identical(one$data, one$rows$value)
  expect_error(run_one(plan, "no such", 1), "has no task no such")
})

test_that("there is no final table before every task is done", {
  plan <- fake_project()
  quiet_run(plan, first_round_only = TRUE)
  expect_false(dir.exists(file.path(project_of(plan), "results")))
})
