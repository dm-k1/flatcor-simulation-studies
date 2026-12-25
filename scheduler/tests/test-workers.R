test_that("workers give the same results as this process", {
  here <- fake_project()
  quiet_run(here)
  plan <- fake_project()
  progress <- quiet_run(plan, workers = 3)
  expect_identical(progress$status, c("done", "done"))
  expect_identical(read_results(plan), read_results(here))
  expect_identical(saved_files(plan), saved_files(here))
})

test_that("a batch whose worker crashed is run again; one that keeps crashing is set aside", {
  flag <- tempfile()
  code <- sub(
    "analyse <- function(data, design, dataset) ",
    sprintf(
      "analyse <- function(data, design, dataset) {
       once <- design$n == 1 && dataset == 3 && file.create('%s.new') &&
         file.link('%s.new', '%s')
       if (once || design$n == 2 && dataset == 1) tools::pskill(Sys.getpid(), 9)
       result(data, design)
     }
     result <- function(data, design) ",
      flag,
      flag,
      flag
    ),
    fake_code,
    fixed = TRUE
  )
  plan <- fake_project("n,precision_measure,first,batch\n1,none,6,2\n2,none,4,2\n3,none,4,2", code)
  progress <- suppressWarnings(quiet_run(plan, workers = 2, max_lost = 2))
  expect_identical(progress$status[c(1, 3)], c("done", "done"))
  expect_match(progress$status[2], "set aside: a batch was lost 2 times")
  expect_true(file.exists(flag))
  rows <- read_results(plan) |> suppressWarnings()
  expect_equal(rows$dataset[rows$n == 1], 1:6)
})
