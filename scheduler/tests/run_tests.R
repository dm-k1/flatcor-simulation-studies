## The scheduler's tests, with made-up studies:
##   Rscript scheduler/tests/run_tests.R             all of them
##   Rscript scheduler/tests/run_tests.R failures    only test-failures.R
for (file in list.files("scheduler", "[.]R$", full.names = TRUE)) {
  source(file)
}
source("scheduler/tests/fake_study.R")
only <- commandArgs(TRUE)
testthat::test_dir(
  "scheduler/tests",
  filter = if (length(only) > 0) only,
  env = globalenv(),
  stop_on_failure = TRUE
)
