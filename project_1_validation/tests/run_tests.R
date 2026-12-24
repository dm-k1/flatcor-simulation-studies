## Project 1's tests, without a model fit:  Rscript project_1_validation/tests/run_tests.R
source("scheduler/plan.R")
testthat::test_dir("project_1_validation/tests", env = globalenv(), stop_on_failure = TRUE)
