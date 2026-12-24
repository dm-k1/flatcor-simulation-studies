## =====================================================================
##  The unit tests (testthat): the logic, without a single model fit
##
##    PROJECT=<project> Rscript engine/tests/unit_tests.R
##
##  engine/tests/unit/    the engine: batches, seeds, the scheduler with its
##                        budget, the check of the results
##  <project>/tests/      the project: its stopping rule, data and decisions
##
##  Seconds, so they run on every push (check.yml). What needs a real fit is
##  the smoke test's (engine/tests/README.md).
## =====================================================================

source(file.path("engine", "load_code.R"))
load_code()

for (folder in c(file.path("engine", "tests", "unit"), file.path(project, "tests"))) {
  if (length(list.files(folder, pattern = "^test-.*[.]R$")) == 0) next
  cli::cli_h2(folder)
  testthat::test_dir(
    folder,
    env = new.env(parent = globalenv()), load_package = "none", stop_on_failure = TRUE
  )
}
