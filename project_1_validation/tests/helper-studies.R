## For the tests of the studies: they run in the project's folder, and without fits

root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
open_plan <- function(name) withr::with_dir(root, SimScheduler::read_study(name))

## One dataset of a task: the data, and what the analysis returns
data_of <- function(opened, task) {
  arguments <- opened$arguments[[task]]
  generate <- opened$functions[[opened$plan$generate[1]]]
  do.call(generate, arguments[names(arguments) %in% names(formals(generate))])
}
analysis_of <- function(opened, task, data, method = NULL) {
  arguments <- opened$arguments[[task]]
  arguments$method <- method
  analyse <- opened$functions[[opened$plan$analyse[1]]]
  do.call(analyse, c(list(data), arguments[names(arguments) %in% names(formals(analyse))]))
}

## No fits: a method that makes no model, and a Bayes factor that is always the same
no_model <- function(formula, data, ...) NULL
with_made_up_bayes_factors <- function(functions, log_bf) {
  functions$fit_flatcor <- no_model
  functions$log_bayes_factor <- function(model_a, model_b) {
    tibble::tibble(log_bf = log_bf, error = 0, divergent = 0)
  }
}
