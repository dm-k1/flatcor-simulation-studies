## For the tests of the studies: they run in the project's folder, and without
## fits

## The current rules of testthat: a tolerance is a share of the expected number.
## But below the tolerance itself it is still absolute, so compare small numbers
## as a ratio, with 1
testthat::local_edition(3, .env = testthat::teardown_env())

root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
## A study, with the names of its functions for one dataset from the call to
## simulation() at the end of its file
study_of <- function(name) {
  withr::with_dir(root, {
    file <- file.path("project_1_validation", "studies", paste0(name, ".R"))
    code <- parse(file, keep.source = FALSE)
    call <- code[[length(code)]]
    c(
      SimScheduler::read_study(name),
      generate = as.character(call$generate),
      analyse = as.character(call$analyse)
    )
  })
}

## One dataset of a task: the data, and what the analysis returns
data_of <- function(opened, task) {
  arguments <- opened$arguments[[task]]
  generate <- opened$functions[[opened$generate]]
  do.call(generate, arguments[names(arguments) %in% names(formals(generate))])
}
analysis_of <- function(opened, task, data, method = NULL) {
  arguments <- opened$arguments[[task]]
  arguments$method <- method
  analyse <- opened$functions[[opened$analyse]]
  do.call(
    analyse,
    c(list(data), arguments[names(arguments) %in% names(formals(analyse))])
  )
}

## No fits: no model, and a Bayes factor that is always the same
with_made_up_bayes_factors <- function(functions, log_bf) {
  functions$fit_flatcor <- function(...) NULL
  functions$log_bayes_factor <- function(model_a, model_b) {
    tibble::tibble(log_bf = log_bf, error = 0, divergent = 0)
  }
}
