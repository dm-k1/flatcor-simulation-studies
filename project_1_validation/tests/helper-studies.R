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

## No fits either, but the tests can see what was asked for. A model is a list
## of its formula, data, prior and other settings. A Bayes factor says which two
## models it got, and its value is the sum of their data, so it shows which data
## they had
asked_for <- function(formula, data, prior = NULL, ...) {
  list(formula = formula, data = data, prior = prior, settings = list(...))
}
with_recorded_models <- function(functions) {
  functions$fit_flatcor <- asked_for
  functions$log_bayes_factor <- function(model_a, model_b) {
    stopifnot(identical(model_a$data, model_b$data))
    tibble::tibble(
      log_bf = sum(model_a$data),
      compared = paste(
        deparse1(model_a$formula),
        "against",
        deparse1(model_b$formula)
      ),
      priors = toString(c(model_a$prior, model_b$prior)),
      settings = list(list(model_a$settings, model_b$settings)),
      error = 0,
      divergent = 0
    )
  }
}
