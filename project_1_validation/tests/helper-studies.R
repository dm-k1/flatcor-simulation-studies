## For the tests of the studies: they run in the project's folder, and without
## fits

## The current rules of testthat: a tolerance is a share of the expected number.
## But below the tolerance itself it is still absolute, so compare small numbers
## as a ratio, with 1
testthat::local_edition(3, .env = testthat::teardown_env())

library(flatcor) # the functions of shared/ use it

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

## The functions of shared/, that several studies use. New ones every time, so a
## test can replace one
shared_functions <- function() {
  shared <- new.env(parent = globalenv())
  withr::with_dir(root, {
    for (file in c("data.R", "stan.R", "methods.R", "bayes_factors.R")) {
      sys.source(file.path("project_1_validation", "shared", file), shared)
    }
  })
  shared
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

## These draws instead of a fit, with 7 as its seed and 2 divergent transitions.
## The model that was asked for is kept as `asked_model`
with_made_up_draws <- function(functions, draws) {
  functions$fit_flatcor <- function(...) {
    functions$asked_model <- asked_for(...)
    structure(list(), seed = 7)
  }
  functions$draws_with_r_squared <- function(fit) {
    posterior::as_draws(draws)
  }
  functions$divergent_transitions <- function(fit) 2
}

## A matrix with a row per draw, as the draws of so many chains, one after the
## other
in_chains <- function(draws, chains) {
  posterior::as_draws_array(array(
    draws,
    dim = c(nrow(draws) / chains, chains, ncol(draws)),
    dimnames = list(NULL, NULL, colnames(draws))
  ))
}
