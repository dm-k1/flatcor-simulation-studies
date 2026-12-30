## =====================================================================
##  The Stan models of this project, and compiling them
##
##  The .stan files here are what brms writes for flatcor's priors. The number
##  of predictors and the data are not part of a model, so there are only nine:
##    intercept_only     the model without predictors
##    <prior>            flat intercept and 1/sigma, for Bayes factors and
##                       estimates
##    <prior>-proper     proper_priors() instead, to draw from the prior (1a,
##                       2a)
##
##  compile_models()     once per computer, before a run: CmdStan's program of
##                       each model and, for Bayes factors, BridgeStan's
##                       library. They end up in cache/, because they only work
##                       on the kind of computer (and CmdStan version) that
##                       built them
##  write_stan_files()   after a new version of flatcor or brms: writes the
##                       files again. A test compares them with what brms writes
##                       now
## =====================================================================
compile_models <- function() {
  tools <- model_tools()
  folder <- tools$models_folder()
  tools$use_own_tbb()
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  # one after the other: a compile can rebuild files that all models share
  for (file in stan_files()) {
    code <- read_stan(file)
    cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code, dir = folder))
    if (!endsWith(file, "-proper.stan")) {
      tools$bridgestan_build_library(code, folder)
    }
  }
}

stan_files <- function() Sys.glob("project_1_validation/models/*.stan")

read_stan <- function(file) readChar(file, file.size(file), useBytes = TRUE)

## The Stan code of every model as flatcor and brms write it now
stan_code_now <- function() {
  data <- data.frame(y = c(1, 2, 4, 3), x1 = c(1, 3, 2, 5))
  code <- function(formula, prior, other_priors) {
    as.character(brms::stancode(flatcor::flatcor_brm(
      formula,
      data,
      prior = prior,
      other_priors = other_priors,
      backend = "cmdstanr",
      empty = TRUE
    )))
  }
  priors <- c(
    "independent_partial_r",
    "joint_partial_r",
    "flat_r",
    "flat_r_squared"
  )
  names(priors) <- priors
  flat <- lapply(priors, function(prior) {
    code(y ~ x1, prior, flatcor::reference_priors())
  })
  proper <- lapply(priors, function(prior) {
    code(y ~ x1, prior, model_tools()$proper_priors())
  })
  names(proper) <- paste0(priors, "-proper")
  c(
    list(intercept_only = code(y ~ 1, "flat_r", flatcor::reference_priors())),
    flat,
    proper
  )
}

write_stan_files <- function() {
  code <- stan_code_now()
  for (name in names(code)) {
    cat(
      code[[name]],
      file = file.path("project_1_validation", "models", paste0(name, ".stan"))
    )
  }
}

## The studies' own functions, kept out of the global environment
model_tools <- function() {
  tools <- new.env(parent = globalenv())
  sys.source("project_1_validation/shared/stan.R", tools)
  sys.source("project_1_validation/shared/standalone-dmk-bayes-factor.R", tools)
  tools
}
