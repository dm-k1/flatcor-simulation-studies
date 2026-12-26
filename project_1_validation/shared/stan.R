## =====================================================================
##  Around the fits: where compiled models are kept, cleaning up, and what is
##  kept of a fit. The fits themselves are in bayes_factors.R, and in 1a, 2a and 2b.
## =====================================================================

## For the intercept and sigma, where the prior itself is drawn from (1a, 2a):
## flatcor's own, flat and 1/sigma, cannot be
proper_priors <- function() {
  brms::set_prior("normal(0, 10)", class = "Intercept") +
    brms::set_prior("lognormal(0, 1)", class = "sigma")
}

## Stan draws outside R, so each fit gets a seed drawn in R. The scheduler starts R's
## generator for every dataset, so these are the same when a dataset is run again. Draw
## them all before the first fit: what a fit does to R's generator does not matter then.
new_seeds <- function(how_many) sample.int(1e9, how_many)

## CmdStan's programs and BridgeStan's libraries, named after their Stan code
## (models/compile.R makes them)
models_folder <- function() file.path(getwd(), "cache", "flatcor_models")

## Runs a fit with the compiled models above, and deletes the files CmdStan
## leaves, which would fill a worker's disk. Without the warning about divergent
## transitions: divergent_transitions() counts them.
fit_and_clean_up <- function(fit) {
  dir.create(models_folder(), recursive = TRUE, showWarnings = FALSE)
  output <- tempfile("fit-")
  dir.create(output)
  data_files <- function() list.files(tempdir(), "^standata-.*[.]json$", full.names = TRUE)
  earlier <- data_files()
  on.exit(unlink(c(output, setdiff(data_files(), earlier)), recursive = TRUE))
  withr::with_options(
    list(cmdstanr_write_stan_file_dir = models_folder(), cmdstanr_output_dir = output),
    suppressWarnings(fit)
  )
}

## On Linux every model loads CmdStan's TBB library when it starts, and a compile
## can rebuild that file under a running model. The workers get a copy.
use_own_tbb <- function() {
  if (Sys.info()[["sysname"]] != "Linux") {
    return(invisible())
  }
  copy <- file.path(getwd(), "cache", "tbb")
  dir.create(copy, recursive = TRUE, showWarnings = FALSE)
  tbb <- file.path(cmdstanr::cmdstan_path(), "stan", "lib", "stan_math", "lib", "tbb")
  file.copy(list.files(tbb, "^libtbb.*[.]so[.]2$", full.names = TRUE), copy, overwrite = TRUE)
  before <- Sys.getenv("LD_LIBRARY_PATH")
  if (!startsWith(before, copy)) {
    Sys.setenv(LD_LIBRARY_PATH = paste(c(copy, before[nzchar(before)]), collapse = ":"))
  }
}


## ---- What is kept of a fit -------------------------------------------------------------

## The number of divergent transitions, over all chains
divergent_transitions <- function(fit) {
  per_chain <- rstan::get_sampler_params(fit$fit, inc_warmup = FALSE)
  sum(vapply(per_chain, function(chain) sum(chain[, "divergent__"]), 1))
}

## R-squared of each draw: f^2 / (1 + f^2), with f^2 = b' Sigma b / sigma^2.
## `slopes`: a row per draw
r_squared_of <- function(slopes, sigma, covariance) {
  f_squared <- rowSums((slopes %*% covariance) * slopes) / sigma^2
  f_squared / (1 + f_squared)
}

## R-squared of each draw of a fit (NULL without predictors)
r_squared_draws <- function(fit) {
  predictors <- brms::standata(fit)$X[, -1, drop = FALSE] # without the intercept
  if (ncol(predictors) == 0) {
    return(NULL)
  }
  draws <- posterior::as_draws_matrix(fit)
  slopes <- unclass(draws)[, paste0("b_", colnames(predictors)), drop = FALSE]
  centred <- scale(predictors, scale = FALSE)
  r_squared_of(slopes, as.vector(draws[, "sigma"]), crossprod(centred) / nrow(centred))
}

## All draws of a fit, with R-squared
all_draws_of <- function(fit) {
  draws <- posterior::as_draws_array(fit)
  r_squared <- r_squared_draws(fit)
  if (is.null(r_squared)) {
    return(draws)
  }
  posterior::bind_draws(
    draws,
    posterior::as_draws_array(array(
      r_squared,
      dim = c(posterior::niterations(draws), posterior::nchains(draws), 1),
      dimnames = list(NULL, NULL, "R_squared")
    ))
  )
}
