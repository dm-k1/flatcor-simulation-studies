## =====================================================================
##  Fitting flatcor's models with Stan, where the compiled models are kept, and
##  what is taken from a fit
## =====================================================================

## For the intercept and sigma, where the prior itself is drawn from (1a, 2a):
## flatcor's own, flat and 1/sigma, cannot be
proper_priors <- function() {
  brms::set_prior("normal(0, 10)", class = "Intercept") +
    brms::set_prior("lognormal(0, 1)", class = "sigma")
}

## Stan draws outside R, so each fit gets a seed drawn in R. The scheduler
## starts R's generator for every dataset, so it is the same when a dataset is
## run again.
new_seed <- function() sample.int(1e9, 1)

## CmdStan's programs and BridgeStan's libraries, named after their Stan code
## (models/compile.R makes them)
models_folder <- function() file.path(getwd(), "cache", "flatcor_models")

## flatcor's model, with the settings that are the same everywhere. `iter` is
## per chain, with the 1,000 for warmup: bridge sampling needs 10,000 draws,
## estimates fewer. It uses the compiled models above, and deletes the files
## CmdStan leaves, which would fill a worker's disk. Without the warning about
## divergent transitions: divergent_transitions() counts them. The seed goes
## along with the fit, as attr(fit, "seed"), so the studies can save it.
fit_flatcor <- function(
  formula,
  data,
  prior,
  # flatcor's own: a flat intercept and 1/sigma
  other_priors = reference_priors(),
  chains = 4,
  iter = 11000,
  adapt_delta = 0.95,
  seed = new_seed(),
  ...
) {
  force(seed) # drawn before anything else
  dir.create(models_folder(), recursive = TRUE, showWarnings = FALSE)
  output <- tempfile("fit-")
  dir.create(output)
  data_files <- function() {
    list.files(tempdir(), "^standata-.*[.]json$", full.names = TRUE)
  }
  earlier <- data_files()
  on.exit(unlink(c(output, setdiff(data_files(), earlier)), recursive = TRUE))
  withr::local_options(
    cmdstanr_write_stan_file_dir = models_folder(),
    cmdstanr_output_dir = output
  )
  # what a fit does to R's generator must not change the seed of the next one
  fit <- withr::with_preserve_seed(suppressWarnings(flatcor_brm(
    formula,
    data,
    prior = prior,
    other_priors = other_priors,
    backend = "cmdstanr",
    chains = chains,
    # in a run: `cores_per_worker` in run.R
    cores = min(chains, getOption("mc.cores", 1)),
    warmup = 1000,
    iter = iter,
    control = list(adapt_delta = adapt_delta),
    seed = seed,
    refresh = 0,
    silent = 2,
    sig_figs = 18, # with fewer digits a draw near R = 1 is rounded to the bound
    ...
  )))
  attr(fit, "seed") <- seed
  fit
}

## On Linux every model loads CmdStan's TBB library when it starts, and a
## compile can rebuild that file under a running model. The workers get a copy.
use_own_tbb <- function() {
  if (Sys.info()[["sysname"]] != "Linux") {
    return(invisible())
  }
  copy <- file.path(getwd(), "cache", "tbb")
  dir.create(copy, recursive = TRUE, showWarnings = FALSE)
  tbb <- file.path(
    cmdstanr::cmdstan_path(),
    "stan",
    "lib",
    "stan_math",
    "lib",
    "tbb"
  )
  file.copy(
    list.files(tbb, "^libtbb.*[.]so[.]2$", full.names = TRUE),
    copy,
    overwrite = TRUE
  )
  before <- Sys.getenv("LD_LIBRARY_PATH")
  if (!startsWith(before, copy)) {
    Sys.setenv(
      LD_LIBRARY_PATH = paste(c(copy, before[nzchar(before)]), collapse = ":")
    )
  }
}


## ---- What is taken from a fit -----------------------------------------------

## The number of divergent transitions, over all chains
divergent_transitions <- function(fit) {
  per_chain <- rstan::get_sampler_params(fit$fit, inc_warmup = FALSE)
  sum(vapply(per_chain, function(chain) sum(chain[, "divergent__"]), 1))
}

## All draws of a fit, with R-squared: f^2 / (1 + f^2), with f^2 = b' Sigma b /
## sigma^2
draws_with_r_squared <- function(fit) {
  draws <- posterior::as_draws_array(fit)
  values <- unclass(posterior::as_draws_matrix(draws))
  x <- brms::standata(fit)$X[, -1, drop = FALSE] # without the intercept
  slopes <- values[, paste0("b_", colnames(x)), drop = FALSE]
  f_squared <- rowSums((slopes %*% covariance_of(x)) * slopes) /
    values[, "sigma"]^2
  posterior::bind_draws(
    draws,
    posterior::as_draws_array(array(
      f_squared / (1 + f_squared),
      dim = c(posterior::niterations(draws), posterior::nchains(draws), 1),
      dimnames = list(NULL, NULL, "R_squared")
    ))
  )
}
