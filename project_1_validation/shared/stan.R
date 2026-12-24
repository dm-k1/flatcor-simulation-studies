## =====================================================================
##  Around the fits: where compiled models are kept, cleaning up, and what is
##  kept of a fit. The fits themselves are in the studies.
## =====================================================================

## CmdStan's programs and BridgeStan's libraries, named after their Stan code
models_folder <- function() file.path(getwd(), "cache", "flatcor_models")

## Runs a fit with the compiled models above, and deletes the files CmdStan
## leaves, which would fill a worker's disk. Without the warning about divergent
## transitions: result_row() counts them.
clean_fit <- function(fit) {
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

## Before the workers start: compiling can make CmdStan rebuild files that all
## models share, so two compiles at once break each other. A short fit compiles
## the program, its density BridgeStan's library. `fit_model(formula, data,
## prior, seed)`: the study's own. The Stan code depends on the prior and on
## whether there are predictors, not on their number or the data.
compile_models <- function(fit_model, priors) {
  if (length(priors) == 0) return(invisible())
  use_own_tbb()
  dir.create(models_folder(), recursive = TRUE, showWarnings = FALSE)
  data <- with_stream_of("compile", data.frame(y = rnorm(30), x1 = rnorm(30), x2 = rnorm(30)))
  build <- function(formula, prior) {
    bridgestan_density(fit_model(formula, data, prior, seed = 1), dir = models_folder())
  }
  build(y ~ 1, priors[1])
  for (prior in unique(priors)) build(y ~ x1 + x2, prior)
}

## On Linux every model loads CmdStan's TBB library when it starts, and a compile
## can rebuild that file under a running model. The workers get a copy.
use_own_tbb <- function() {
  if (Sys.info()[["sysname"]] != "Linux") return(invisible())
  copy <- file.path(getwd(), "cache", "tbb")
  dir.create(copy, recursive = TRUE, showWarnings = FALSE)
  tbb <- file.path(cmdstanr::cmdstan_path(), "stan", "lib", "stan_math", "lib", "tbb")
  file.copy(list.files(tbb, "^libtbb.*[.]so[.]2$", full.names = TRUE), copy, overwrite = TRUE)
  before <- Sys.getenv("LD_LIBRARY_PATH")
  if (!startsWith(before, copy)) {
    Sys.setenv(LD_LIBRARY_PATH = paste(c(copy, before[nzchar(before)]), collapse = ":"))
  }
}


## ---- What is kept of a Bayes factor -----------------------------------------------------

## One row: the log Bayes factor of model a against model b, its approximate
## Monte Carlo SE (`error`), and per model what it was made from. `variables` and
## `chains` hold tables: every variable's summary, and the sampler per chain.
result_row <- function(fit_a, fit_b, bridge_a, bridge_b, log_bf) {
  a <- model_row(fit_a, bridge_a)
  b <- model_row(fit_b, bridge_b)
  both <- function(table) {
    list(rbind(cbind(model = "a", a[[table]][[1]]), cbind(model = "b", b[[table]][[1]])))
  }
  tables <- c("variables", "chains")
  dplyr::bind_cols(
    log_bf = log_bf, error = sqrt(a$error^2 + b$error^2), divergent = a$divergent + b$divergent,
    dplyr::rename_with(a[setdiff(names(a), tables)], ~ paste0(.x, "_a")),
    dplyr::rename_with(b[setdiff(names(b), tables)], ~ paste0(.x, "_b")),
    tibble::tibble(variables = both("variables"), chains = both("chains"))
  )
}

model_row <- function(fit, bridge) {
  chains <- sampler_by_chain(fit)
  tibble::tibble(
    k = ncol(brms::standata(fit)$X) - 1L,
    r_squared = summary(lm(formula(fit)$formula, fit$data))$r.squared,
    log_ml = bridge$logml, error = bridgesampling::error_measures(bridge)$cv,
    divergent = sum(chains$divergent), bridge_iterations = bridge$niter,
    variables = list(summary_of_draws(all_draws_of(fit))), chains = list(chains)
  )
}

## The sampler per chain
sampler_by_chain <- function(fit) {
  per_chain <- rstan::get_sampler_params(fit$fit, inc_warmup = FALSE)
  times <- rstan::get_elapsed_time(fit$fit)
  max_treedepth <- 10L # Stan's default
  data.frame(
    chain = seq_along(per_chain),
    divergent = vapply(per_chain, function(x) as.integer(sum(x[, "divergent__"])), 1L),
    max_treedepth_hits = vapply(per_chain, function(x) {
      sum(x[, "treedepth__"] >= max_treedepth)
    }, 1L),
    max_treedepth = max_treedepth,
    ebfmi = unname(rstan::get_bfmi(fit$fit)),
    step_size = vapply(per_chain, function(x) x[[1, "stepsize__"]], 1),
    mean_leapfrog_steps = vapply(per_chain, function(x) mean(x[, "n_leapfrog__"]), 1),
    warmup_seconds = unname(times[, "warmup"]),
    sampling_seconds = unname(times[, "sample"])
  )
}

## The summary of every variable
summary_of_draws <- function(draws) {
  as.data.frame(posterior::summarise_draws(
    posterior::as_draws(draws),
    "mean", "median", "sd", "mad",
    ~ posterior::quantile2(.x, probs = c(0.025, 0.05, 0.95, 0.975)),
    "rhat", "ess_bulk", "ess_tail"
  ))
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
  if (ncol(predictors) == 0) return(NULL)
  draws <- posterior::as_draws_matrix(fit)
  slopes <- unclass(draws)[, paste0("b_", colnames(predictors)), drop = FALSE]
  centred <- scale(predictors, scale = FALSE)
  r_squared_of(slopes, as.vector(draws[, "sigma"]), crossprod(centred) / nrow(centred))
}

## All draws of a fit, with R-squared
all_draws_of <- function(fit) {
  draws <- posterior::as_draws_array(fit)
  r_squared <- r_squared_draws(fit)
  if (is.null(r_squared)) return(draws)
  posterior::bind_draws(draws, posterior::as_draws_array(array(
    r_squared,
    dim = c(posterior::niterations(draws), posterior::nchains(draws), 1),
    dimnames = list(NULL, NULL, "R_squared")
  )))
}
