## =====================================================================
##  flatcor and Stan, for every project: every fit of the studies, through
##  flatcor's brms plug-in, and building the models once. The engine reaches
##  these only through <project>/settings/settings.R.
## =====================================================================

## ---- The priors ----------------------------------------------------------------

## The four priors of flatcor_prior() and the names the results use for them
prior_labels <- c(
  independent_partial_r = "independent flat partial r",
  joint_partial_r = "joint flat partial r",
  flat_r = "flat R",
  flat_r_squared = "flat R-squared"
)

## The shape a of R-squared ~ Beta(a, 1), for k predictors
prior_shape <- function(prior, k) {
  switch(prior,
    joint_partial_r = k / 2,
    flat_r = 1 / 2,
    flat_r_squared = 1,
    stop("No Beta shape for the prior ", prior)
  )
}

## The intercept and sigma: flat and 1/sigma, flatcor's reference_priors(), so
## that only the slopes' prior differs between the methods (JZS and
## Zellner-Siow have these two built in). They are improper, so drawing the
## prior or data from it (project 1's 1a and 2a) needs proper ones. They have no
## numbers from the data, so the Stan code is the same for every dataset.
proper_priors <- function() {
  brms::set_prior("normal(0, 10)", class = "Intercept") +
    brms::set_prior("lognormal(0, 1)", class = "sigma")
}


## ---- One fit ---------------------------------------------------------------------

## The folder of the built models: cmdstanr's programs and BridgeStan's
## libraries. Both are named after the Stan code, so a fit finds its model
## here instead of compiling it.
models_folder <- function() file.path(getwd(), "cache", "flatcor_models")

## One model fitted with flatcor_brm(), without a warning about divergent
## transitions (every study counts them). Attribute "seconds": wall clock.
## `iterations`: per chain, after the warmup. `...`: for brms::brm().
fit_flatcor <- function(formula, data, prior, seed, iterations, warmup = 1000, chains = 4,
                        adapt_delta = 0.95, other_priors = flatcor::reference_priors(), ...) {
  # a folder per fit, deleted afterwards: brms reads the draws into memory but
  # leaves cmdstanr's files, which would fill a worker's disk
  output_folder <- tempfile("flatcor-fit-")
  dir.create(output_folder)
  data_files <- function() list.files(tempdir(), "^standata-.*[.]json$", full.names = TRUE)
  earlier <- data_files()
  on.exit(unlink(c(output_folder, setdiff(data_files(), earlier)), recursive = TRUE))

  started <- proc.time()[["elapsed"]]
  fit <- withr::with_options(
    list(cmdstanr_write_stan_file_dir = models_folder()),
    suppressWarnings(flatcor::flatcor_brm(
      formula, data,
      prior = prior, other_priors = other_priors, backend = "cmdstanr",
      chains = chains, cores = chains, iter = warmup + iterations, warmup = warmup,
      control = list(adapt_delta = adapt_delta), seed = seed, refresh = 0, silent = 2,
      # every digit: near R = 1 the default 6 round a draw to the bound itself
      sig_figs = 18, output_dir = output_folder, ...
    ))
  )
  attr(fit, "seconds") <- proc.time()[["elapsed"]] - started
  fit
}

## The Stan model and data brms makes for flatcor_brm(), without fitting, for
## SBC (project 1's 2a), which samples itself
stan_parts_of <- function(formula, data, prior, other_priors) {
  model <- flatcor::flatcor_brm(
    formula, data,
    prior = prior, other_priors = other_priors, backend = "cmdstanr", empty = TRUE
  )
  list(code = as.character(brms::stancode(model)), data = unclass(brms::standata(model)))
}
stan_model_of <- function(code) {
  cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code, dir = models_folder()))
}


## ---- What a fit holds --------------------------------------------------------------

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


## ---- One Bayes factor ----------------------------------------------------------------

## The Bayes factor of model A over model B, with everything computed on the
## way. Each model's marginal likelihood is estimated on its own, by bridge
## sampling with BridgeStan's log density (standalone-bayes-factor.R, from
## dmk), because the results report its error too. Model B gets seed + 1.
bayes_factor_of <- function(formula_a, formula_b, data, prior, iterations, seed) {
  one_model <- function(formula, seed) {
    fit <- fit_flatcor(formula, data, prior, seed = seed, iterations = iterations)
    started <- proc.time()[["elapsed"]]
    bridge <- bridgesampling::bridge_sampler(
      bridgestan_density(fit, dir = models_folder()),
      seed = seed
    )
    list(
      bridge = bridge,
      error = bridgesampling::error_measures(bridge)$cv,
      sampler = sampler_by_chain(fit),
      summary = summary_of_draws(all_draws_of(fit)),
      seconds_sampling = attr(fit, "seconds"),
      seconds_bridge = proc.time()[["elapsed"]] - started
    )
  }
  models <- list(a = one_model(formula_a, seed), b = one_model(formula_b, seed + 1))
  list(
    log_bf = bayes_factor(models$a$bridge, models$b$bridge, log = TRUE)$bf,
    models = models
  )
}


## ---- Building the models once ----------------------------------------------------------

## Every model the studies use, built before any worker starts (run_all.R), so
## the workers only load them: per prior one with the reference priors and one
## with the proper ones, and the model without predictors; for the Bayes
## factors also BridgeStan's library. The Stan code does not depend on the data
## or the number of predictors, so these are all.
##
## Compiling can make CmdStan rebuild files every model shares (main.o, the TBB
## library), so two compiles at once break each other (seen with 7 workers on
## AWS). Hence a lock: a folder, because creating one is atomic. One older than
## 30 minutes was left by a worker that stopped, and is removed.
##
## Returns what the models were built with. A file of that name marks them as
## built, so other versions build again and the steps that use them rerun.
compile_flatcor_models <- function() {
  version_of <- function(package) {
    description <- utils::packageDescription(package)
    paste(package, description$Version, description$RemoteSha)
  }
  built_with <- digest::digest(c(
    vapply(c("flatcor", "brms", "bridgestan"), version_of, ""),
    cmdstanr::cmdstan_version(),
    # an installation without a commit (a local one): its functions
    lapply(getNamespaceExports("flatcor"), function(f) deparse(getExportedValue("flatcor", f)))
  ))
  folder <- models_folder()
  marker <- file.path(folder, paste0("built-", built_with))
  if (file.exists(marker)) return(built_with)

  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path("cache", "compile.lock")
  repeat {
    if (dir.create(lock, showWarnings = FALSE)) break
    age <- difftime(Sys.time(), file.mtime(lock), units = "mins")
    if (!is.na(age) && age > 30) unlink(lock, recursive = TRUE)
    Sys.sleep(5)
  }
  on.exit(unlink(lock, recursive = TRUE))
  if (file.exists(marker)) return(built_with) # by another worker, while this one waited

  data <- with_stream_of("compile", data.frame(y = rnorm(30), x1 = rnorm(30), x2 = rnorm(30)))
  # a short fit compiles the program; its density builds the library
  build <- function(formula, prior) {
    fit <- fit_flatcor(formula, data, prior, seed = 1, iterations = 100, warmup = 200, chains = 1)
    bridgestan_density(fit, dir = folder)
  }
  build(y ~ 1, "flat_r")
  for (prior in names(prior_labels)) {
    build(y ~ x1 + x2, prior)
    stan_model_of(stan_parts_of(y ~ x1 + x2, data, prior, proper_priors())$code)
  }
  file.create(marker)
  built_with
}
