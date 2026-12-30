# ---
# repo: dm-k1/dmk
# file: standalone-dmk-bayes-factor.R
# version: 0.8.0
# last-updated: 2026-12-29
# license: https://www.gnu.org/licenses/old-licenses/gpl-2.0.html
# imports: [bridgesampling, bridgestan, brms, callr, cli, jsonlite, posterior, rlang, tools, utils]
# ---
#
# bayes_factor() and bridge_sampler_fit() are bayes_factor.brmsfit() and
# bridge_sampler.brmsfit() from brms 2.23.0, Copyright (c) Paul-Christian
# Buerkner. Changed 2026-12-22: the `density` argument, and bayes_factor()
# passes on anything that is not a brms fit.
# Changes and the rest of the file Copyright (c) 2026 D.M. Kloppenburg.
# GPL-2, like brms: keep these notices in copies, and copies stay under GPL-2.
#
# Copy into a project with
# usethis::use_standalone("dm-k1/dmk", "dmk-bayes-factor"), or download the file
# into a script folder and source() it. Only bridgestan_density() needs
# bridgestan, which is not on CRAN:
# install.packages("bridgestan", repos = "https://r-multiverse.r-universe.dev")
#
# How to use it, with two models from brms::brm():
#
#   fit_a <- brm(y ~ x1 + x2, data, iter = 11000, warmup = 1000)
#   fit_b <- brm(y ~ x1,      data, iter = 11000, warmup = 1000)
#
#   bayes_factor(fit_a, fit_b)                                # as brms
#   bayes_factor(fit_a, fit_b, density = bridgestan_density)  # faster
#
# It takes the place of brms::bayes_factor(), so load brms first. The brms one
# does not know `density` and ignores it without a warning.
#
# To compare one fit with several others, calculate its part once:
#
#   bridge_a <- bridgesampling::bridge_sampler(bridgestan_density(fit_a))
#   bridge_b <- bridgesampling::bridge_sampler(bridgestan_density(fit_b))
#   bridge_c <- bridgesampling::bridge_sampler(bridgestan_density(fit_c))
#   bayes_factor(bridge_a, bridge_b)
#   bayes_factor(bridge_a, bridge_c)
#
# The marginal likelihood is one number per model: how well it, prior
# included, predicted the data. A Bayes factor is the ratio of two of them.
# Bridge sampling calculates it from the draws and the log density of the
# model. brms::bayes_factor() always gets the density from rstan, which
# compiles a model from cmdstanr again. Here `density` chooses where it comes
# from:
#
#   NULL                (default) rstan, exactly as brms does it
#   bridgestan_density  BridgeStan, built once per Stan code
#   your own function   takes the fit and returns an object that has a
#                       bridgesampling::bridge_sampler() method
#
# In a package, add this line to NAMESPACE if you call
# bridgesampling::bridge_sampler(bridgestan_density(fit)) from outside it:
# S3method(bridgesampling::bridge_sampler, dmk_bridgestan_density)
#
# ## Changelog
#
# 2026-12-29:
# * bayes_factor() asks for brms and bridgesampling when they are not installed.
# * Other names for the internal functions of part 2, and an error when the
#   built file cannot be written.
#
# 2026-12-22:
# * First release: bayes_factor() with a `density` argument, and
#   bridgestan_density().
#
# nocov start

# Part 1: from brms, with the `density` argument -------------------------------
#
# The code of brms. What is new is marked with "new:". brms:::name is a
# function that brms does not export, so a new brms version can change it.

# bayes_factor.brmsfit() of brms
# new: the argument `density`, passed on to bridge_sampler_fit()
bayes_factor <- function(x1, x2, log = FALSE, density = NULL, ...) {
  # new: ask for the packages, instead of an error about a missing namespace
  rlang::check_installed(
    c("bridgesampling", "brms"),
    "to calculate a Bayes factor."
  )
  model_name_1 <- brms:::deparse0(substitute(x1))
  model_name_2 <- brms:::deparse0(substitute(x2))
  if (inherits(x1, "brmsfit")) {
    brms:::match_response(list(x1, x2))
    bridge1 <- bridge_sampler_fit(x1, density = density, ...)
    bridge2 <- bridge_sampler_fit(x2, density = density, ...)
    out <- bridgesampling::bayes_factor(bridge1, bridge2, log = log)
  } else {
    # new: results of bridge sampling, and whatever else bridgesampling takes
    out <- bridgesampling::bayes_factor(x1, x2, log = log, ...)
  }
  attr(out, "model_names") <- c(model_name_1, model_name_2)
  out
}

# bridge_sampler.brmsfit() of brms
# new: the argument `density`
bridge_sampler_fit <- function(
  samples,
  recompile = FALSE,
  density = NULL,
  ...
) {
  out <- brms:::get_criterion(samples, "marglik")
  if (inherits(out, "bridge") && !is.na(out$logml)) {
    # return precomputed criterion
    return(out)
  }
  samples <- brms::restructure(samples)
  if (samples$version$brms <= "1.8.0") {
    brms:::stop2(
      "Models fitted with brms 1.8.0 or lower are not ",
      "usable in method 'bridge_sampler'."
    )
  }
  if (!brms:::is_normalized(samples$model)) {
    brms:::stop2(
      "The Stan model has to be normalized to be ",
      "usable in method 'bridge_sampler'."
    )
  }
  # new: use the density that was asked for, instead of rstan
  if (!is.null(density)) {
    return(bridgesampling::bridge_sampler(density(samples), ...))
  }
  # otherwise bridge_sampler may fail in a new R session or on another machine
  samples <- brms:::update_misc_env(samples, recompile = recompile)
  out <- try(bridgesampling::bridge_sampler(samples$fit, ...))
  if (brms:::is_try_error(out)) {
    brms:::stop2(
      "Bridgesampling failed. Perhaps you did not set ",
      "'save_pars = save_pars(all = TRUE)' when fitting your model? ",
      "If you are running bridge sampling on another machine than the one ",
      "used to fit the model, you may need to set recompile = TRUE."
    )
  }
  out
}

# Part 2: a density from BridgeStan --------------------------------------------
#
# Not from brms. One function to give to `density`, and what it needs.

# What bridge sampling needs from a fit: its log density and its draws. An
# object of its own class, so bridgesampling::bridge_sampler() takes it like
# it takes a fit from rstan or cmdstanr.
bridgestan_density <- function(
  fit,
  dir = getOption("dmk.bridgestan_dir", tools::R_user_dir("dmk", "cache"))
) {
  if (!inherits(fit, "brmsfit")) {
    cli::cli_abort("{.arg fit} must be a model from {.fn brms::brm}.")
  }
  rlang::check_installed(
    c("bridgesampling", "bridgestan", "callr", "jsonlite", "posterior"),
    "to calculate a marginal likelihood with BridgeStan."
  )
  stan_code <- as.character(brms::stancode(fit))
  stan_data <- brms::standata(fit)
  if (stan_data$prior_only == 1) {
    cli::cli_abort(
      "A fit with {.code sample_prior = \"only\"} has not seen the data, so it
      has no marginal likelihood."
    )
  }
  if (grepl("_lup[dm]f", stan_code)) {
    cli::cli_abort(
      "A fit with {.code normalize = FALSE} leaves out constants the marginal
      likelihood needs."
    )
  }
  structure(
    list(
      library = bridgestan_build_library(stan_code, dir),
      data = jsonlite::toJSON(
        unclass(stan_data),
        auto_unbox = TRUE,
        digits = NA
      ),
      draws = bridgestan_name_draws(fit)
    ),
    class = "dmk_bridgestan_density"
  )
}

# `...` goes to bridgesampling: method, repetitions, cores, maxiter, ...
bridge_sampler.dmk_bridgestan_density <- function(
  samples,
  ...,
  seed = sample.int(.Machine$integer.max, 1),
  silent = TRUE
) {
  data_file <- tempfile(fileext = ".json")
  on.exit(unlink(data_file))
  writeLines(samples$data, data_file)
  # in an R process of its own: BridgeStan can crash in one where brms has
  # loaded rstan
  result <- callr::r(
    bridgestan_run_sampler,
    list(
      library = samples$library,
      data_file = data_file,
      draws = samples$draws,
      seed = seed,
      settings = list(..., silent = silent)
    )
  )
  if (is.character(result)) {
    cli::cli_abort(result)
  }
  result
}

# The draws, with the names BridgeStan uses: z.1 for z[1]. brms gives some
# parameters other names (b[1] becomes b_wt), but the fit remembers Stan's,
# in the same order.
bridgestan_name_draws <- function(fit) {
  draws <- unclass(posterior::as_draws_matrix(fit$fit))
  dims <- fit$fit@sim$dims_oi[fit$fit@sim$pars_oi]
  names <- lapply(names(dims), function(name) {
    if (length(dims[[name]]) == 0) {
      return(name)
    }
    index <- expand.grid(lapply(dims[[name]], seq_len))
    if (nrow(index) > 0) {
      paste(name, do.call(paste, c(index, sep = ".")), sep = ".")
    }
  })
  stopifnot(length(unlist(names)) == ncol(draws))
  colnames(draws) <- unlist(names)
  draws
}

# The result of bridgesampling, or a text that says why there is none. Runs
# in its own R process, so it can only use what it is given and `::`.
bridgestan_run_sampler <- function(library, data_file, draws, seed, settings) {
  set.seed(seed)
  model <- bridgestan::StanModel$new(
    library,
    data_file,
    seed = 1,
    warn = FALSE
  )

  parameters <- model$param_names()
  if (!all(parameters %in% colnames(draws))) {
    return(
      "The fit did not keep all parameters. Use {.code brm(..., save_pars = save_pars(all = TRUE))}."
    )
  }
  # a row per draw, also when there is only one parameter
  unconstrained <- matrix(
    apply(draws[, parameters, drop = FALSE], 1, model$param_unconstrain),
    nrow = nrow(draws),
    byrow = TRUE,
    dimnames = list(NULL, model$param_unc_names())
  )

  # CmdStan saves 8 digits by default, so a draw next to a bound can be saved as
  # the bound itself, which is infinite here. Leave those few draws out.
  usable <- rowSums(!is.finite(unconstrained)) == 0
  if (mean(usable) < 0.999) {
    return(
      "Too many draws were rounded to a bound. Fit with more digits: {.code brm(..., sig_figs = 18)}."
    )
  }
  unconstrained <- unconstrained[usable, , drop = FALSE]
  no_bound <- rep(Inf, ncol(unconstrained))
  names(no_bound) <- colnames(unconstrained)

  arguments <- list(
    unconstrained,
    data = model,
    # nolint next: object_name_linter. bridgesampling passes s.row by name.
    log_posterior = function(s.row, data) {
      tryCatch(
        data$log_density(as.numeric(s.row), propto = FALSE, jacobian = TRUE),
        error = function(e) -Inf
      )
    },
    lb = -no_bound,
    ub = no_bound
  )
  do.call(bridgesampling::bridge_sampler, c(arguments, settings))
}

# BridgeStan's library for this Stan code, built the first time it is needed.
# The file name comes from the code, so other code gets another library. The
# file gets its name only once it is complete, so a process that sees it can
# use it, and only processes that still need to build wait for each other.
bridgestan_build_library <- function(stan_code, dir) {
  version <- utils::packageVersion("bridgestan")
  folder <- file.path(dir, paste0("bridgestan-", version))
  library <- file.path(folder, paste0(rlang::hash(stan_code), "_model.so"))
  if (file.exists(library)) {
    return(library)
  }

  build_dir <- tempfile("bridgestan-")
  dir.create(build_dir)
  on.exit(unlink(build_dir, recursive = TRUE))
  stan_file <- file.path(build_dir, "density.stan")
  writeLines(stan_code, stan_file)
  bridgestan_with_lock(folder, {
    if (!file.exists(library)) {
      cli::cli_inform("Building the log density for this Stan code (once).")
      built <- callr::r(
        function(file) bridgestan::compile_model(file),
        list(stan_file),
        env = c(
          callr::rcmd_safe_env(),
          BRIDGESTAN = bridgestan_find_source(),
          TMPDIR = tempdir()
        )
      )
      incomplete <- paste0(library, ".incomplete")
      if (
        !file.copy(built, incomplete, overwrite = TRUE) ||
          !file.rename(incomplete, library)
      ) {
        cli::cli_abort("Could not write {.file {library}}.")
      }
    }
  })
  library
}

# Run `code` while holding a lock on `folder`, so R processes that start at
# the same time build one after another. The lock is a folder, because
# creating one either succeeds or fails. One older than 30 minutes is left
# over from a process that stopped, and is removed.
bridgestan_with_lock <- function(folder, code) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(folder)) {
    cli::cli_abort("Could not create the folder {.file {folder}}.")
  }
  lock <- file.path(folder, "build.lock")
  while (!dir.create(lock, showWarnings = FALSE)) {
    age <- difftime(Sys.time(), file.mtime(lock), units = "mins")
    if (!is.na(age) && age > 30) {
      unlink(lock, recursive = TRUE)
    }
    Sys.sleep(1)
  }
  on.exit(unlink(lock, recursive = TRUE))
  code
}

# BridgeStan's source folder. The packaged bridgestan can look for it in the
# home folder of the machine it was built on, so look in the user's own.
# "" leaves it to bridgestan, which then downloads it.
bridgestan_find_source <- function() {
  version <- as.character(utils::packageVersion("bridgestan"))
  own <- path.expand(
    file.path("~", ".bridgestan", paste0("bridgestan-", version))
  )
  Sys.getenv("BRIDGESTAN", unset = if (dir.exists(own)) own else "")
}

# nocov end
