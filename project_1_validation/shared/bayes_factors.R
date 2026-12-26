## =====================================================================
##  Bayes factors with several methods (studies 1b, 3a and 3b)
##    flatcor's priors          both models are fitted, then bridge sampling
##    JZS and Zellner-Siow      the BayesFactor package's formula, without Stan
## =====================================================================

## The log Bayes factor of model a against model b: a row per method, with its approximate
## Monte Carlo SE (`error`)
bayes_factors <- function(model_a, model_b, data, methods) {
  seeds <- new_seeds(length(methods))
  # a study can ask for several sets of Bayes factors of one dataset: what a fit does to
  # R's generator must not change the seeds of the next set
  rows <- withr::with_preserve_seed(lapply(seq_along(methods), function(i) {
    method <- methods[[i]]
    result <- if (method %in% flatcor_priors) {
      with_bridge_sampling(model_a, model_b, data, method, seeds[[i]])
    } else {
      with_formula(model_a, model_b, data, default_scales[[method]])
    }
    dplyr::bind_cols(tibble::tibble(method, seed = seeds[[i]]), result)
  }))
  dplyr::bind_rows(rows)
}

## Both marginal likelihoods, divided. Bridge sampling needs many more draws than an
## estimate: 10,000 per chain.
with_bridge_sampling <- function(model_a, model_b, data, prior, seed) {
  fit <- function(model, seed) {
    fit_and_clean_up(flatcor_brm(
      model,
      data,
      prior = prior, # flat intercept, 1/sigma: flatcor's reference_priors()
      backend = "cmdstanr",
      chains = 4,
      cores = 4,
      warmup = 1000,
      iter = 11000,
      control = list(adapt_delta = 0.95),
      seed = seed,
      refresh = 0,
      silent = 2,
      sig_figs = 18 # with fewer digits a draw near R = 1 is rounded to the bound
    ))
  }
  fits <- list(fit(model_a, seed), fit(model_b, seed + 1))
  bridges <- list(
    bridge_sampler(bridgestan_density(fits[[1]], dir = models_folder()), seed = seed),
    bridge_sampler(bridgestan_density(fits[[2]], dir = models_folder()), seed = seed + 1)
  )
  errors <- vapply(bridges, function(bridge) bridgesampling::error_measures(bridge)$cv, 1)
  tibble::tibble(
    log_bf = bayes_factor(bridges[[1]], bridges[[2]], log = TRUE)$bf,
    error = sqrt(sum(errors^2)),
    divergent = sum(vapply(fits, divergent_transitions, 1))
  )
}

## Each model against the intercept, from its R-squared, and then divided
with_formula <- function(model_a, model_b, data, scale) {
  against_intercept <- function(model) {
    k <- length(attr(terms(model), "term.labels"))
    if (k == 0) {
      return(list(bf = 0, properror = 0))
    }
    r_squared <- summary(lm(model, data))$r.squared
    BayesFactor::linearReg.R2stat(nrow(data), k, r_squared, rscale = scale, simple = FALSE)
  }
  a <- against_intercept(model_a)
  b <- against_intercept(model_b)
  tibble::tibble(
    log_bf = a$bf - b$bf,
    error = sqrt(a$properror^2 + b$properror^2),
    divergent = 0
  )
}
