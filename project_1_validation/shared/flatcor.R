## =====================================================================
##  flatcor as a user would call it: a fit, and a Bayes factor from two fits
##  (studies 1b, 2b, 3a and 3b). 1a and 2a draw from the prior itself, which takes
##  other settings, so they have a fit_model() of their own.
## =====================================================================

flatcor_priors <- c("independent_partial_r", "joint_partial_r", "flat_r", "flat_r_squared")

## Fit both models, get both marginal likelihoods, and divide them: the log Bayes
## factor of model a against model b. For bridge sampling, ten times the draws
## (per chain) of those for estimation.
bayes_factor_of <- function(model_a, model_b, data, prior, seed, draws = 10000) {
  fit_a <- fit_model(model_a, data, prior, seed, draws)
  fit_b <- fit_model(model_b, data, prior, seed + 1, draws)
  bridge_a <- bridge_sampler(bridgestan_density(fit_a, dir = models_folder()), seed = seed)
  bridge_b <- bridge_sampler(bridgestan_density(fit_b, dir = models_folder()), seed = seed + 1)
  log_bf <- bayes_factor(bridge_a, bridge_b, log = TRUE)$bf
  result_row(fit_a, fit_b, bridge_a, bridge_b, log_bf)
}

fit_model <- function(formula, data, prior, seed, draws) {
  clean_fit(flatcor_brm(
    formula, data,
    prior = prior, # flat intercept, 1/sigma: flatcor's reference_priors()
    backend = "cmdstanr", chains = 4, cores = 4, warmup = 1000, iter = 1000 + draws,
    control = list(adapt_delta = 0.95), seed = seed, refresh = 0, silent = 2,
    sig_figs = 18 # with fewer digits a draw near R = 1 is rounded to the bound
  ))
}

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
