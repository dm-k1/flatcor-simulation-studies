## =====================================================================
##  A Bayes factor from two models that the same method made (studies 1b, 3a and 3b).
##  The methods: methods.R
## =====================================================================

source("project_1_validation/shared/standalone-bayes-factor.R", local = TRUE) # BridgeStan's density

## The log Bayes factor of model a against model b, with its approximate Monte Carlo SE
## (`error`): one row
log_bayes_factor <- function(model_a, model_b) {
  # both are made before the bridge sampling, so the order of the seeds is clear
  force(model_a)
  force(model_b)
  evidence <- if (inherits(model_a, "brmsfit")) marginal_likelihood else against_intercept
  a <- evidence(model_a)
  b <- evidence(model_b)
  tibble::tibble(
    log_bf = a$log - b$log,
    error = sqrt(a$error^2 + b$error^2),
    divergent = a$divergent + b$divergent
  )
}

## With bridge sampling, for a model fitted with Stan
marginal_likelihood <- function(fit) {
  density <- bridgestan_density(fit, dir = models_folder())
  bridge <- bridgesampling::bridge_sampler(density, seed = new_seed())
  list(
    log = bridge$logml,
    error = bridgesampling::error_measures(bridge)$cv,
    divergent = divergent_transitions(fit)
  )
}

## BayesFactor gives the Bayes factor against the model without predictors (NULL)
against_intercept <- function(model) {
  if (is.null(model)) {
    return(list(log = 0, error = 0, divergent = 0))
  }
  result <- BayesFactor::extractBF(model, logbf = TRUE)
  list(log = result$bf, error = result$error, divergent = 0)
}
