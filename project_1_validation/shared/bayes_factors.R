## =====================================================================
##  A Bayes factor from two models that the same method made (studies 1b, 3a and
##  3b). The methods: methods.R
## =====================================================================

source(
  "project_1_validation/shared/standalone-dmk-bayes-factor.R",
  local = TRUE
) # BridgeStan's density

## The log Bayes factor of model a against model b, with its approximate Monte
## Carlo SE (`error`) and the seeds of both fits: one row
log_bayes_factor <- function(model_a, model_b) {
  evidence <- if (inherits(model_a, "brmsfit")) {
    marginal_likelihood
  } else {
    against_intercept
  }
  a <- evidence(model_a)
  b <- evidence(model_b)
  tibble::tibble(
    log_bf = a$log - b$log,
    error = sqrt(a$error^2 + b$error^2),
    seed_a = a$seed,
    seed_b = b$seed,
    divergent = a$divergent + b$divergent
  )
}

## For x1, in data with a matrix `x` (3a): the model with all predictors against
## the one without x1, both with this prior
bayes_factor_for_x1 <- function(data, prior) {
  observed <- data.frame(y = data$y, data$x)
  predictors <- colnames(data$x)
  with_x1 <- fit_flatcor(reformulate(predictors, "y"), observed, prior)
  without_x1 <- fit_flatcor(reformulate(predictors[-1], "y"), observed, prior)
  log_bayes_factor(with_x1, without_x1)
}

## With bridge sampling, for a model fitted with Stan. It starts from the seed
## of the fit
marginal_likelihood <- function(fit) {
  seed <- attr(fit, "seed")
  density <- bridgestan_density(fit, dir = models_folder())
  bridge <- bridgesampling::bridge_sampler(density, seed = seed)
  list(
    log = bridge$logml,
    error = bridgesampling::error_measures(bridge)$cv,
    seed = seed,
    divergent = divergent_transitions(fit)
  )
}

## BayesFactor gives the Bayes factor against the model without predictors
## (NULL), without random numbers, so there is no seed
against_intercept <- function(model) {
  if (is.null(model)) {
    return(list(log = 0, error = 0, seed = NA, divergent = 0))
  }
  result <- BayesFactor::extractBF(model, logbf = TRUE)
  list(log = result$bf, error = result$error, seed = NA, divergent = 0)
}
