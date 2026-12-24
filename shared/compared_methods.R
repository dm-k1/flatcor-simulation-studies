## =====================================================================
##  The methods, and the log Bayes factor between two models under each:
##  one function, log_bayes_factor_between(), which every study calls
##
##  The four priors of flatcor:
##    independent flat partial r   each partial correlation flat on its own
##                     (-1, 1); no closed form for R-squared when k > 1
##  The other three are R-squared ~ Beta(a, 1) with a uniform direction:
##    joint flat partial r   a = k/2: every correlation matrix of (y, x1 ... xk)
##                     equally likely; rstanarm stan_lm's prior with eta = 1
##    flat R           a = 1/2: R flat for every k
##    flat R-squared   a = 1:   R-squared flat for every k
##  Two references, the standard defaults (BayesFactor / JASP; Liang et al., 2008):
##    JZS default      Cauchy prior, scale sqrt(2)/4 ("medium")
##    Zellner-Siow     Cauchy prior, scale 1 (R-squared ~ Beta(k/2, 1/2))
##
##  For the four priors each model is fitted with flatcor's brms plug-in, its
##  marginal likelihood estimated by bridge sampling (fit_and_bridge(),
##  flatcor_models.R), and the Bayes factor is bayes_factor()'s of the two
##  (standalone-bayes-factor.R). The references need no Stan: their Bayes
##  factor is the BayesFactor package's, from R-squared, n and k.
## =====================================================================


## ---- Method names --------------------------------------------------------------------

## The four priors of flatcor_prior() and the names the results use for them
prior_labels <- c(
  independent_partial_r = "independent flat partial r",
  joint_partial_r = "joint flat partial r",
  flat_r = "flat R",
  flat_r_squared = "flat R-squared"
)
project_priors <- names(prior_labels)
contenders <- stats::setNames(project_priors, prior_labels)
model_methods <- c(names(contenders), "JZS default", "Zellner-Siow")

## ---- The Bayes factor between two models -------------------------------------------

## Draws per model for a Bayes factor: ten times the estimation draws (the
## bridgesampling authors' rule), fewer in the smoke test
bayes_factor_draws <- if (identical(Sys.getenv("VALIDATION_SMOKE"), "1")) 1000 else 10000

## The two models as formulas on one data frame, as brms takes them: the
## outcome, model A's columns a1, a2, ... and model B's b1, b2, ... (no
## columns: the intercept-only model)
models_as_formulas <- function(predictors_a, predictors_b, outcome) {
  colnames(predictors_a) <- sprintf("a%d", seq_len(ncol(predictors_a)))
  colnames(predictors_b) <- sprintf("b%d", seq_len(ncol(predictors_b)))
  formula_of <- function(columns) {
    reformulate(if (length(columns) == 0) "1" else columns, response = "outcome")
  }
  list(
    formula_a = formula_of(colnames(predictors_a)),
    formula_b = formula_of(colnames(predictors_b)),
    data = data.frame(outcome = outcome, predictors_a, predictors_b)
  )
}

## Posterior draws for estimation with the references (BayesFactor's
## posterior()): as many as a Bayes factor's draws per model, fewer in the
## smoke test
posterior_draws <- bayes_factor_draws

## The worst convergence over a fit's variables (one that never changes, such
## as lprior, has no R-hat or ESS)
convergence_of <- function(summary) {
  worst <- function(column, of) {
    values <- summary[[column]]
    if (all(is.na(values))) NA_real_ else of(values, na.rm = TRUE)
  }
  tibble(
    rhat_max = worst("rhat", max),
    ess_bulk_min = worst("ess_bulk", min),
    ess_tail_min = worst("ess_tail", min)
  )
}

## The estimates every Bayes factor method gives, from the full model's
## summary, as one row in the same columns for all six: x1's slope
## (b_a1 in the brms fit, BayesFactor's x1) as slope_x1_*, and the population
## R-squared (R_squared in both) as posterior_r_squared_*, each with its
## mean, median, sd and the 90% and 95% intervals
estimates_of <- function(summary, slope_variable) {
  one <- function(variable, prefix) {
    row <- summary[summary$variable == variable, ]
    values <- unlist(row[c("mean", "median", "sd", "q2.5", "q5", "q95", "q97.5")])
    tibble::as_tibble_row(stats::setNames(as.list(values), paste0(prefix, "_", names(values))))
  }
  bind_cols(one(slope_variable, "slope_x1"), one("R_squared", "posterior_r_squared"))
}

## The sample R-squared of the outcome on some predictors (0 for none)
sample_r_squared <- function(predictors, outcome) {
  if (ncol(predictors) == 0) 0 else summary(lm(outcome ~ predictors))$r.squared
}

## A reference's posterior of one model (BayesFactor's lmBF() and posterior(),
## `scale` as in its Bayes factor), drawn in the stream of its own name
## (engine/seeds.R), with R_squared added per draw as flatcor defines it: the
## same estimates as the four priors, posterior_draws, seconds_posterior and
## the summary of every variable (`variables`, model "a"). The columns are
## x1 ... xk, so x1 is the first predictor; also mu, sig2 and g.
reference_posterior <- function(predictors, outcome, scale, name) {
  started <- Sys.time()
  data <- data.frame(outcome = outcome, predictors)
  names(data) <- c("outcome", paste0("x", seq_len(ncol(predictors))))
  draws <- with_stream_of(name_of(name, "posterior"), {
    model <- BayesFactor::lmBF(outcome ~ ., data = data, rscaleCont = scale, progress = FALSE)
    BayesFactor::posterior(model, iterations = posterior_draws, progress = FALSE)
  })
  draws <- unclass(as.matrix(draws))
  centred <- scale(predictors, scale = FALSE)
  covariance <- crossprod(centred) / nrow(centred)
  slopes <- draws[, names(data)[-1], drop = FALSE]
  draws <- cbind(draws, R_squared = r_squared_of(slopes, sqrt(draws[, "sig2"]), covariance))
  summary <- summary_of_draws(posterior::as_draws_matrix(draws))
  bind_cols(
    estimates_of(summary, "x1"),
    tibble(
      posterior_draws = posterior_draws,
      seconds_posterior = as.numeric(difftime(Sys.time(), started, units = "secs")),
      variables = list(cbind(model = "a", summary))
    )
  )
}

## The log BF of model A (columns predictors_a) against model B
## (predictors_b), for one method, with everything computed on the way, as
## one row (a tibble) for the per-dataset files (engine/results/per_dataset_files.R):
##   id, seed        the name the Stan fits and bridge sampling are seeded
##                   from, and the seed (model B's is seed + 1)
##   log_bf, error   the log BF and its approximate Monte Carlo SE
##   divergent       Stan's divergent transitions of both fits
##   n, k_a, k_b, r_squared_a, r_squared_b
##                   the data's size, both models' numbers of predictors and
##                   their sample R-squared
##   log_ml_a, error_a, ... (and _b)
##                   per model: the log marginal likelihood, its error,
##                   divergences, bridge sampling's iterations, seconds
##   variables       per model, the summary of every variable of the brms fit
##   chains          per model, the sampler per chain
## For JZS and Zellner-Siow: BayesFactor's Bayes factor of each model against
## the intercept-only model and its error, no Stan.
##
## With `posterior = TRUE` also what estimation needs:
##   rhat_max_a, ess_bulk_min_a, ess_tail_min_a (and _b)
##                   the four priors: the largest R-hat and smallest bulk and
##                   tail ESS over the model's Stan variables
##   slope_x1_mean, slope_x1_median, slope_x1_sd, slope_x1_q2.5, ... q97.5,
##   posterior_r_squared_mean, ... _q97.5
##                   model A's posterior of x1's slope (its first column)
##                   and of the population R-squared (estimates_of()); for
##                   the references from reference_posterior()
log_bayes_factor_between <- function(method, predictors_a, predictors_b, outcome, name,
                                     posterior = FALSE) {
  common <- tibble(
    id = name, seed = seed_of(name), method = method, n = length(outcome),
    k_a = ncol(predictors_a), k_b = ncol(predictors_b),
    r_squared_a = sample_r_squared(predictors_a, outcome),
    r_squared_b = sample_r_squared(predictors_b, outcome)
  )
  between <- if (method %in% names(contenders)) flatcor_between else reference_between
  bind_cols(common, between(method, predictors_a, predictors_b, outcome, name, posterior))
}

## The four priors: flatcor
flatcor_between <- function(method, predictors_a, predictors_b, outcome, name, posterior) {
  # once, one worker at a time
  compile_flatcor_models()
  models <- models_as_formulas(predictors_a, predictors_b, outcome)
  fitted <- function(formula, seed) {
    fit_and_bridge(formula, models$data, contenders[[method]], bayes_factor_draws, seed)
  }
  a <- fitted(models$formula_a, seed_of(name))
  b <- fitted(models$formula_b, seed_of(name) + 1)

  columns_of <- function(model, suffix) {
    row <- tibble(
      log_ml = model$bridge$logml, error = model$error, divergent = sum(model$sampler$divergent),
      bridge_iterations = model$bridge$niter,
      seconds_sampling = model$seconds_sampling, seconds_bridge = model$seconds_bridge
    )
    if (posterior) row <- bind_cols(row, convergence_of(model$summary))
    rename_with(row, function(column) paste0(column, suffix))
  }
  both <- function(table) {
    bind_rows(cbind(model = "a", a[[table]]), cbind(model = "b", b[[table]]))
  }
  bind_cols(
    tibble(
      log_bf = bayes_factor(a$bridge, b$bridge, log = TRUE)$bf,
      error = sqrt(a$error^2 + b$error^2),
      divergent = sum(a$sampler$divergent) + sum(b$sampler$divergent)
    ),
    columns_of(a, "_a"), columns_of(b, "_b"),
    if (posterior && ncol(predictors_a) > 0) estimates_of(a$summary, "b_a1"),
    tibble(variables = list(both("summary")), chains = list(both("sampler")))
  )
}

## The references: BayesFactor's regression Bayes factor of each model
## against the intercept-only model, from R-squared, n and k
reference_between <- function(method, predictors_a, predictors_b, outcome, name, posterior) {
  scale <- switch(method,
    `JZS default` = sqrt(2) / 4,
    `Zellner-Siow` = 1,
    stop("Unknown method: ", method)
  )
  against_intercept <- function(predictors) {
    if (ncol(predictors) == 0) {
      return(list(bf = 0, properror = 0))
    }
    BayesFactor::linearReg.R2stat(
      length(outcome), ncol(predictors), sample_r_squared(predictors, outcome),
      rscale = scale,
      simple = FALSE
    )
  }
  a <- against_intercept(predictors_a)
  b <- against_intercept(predictors_b)
  bind_cols(
    tibble(
      log_bf = a$bf - b$bf, error = sqrt(a$properror^2 + b$properror^2), divergent = 0,
      log_bf_intercept_a = a$bf, error_intercept_a = a$properror,
      log_bf_intercept_b = b$bf, error_intercept_b = b$properror
    ),
    if (posterior) reference_posterior(predictors_a, outcome, scale, name)
  )
}
