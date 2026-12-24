## =====================================================================
##  The dry run's seams for this project (engine/tests/dry_run.R sources this
##  file last, after every study's code): the expensive calls, each replaced
##  by a version that records or replays it, and what the dry run skips.
##  Every expensive call in the studies' code must be inside one of the
##  seams (the static check enforces it: engine/tests/static_check.R).
## =====================================================================

## The expensive calls: every call of one of these must be inside a seam
## (the static check, engine/tests/static_check.R, rule a)
expensive_calls <- c(
  "flatcor_brm", "fit_flatcor", "bayes_factor_of", "compute_SBC", "bridge_sampler",
  "cmdstan_model", "stan_model_of", "sample" # sample: model$sample(), a CmdStan fit
)

## The seams
replayed_functions <- c(
  "log_bayes_factor_between", # shared/log_bayes_factor.R: flatcor's Bayes factors (1b, 3a, 3b)
  "posterior_2b",             # 2b: flatcor's fit
  "sample_setting_1a",        # 1a: the prior draws of one setting
  "sbc_batch_2a"              # 2a: the SBC fits of one batch
)

## Skipped in the dry run, which samples nothing: compiling flatcor's
## models, with what each gives instead (shared/flatcor_models.R).
## The static check fails when one of these no longer exists, so a rename never
## silently brings compiling back into the dry run.
skipped_in_dry_run <- list(
  compile_flatcor_models = function() "dry run: no model"
)


## flatcor's Bayes factor between two models (the four priors; the
## references are cheap and run as they are)
replace_function("log_bayes_factor_between", function(original) {
  function(method, predictors_a, predictors_b, outcome, name, ...) {
    if (!(method %in% names(contenders))) {
      return(original(method, predictors_a, predictors_b, outcome, name, ...))
    }
    replayable(
      "bayes_factor",
      shape = list(
        prior = contenders[[method]], k_a = ncol(predictors_a), k_b = ncol(predictors_b)
      ),
      inputs = list(method, predictors_a, predictors_b, outcome, name, bayes_factor_draws, ...),
      original(method, predictors_a, predictors_b, outcome, name, ...)
    )
  }
})

## 1a: the prior draws of one setting (`model` is not part of the inputs:
## in the dry run there is none)
replace_function("sample_setting_1a", function(original) {
  function(setting, predictors, model) {
    replayable(
      "sample_setting_1a",
      shape = list(prior = setting$prior, design = setting$design),
      inputs = list(setting, predictors, start_draws_1a),
      original(setting, predictors, model)
    )
  }
})

## 2a: the SBC fits of one batch
replace_function("sbc_batch_2a", function(original) {
  function(setting, replications, model) {
    replayable(
      "sbc_batch_2a",
      shape = list(prior = setting$prior, k = setting$k, fits = length(replications)),
      inputs = list(setting, replications, iterations_2a),
      original(setting, replications, model)
    )
  }
})

## 2b: one of flatcor's fits
replace_function("posterior_2b", function(original) {
  function(formula, frame, prior, seed) {
    replayable(
      "posterior_2b",
      shape = list(prior = prior, k = length(all.vars(formula)) - 1),
      inputs = list(deparse(formula), frame, prior, stan_draws_2b, seed),
      original(formula, frame, prior, seed)
    )
  }
})
