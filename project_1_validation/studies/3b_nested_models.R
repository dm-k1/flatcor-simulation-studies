## =====================================================================
##  Study 3b, criteria 3 to 6, 8 and 9: does the evidence for the true model grow?
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  Two models: one has only x1, x2 and x3 (or fewer, or none), the other also has the
##  `tested` predictors. A row of the plan (plan/3b_nested_models.csv) is one n.
##    1. data in which the tested predictors do nothing, or are real (`tested_slope`)
##    2. per method the log Bayes factor for the model that is true
##    3. the slope of its median against log n. The rows that belong to one slope are
##       `measured_together`, until it is precise enough     estimates()
##    4. each slope next to the rate that is expected        summarise_study()
##  The methods: flatcor's four priors, and JZS and Zellner-Siow to compare with.
## =====================================================================
library(flatcor)
library(bridgesampling)
library(dplyr)
library(SimScheduler) # bootstrap_mcse()

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/flatcor.R", local = TRUE)
source("project_1_validation/shared/standalone-bayes-factor.R", local = TRUE) # BridgeStan's density


## ---- One dataset -----------------------------------------------------------------------

## x1, x2, x3: the true slopes of the predictors in both models. Uncorrelated predictors, and
## noise with SD 1
nested_models <- function(n, x1 = NULL, x2 = NULL, x3 = NULL, tested, tested_slope) {
  in_both <- c(x1, x2, x3)
  slopes <- c(in_both, rep(tested_slope, tested))
  x <- correlated_predictors(n, length(slopes), 0)
  data <- data.frame(y = drop(x %*% slopes) + rnorm(n), x)

  without_tested <- formula_of(head(colnames(x), length(in_both)))
  with_tested <- formula_of(colnames(x))
  methods <- c(flatcor_priors, names(reference_scales))
  seeds <- setNames(new_seeds(length(methods)), methods)
  results <- bind_rows(lapply(methods, function(method) {
    result <- if (method %in% flatcor_priors) {
      bayes_factor_of(without_tested, with_tested, data, method, seeds[[method]])
    } else {
      reference_bayes_factor(without_tested, with_tested, data, method)
    }
    bind_cols(tibble(method, seed = seeds[[method]]), result)
  }))
  # `log_bf` is for the model without them, which is true when they do nothing
  results$log_bf_true <- if (tested_slope == 0) results$log_bf else -results$log_bf
  list(
    measured = select(results, method, log_bf_true),
    other = select(results, -method, -log_bf_true),
    data = data
  )
}

formula_of <- function(columns) {
  reformulate(if (length(columns) == 0) "1" else columns, response = "y")
}

## The two defaults to compare with: no Stan, but the BayesFactor package's
## formula, of each model against the intercept
reference_scales <- c(`JZS default` = sqrt(2) / 4, `Zellner-Siow` = 1)

reference_bayes_factor <- function(model_a, model_b, data, method) {
  scale <- reference_scales[[method]]
  against_intercept <- function(model) {
    k <- length(attr(terms(model), "term.labels"))
    if (k == 0) {
      return(tibble(k, r_squared = 0, log_bf_intercept = 0, error = 0))
    }
    r_squared <- summary(lm(model, data))$r.squared
    bf <- BayesFactor::linearReg.R2stat(nrow(data), k, r_squared, rscale = scale, simple = FALSE)
    tibble(k, r_squared, log_bf_intercept = bf$bf, error = bf$properror)
  }
  a <- against_intercept(model_a)
  b <- against_intercept(model_b)
  bind_cols(
    tibble(
      log_bf = a$log_bf_intercept - b$log_bf_intercept,
      error = sqrt(a$error^2 + b$error^2),
      divergent = 0
    ),
    rename_with(a, ~ paste0(.x, "_a")),
    rename_with(b, ~ paste0(.x, "_b"))
  )
}


## ---- The estimates ---------------------------------------------------------------------

## Per method the slope of the median log Bayes factor against log n, for the rows of one
## slope
estimates <- function(results) {
  medians <- tapply(results$log_bf_true, list(results$method, results$n), median)
  log_n <- log(as.numeric(colnames(medians)))
  distance <- log_n - mean(log_n)
  drop(medians %*% distance) / sum(distance^2) # as lm() would
}


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(results) {
  list(
    slopes = results |>
      group_by(criterion, measured_together) |>
      group_modify(function(results, group) {
        slopes <- estimates(results)
        tibble(
          method = names(slopes),
          datasets = nrow(results) / length(slopes), # of all n together
          estimate = unname(slopes),
          mcse = bootstrap_mcse(results, estimates),
          expected = vapply(names(slopes), expected_rate, 1, results = results, USE.NAMES = FALSE)
        )
      }) |>
      ungroup() |>
      mutate(distance_in_mcse = (estimate - expected) / mcse),
    medians = results |> # what the slopes are made from
      group_by(criterion, measured_together, method, n, tested) |>
      summarise(
        datasets = n(),
        divergent = sum(divergent),
        median_log_bf = median(log_bf_true),
        .groups = "drop"
      )
  )
}

## The rate of one method. Evidence that q predictors do nothing grows with q / 2 per log n.
## Against the model without any predictor it grows with the prior's shape: the a of
## R-squared ~ Beta(a, 1), 1/2 for flat_r and 1 for flat_r_squared, whatever q is. For the
## others that is q / 2 too: near zero, independent_partial_r is flat on the q partial
## correlations, and JZS and Zellner-Siow on the q slopes. Unknown (NA) when the tested
## predictor is real, or q grows with n: then the slope should only be positive.
expected_rate <- function(method, results) {
  q <- unique(results$tested)
  if (length(q) > 1 || results$tested_slope[1] != 0) {
    return(NA_real_)
  }
  against_intercept <- is.na(results$x1[1])
  if (against_intercept && method == "flat_r") {
    1 / 2
  } else if (against_intercept && method == "flat_r_squared") {
    1
  } else {
    q / 2
  }
}
