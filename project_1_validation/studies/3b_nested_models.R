## =====================================================================
##  Study 3b, criteria 3 to 6, 8 and 9: does the evidence for the true model grow?
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  Two models: one has only x1, x2 and x3 (or fewer, or none), the other also has the
##  `tested` predictors. A row of the plan (plan/3b_nested_models.csv) is one n.
##    1. data in which the tested predictors do nothing, or are real      nested_models()
##    2. with one method, the log Bayes factor for the true model  evidence_for_true_model()
##    3. the slope of its median against log n. The rows that belong to one slope are
##       `measured_together`, until it is precise enough     mcse_of_slope()
##    4. each slope next to the rate that is expected        summarise_study()
##  The methods: flatcor's four priors, and JZS and Zellner-Siow to compare with. They
##  get the same data, each on its own worker.
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/methods.R", local = TRUE)
source("project_1_validation/shared/bayes_factors.R", local = TRUE)


## ---- The data --------------------------------------------------------------------------

## x1, x2, x3: the true slopes of the predictors in both models. Uncorrelated predictors, and
## noise with SD 1. With the formulas of the two models
nested_models <- function(n, x1 = NULL, x2 = NULL, x3 = NULL, tested, tested_slope) {
  in_both <- c(x1, x2, x3)
  slopes <- c(in_both, rep(tested_slope, tested))
  x <- correlated_predictors(n, length(slopes), 0)
  list(
    observed = data.frame(y = drop(x %*% slopes) + rnorm(n), x),
    without_tested = formula_of(head(colnames(x), length(in_both))),
    with_tested = formula_of(colnames(x))
  )
}

formula_of <- function(columns) {
  reformulate(if (length(columns) == 0) "1" else columns, response = "y")
}


## ---- The analysis ---------------------------------------------------------------------

## With one of all_models, in shared/methods.R
evidence_for_true_model <- function(data, method, tested_slope) {
  result <- log_bayes_factor(
    method(data$without_tested, data$observed),
    method(data$with_tested, data$observed)
  )
  # `log_bf` is for the model without them, which is true when they do nothing
  log_bf_true <- if (tested_slope == 0) result$log_bf else -result$log_bf
  list(measured = tibble(log_bf_true), other = result)
}


## ---- How precise -----------------------------------------------------------------------

## Of the slope, per method (`target_type` in the plan), with its target:
##   the rate is known         the plan's `target` times that rate
##   only its sign matters     a tenth of the slope itself, at least `target`
mcse_of_slope <- function(results, target) {
  bind_rows(lapply(split(results, results$method), function(results) {
    slope <- slope_of_medians(results)
    rate <- expected_rate(results)
    tibble(
      precision = slope$mcse,
      target = if (is.na(rate)) max(target, 0.1 * abs(slope$estimate)) else target * rate,
      needed = SimScheduler::datasets_needed(
        precision,
        target,
        nrow(results) / n_distinct(results$n)
      )
    )
  }))
}

## Slope of the median log BF against log n, with a bootstrap MCSE from resampling
## the datasets within each n. The seed makes it the same every time it is calculated.
slope_of_medians <- function(results) {
  by_n <- split(results$log_bf_true, results$n)
  sizes <- as.numeric(names(by_n))
  slope <- function(medians) cov(log(sizes), medians) / var(log(sizes)) # as lm(), but quick

  withr::with_seed(master_seed, {
    bootstrap <- replicate(1000, {
      slope(vapply(by_n, function(v) median(sample(v, replace = TRUE)), numeric(1)))
    })
  })
  tibble(estimate = slope(vapply(by_n, median, numeric(1))), mcse = sd(bootstrap))
}

## The rate of one method. Evidence that q predictors do nothing grows with q / 2 per log n.
## Against the model without any predictor it grows with the prior's shape: the a of
## R-squared ~ Beta(a, 1), 1/2 for flat_r and 1 for flat_r_squared, whatever q is. For the
## others that is q / 2 too: near zero, independent_partial_r is flat on the q partial
## correlations, and JZS and Zellner-Siow on the q slopes. Unknown (NA) when the tested
## predictor is real, or q grows with n: then the slope should only be positive.
expected_rate <- function(results) {
  q <- unique(results$tested)
  if (length(q) > 1 || results$tested_slope[1] != 0) {
    return(NA_real_)
  }
  against_intercept <- is.na(results$x1[1])
  if (against_intercept && results$method[1] == "flat_r") {
    1 / 2
  } else if (against_intercept && results$method[1] == "flat_r_squared") {
    1
  } else {
    q / 2
  }
}


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(results) {
  list(
    slopes = results |>
      group_by(criterion, measured_together, method) |>
      group_modify(function(results, group) {
        bind_cols(
          datasets = nrow(results),
          slope_of_medians(results),
          expected = expected_rate(bind_cols(results, group["method"]))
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
