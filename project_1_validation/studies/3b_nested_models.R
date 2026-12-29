## =====================================================================
##  Study 3b, criteria 3 to 6 and 8 to 10: does the evidence for the true model grow?
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  Two models: one has only x1, x2 and x3 (or fewer, or none), the other also has the
##  `tested` predictors. A row of the plan (plan/3b_nested_models.csv) is one way to grow.
##    1. one dataset that grows: every step adds people, and in 3b.8 to 3b.10 predictors.
##       The tested predictors do nothing, or are real                    growing_data()
##    2. with one method, the log Bayes factor for the true model at every step
##                                                             evidence_as_data_grow()
##    3. how fast it grows within each dataset, until the mean is precise enough: per
##       log n, or per person in 3b.6                                   mcse_of_growth()
##    4. each mean growth next to the rate that is expected, and in how many datasets the
##       evidence grew                                                summarise_study()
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

## One dataset that grows in `steps` from `from_n` to `to_n` people, evenly spread over log n.
## Every step keeps the people and predictors it had.
##   x1, x2, x3   the true slopes of the predictors in both models
##   tested       how many predictors only the larger model has, all with `tested_slope`
##   k_grows      instead of `tested`: all predictors of the larger model, "n/4" or "sqrt(n)"
##   total_r_squared   instead of `tested_slope`: what the tested predictors explain together,
##                in equal parts. Each slope gets smaller as predictors are added, so at every
##                step the outcome is made again, from the same people, predictors and noise
## Uncorrelated predictors, and noise with SD 1
growing_data <- function(
  from_n,
  to_n,
  steps,
  x1 = NULL,
  x2 = NULL,
  x3 = NULL,
  tested = NULL,
  k_grows = "no",
  tested_slope = NULL,
  total_r_squared = NULL
) {
  in_both <- c(x1, x2, x3)
  n <- growing_n(from_n, to_n, steps)
  k <- switch(
    k_grows,
    no = rep(length(in_both) + tested, steps),
    `n/4` = floor(n / 4),
    `sqrt(n)` = floor(sqrt(n))
  )
  x <- correlated_predictors(to_n, max(k), 0)
  noise <- rnorm(to_n)
  one_step <- function(n, k) {
    tested <- k - length(in_both)
    if (!is.null(total_r_squared)) {
      tested_slope <- sqrt(total_r_squared / (1 - total_r_squared) / tested)
    }
    x <- x[seq_len(n), seq_len(k), drop = FALSE]
    y <- drop(x %*% c(in_both, rep(tested_slope, tested))) + noise[seq_len(n)]
    data.frame(y, x)
  }
  list(
    observed = Map(one_step, n, k),
    steps = tibble(n, k),
    in_both = length(in_both),
    larger_is_true = !is.null(total_r_squared) || tested_slope != 0
  )
}


## ---- The analysis ---------------------------------------------------------------------

## With one of all_models, in shared/methods.R: a row per step
evidence_as_data_grow <- function(data, method) {
  evidence <- bind_rows(lapply(data$observed, function(observed) {
    log_bayes_factor(
      method(first_predictors(data$in_both), observed),
      method(first_predictors(ncol(observed) - 1), observed)
    )
  }))
  # `log_bf` is for the smaller model
  log_bf_true <- if (data$larger_is_true) -evidence$log_bf else evidence$log_bf
  list(measured = tibble(data$steps, log_bf_true), other = evidence)
}

first_predictors <- function(k) {
  reformulate(if (k == 0) "1" else paste0("x", seq_len(k)), response = "y")
}


## ---- How precise -----------------------------------------------------------------------

## Of the mean growth, per method (`target_type` in the plan), with its target:
##   the rate is known         the plan's `target` times that rate
##   only its sign matters     a tenth of the growth itself, at least `target`
mcse_of_growth <- function(results, target) {
  bind_rows(lapply(split(results, results$method), function(results) {
    growth <- growth_per_dataset(results)$growth
    rate <- expected_rate(results)
    tibble(
      precision = sd(growth) / sqrt(length(growth)),
      target = if (is.na(rate)) {
        max(target, 0.1 * abs(mean(growth)))
      } else {
        target * rate
      },
      needed = SimScheduler::datasets_needed(precision, target, length(growth))
    )
  }))
}

## Per log n: the slope of the log BF, as lm() gives it. When the tested predictor is real
## (3b.6) the evidence grows with n itself, so per person, over the last step
growth_per_dataset <- function(results) {
  per_person <- grows_per_person(results)
  results |>
    arrange(n) |>
    group_by(dataset) |>
    summarise(
      growth = if (per_person) {
        diff(tail(log_bf_true, 2)) / diff(tail(n, 2))
      } else {
        cov(log(n), log_bf_true) / var(log(n))
      }
    )
}

## `tested_slope` is NA in 3b.10, where the slopes shrink as predictors are added
grows_per_person <- function(results) {
  isTRUE(results$tested_slope[1] != 0)
}

## The rate of one method, NA when only the direction is expected (3b.9, 3b.10, and in 3b.8
## the methods without a shape). Why these: docs/validation_tests.md, "The expected rates"
expected_rate <- function(results) {
  row <- results[1, ]
  if (grows_per_person(results)) {
    n <- tail(sort(unique(results$n)), 2)
    better_fit <- log(1 + row$tested * row$tested_slope^2) / 2
    penalty <- row$tested / 2 * diff(log(n)) / diff(n)
    return(better_fit - penalty)
  }
  if (is.na(row$tested_slope)) {
    return(NA_real_)
  }
  # the a of R-squared ~ Beta(a, 1), which counts against the model without any predictor
  shape <- switch(
    as.character(row$method),
    flat_r = 1 / 2,
    flat_r_squared = 1,
    NA
  )
  if (!is.na(row$x1) || is.na(shape)) {
    row$tested / 2 # NA when their number grows
  } else if (is.na(row$k_grows)) {
    shape
  } else {
    shape * switch(row$k_grows, `n/4` = 1 / 2, `sqrt(n)` = 3 / 4)
  }
}


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(results) {
  list(
    growth = results |>
      group_by(criterion, tested, k_grows, method) |>
      group_modify(function(results, group) {
        results <- bind_cols(results, group)
        growth <- growth_per_dataset(results)$growth
        tibble(
          datasets = length(growth),
          per = if (grows_per_person(results)) "person" else "log n",
          estimate = mean(growth),
          mcse = sd(growth) / sqrt(datasets),
          expected = expected_rate(results),
          share_that_grew = mean(growth > 0) # in how many datasets it is positive
        )
      }) |>
      ungroup() |>
      mutate(distance_in_mcse = (estimate - expected) / mcse),
    steps = results |> # what the growth is calculated from
      group_by(criterion, tested, k_grows, method, n, k) |>
      summarise(
        datasets = n(),
        divergent = sum(divergent),
        median_log_bf = median(log_bf_true),
        lower = quantile(log_bf_true, 0.05, names = FALSE), # 90% of the datasets
        upper = quantile(log_bf_true, 0.95, names = FALSE),
        .groups = "drop"
      )
  )
}
