## =====================================================================
##  Study 3b, criteria 1 and 2: the Bayes factor when R-squared is set
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  A row of the plan (plan/3b_fixed_r_squared.csv) is one size, and the R-squared it has.
##  All four priors get the same data, each on its own worker.
##    1. data with exactly that R-squared. In 3b.2 it rises in
##       steps, for the same people and predictors              set_r_squared()
##    2. with one prior, the Bayes factor of all predictors
##       against none, at every step                            evidence_for_predictors()
##    3. 3b.1: with n = k + 1 the data say nothing, so its log should be 0
##       3b.2: it should rise at every step, within every dataset, and at a known rate
##                                                              summarise_study()
## =====================================================================
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/methods.R", local = TRUE)
source("project_1_validation/shared/bayes_factors.R", local = TRUE)


## ---- The data -------------------------------------------------------------------------

## The same predictors and the same noise at every step. The noise only gets smaller, so
## R-squared rises: 1 - R-squared goes down by the same factor every time
set_r_squared <- function(n, k, from_r_squared, to_r_squared, steps) {
  r_squared <- if (steps == 1) {
    from_r_squared
  } else {
    from <- log(1 - from_r_squared)
    to <- log(1 - to_r_squared)
    1 - exp(seq(from, to, length.out = steps))
  }
  # a fitted part, plus a residual orthogonal to it (at n = k + 1 there is none)
  to_length_1 <- function(v) v / sqrt(sum(v^2))
  x <- correlated_predictors(n, k, 0)
  centred <- sweep(x, 2, colMeans(x))
  fitted <- to_length_1(drop(centred %*% rnorm(k)))
  residual <- if (n > k + 1) {
    to_length_1(qr.resid(qr(cbind(1, centred)), rnorm(n)))
  } else {
    0
  }
  list(
    r_squared = r_squared,
    observed = lapply(r_squared, function(r_squared) {
      data.frame(
        y = sqrt(r_squared) * fitted + sqrt(1 - r_squared) * residual,
        x
      )
    })
  )
}


## ---- The analysis ---------------------------------------------------------------------

## With one of flatcor_models, in shared/methods.R: a row per step. A (nearly) perfect fit is
## hard to sample, so Stan takes smaller steps than in the other studies
evidence_for_predictors <- function(data, method) {
  all_predictors <- reformulate(names(data$observed[[1]])[-1], response = "y")
  evidence <- bind_rows(lapply(data$observed, function(observed) {
    log_bayes_factor(
      method(all_predictors, observed, adapt_delta = 0.99),
      method(y ~ 1, observed, adapt_delta = 0.99)
    )
  }))
  list(
    measured = select(evidence, log_bf),
    other = tibble(r_squared = data$r_squared, select(evidence, -log_bf))
  )
}


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(results) {
  list(
    predictive_matching = results |> # 3b.1
      filter(criterion == "3b.1") |>
      group_by(method, k, n) |>
      summarise(
        datasets = n(),
        divergent = sum(divergent),
        quantity = "log BF at n = k + 1",
        expected = 0,
        estimate = mean(log_bf),
        lowest = min(log_bf),
        highest = max(log_bf),
        mcse = sd(log_bf) / sqrt(n()),
        distance_in_mcse = (estimate - expected) / mcse,
        .groups = "drop"
      ),
    information_consistency = results |> # 3b.2: should rise at every step, in every dataset
      filter(criterion == "3b.2") |>
      group_by(method, k, n, dataset) |>
      arrange(r_squared, .by_group = TRUE) |>
      mutate(rose = log_bf > lag(log_bf)) |> # NA at the first step
      group_by(method, k, n, r_squared) |>
      summarise(
        datasets = n(),
        divergent = sum(divergent),
        mean_log_bf = mean(log_bf),
        lowest = min(log_bf),
        highest = max(log_bf),
        share_that_rose = mean(rose), # in how many datasets, since the step before
        .groups = "drop"
      ),
    information_rate = results |> # 3b.2: how fast it rises, one slope per dataset
      filter(criterion == "3b.2") |>
      group_by(method, k, n, dataset) |>
      summarise(
        slope = cov(-log(1 - r_squared), log_bf) / var(-log(1 - r_squared)),
        .groups = "drop"
      ) |>
      group_by(method, k, n) |>
      summarise(
        datasets = n(),
        estimate = mean(slope),
        lowest = min(slope),
        highest = max(slope),
        .groups = "drop"
      ) |> # no rate is known for independent_partial_r. No distance in MCSE: for the other
      # three every dataset says the same, so the MCSE is only bridge sampling's error
      mutate(
        expected = if_else(
          method == "independent_partial_r",
          NA,
          (n - k - 3) / 2
        )
      )
  )
}
