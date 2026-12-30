## =====================================================================
##  Study 3b, criteria 1 and 2: the Bayes factor when R-squared is set
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  What runs is at the end: simulation(). A row of its design is one size, and
##  the R-squared it has. All four priors get the same data, each on its own
##  worker.
##    1. data with exactly that R-squared. In 3b.2 it
##       rises in steps, for the same people and
##       predictors                                       set_r_squared()
##    2. with one prior, the Bayes factor of all
##       predictors against none, at every step        evidence_for_predictors()
##    3. 3b.1: with n = k + 1 the data say nothing, so
##       its log should be 0
##       3b.2: it should rise at every step, within every
##       dataset, and at a known rate                     evidence_tables()
## =====================================================================
library(SimScheduler)
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/methods.R", local = TRUE)
source("project_1_validation/shared/bayes_factors.R", local = TRUE)


## ---- The data ---------------------------------------------------------------

## The same predictors and the same noise at every step. The noise only gets
## smaller, so R-squared rises: 1 - R-squared goes down by the same factor every
## time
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


## ---- The analysis -----------------------------------------------------------

## With one of flatcor_models, in shared/methods.R: a row per step. A (nearly)
## perfect fit is hard to sample, so Stan takes smaller steps than in the other
## studies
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


## ---- The results tables -----------------------------------------------------

evidence_tables <- function(results) {
  perfect_fit <- filter(results, criterion == "3b.1")
  better_fit <- filter(results, criterion == "3b.2") # at every step
  list(
    predictive_matching = predictive_matching(perfect_fit),
    information_consistency = information_consistency(better_fit),
    information_rate = information_rate(better_fit)
  )
}

## 3b.1: the log Bayes factor, which should be 0
predictive_matching <- function(results) {
  results |>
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
    )
}

## 3b.2: it should rise at every step, in every dataset
information_consistency <- function(results) {
  results |>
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
      # in how many datasets, since the step before
      share_that_rose = mean(rose),
      .groups = "drop"
    )
}

## 3b.2: how fast it rises, one slope per dataset
information_rate <- function(results) {
  results |>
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
    ) |>
    # no rate is known for independent_partial_r. No distance in MCSE: for the
    # other three every dataset says the same, so the MCSE is only bridge
    # sampling's error
    mutate(
      expected = if_else(
        method == "independent_partial_r",
        NA,
        (n - k - 3) / 2
      )
    )
}


## ---- What runs --------------------------------------------------------------

## 3b.1: one person more than there are predictors
perfect_fit <- function(k) {
  create_design(
    n = k + 1,
    k = k,
    from_r_squared = 1,
    to_r_squared = 1,
    steps = 1,
    label_criterion = "3b.1"
  )
}

design <- rbind(
  perfect_fit(k = 1),
  perfect_fit(k = 2),
  perfect_fit(k = 3),
  ## 3b.2: in every dataset R-squared gets closer and closer to 1
  create_design(
    n = 20,
    k = 3,
    from_r_squared = 0.9,
    to_r_squared = 0.9999,
    steps = 4, # .9, .99, .999 and .9999
    label_criterion = "3b.2"
  )
)

## Why these numbers: README.md in this folder
simulation(
  design = design,
  generate = set_r_squared,
  analyse = evidence_for_predictors,
  datasets_needed = 20,
  batch = 5,
  summarise = evidence_tables,
  methods = flatcor_models
)
