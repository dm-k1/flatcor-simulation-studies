## =====================================================================
##  Study 1b: is the Bayes factor invariant to units and coding?
##  What is expected and why: docs/validation_tests.md, study 1b
##
##  A row of the plan (plan/1b_invariance.csv) is one prior.
##    1. an ordinary dataset, and the same in other units and in
##       another coding                                         ordinary_regression()
##    2. the Bayes factors of all versions                      analyse()
##    3. how much they change, per dataset                      changes_of()
##    4. enough datasets to know the size of the changes        mcse_of_sd()
##    5. the changes: expected 0 for every dataset              summarise_study()
## =====================================================================
library(flatcor)
library(bridgesampling)
library(dplyr)

source("project_1_validation/shared/seeds.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/flatcor.R", local = TRUE)
source("project_1_validation/shared/standalone-bayes-factor.R", local = TRUE) # BridgeStan's density


## ---- The data --------------------------------------------------------------------------

## An ordinary regression like the package's example, in three versions: predictors
## with correlation .4, slopes 0.3, 0.2 and 0, noise SD 1
ordinary_regression <- function(condition, dataset) {
  stopifnot(condition$k == 3) # three slopes
  original <- with_seed_of("data", without(condition, "method"), dataset, code = {
    x <- correlated_predictors(condition$n, condition$k, 0.4)
    list(x = x, y = drop(x %*% c(0.3, 0.2, 0)) + rnorm(condition$n))
  })
  list(original = original, rescaled = rescaled(original), recoded = recoded(original))
}

## Other units: x1 -> 100 x1 + 7, x2 -> -0.01 x2, x3 -> x3 - 50, y -> 1000 y - 3
rescaled <- function(data) {
  list(
    x = cbind(x1 = 100 * data$x[, 1] + 7, x2 = -0.01 * data$x[, 2], x3 = data$x[, 3] - 50),
    y = 1000 * data$y - 3
  )
}

## Other coding of the same model space: x1, x2 -> x1 + x2, x1 - x2
recoded <- function(data) {
  list(
    x = cbind(
      x1 = data$x[, 1] + data$x[, 2],
      x2 = data$x[, 1] - data$x[, 2],
      x3 = data$x[, 3]
    ),
    y = data$y
  )
}


## ---- One dataset -----------------------------------------------------------------------

## Five Bayes factors: all predictors against none, and x1. After recoding x1 is
## something else, so that one has no counterpart there.
analyse <- function(condition, data, dataset) {
  log_bf <- function(version, bayes_factor, smaller_model) {
    seed <- seed_of(paste("fit", bayes_factor, version), condition, dataset)
    frame <- data.frame(y = data[[version]]$y, data[[version]]$x)
    bind_cols(
      tibble(bayes_factor, version, seed),
      bayes_factor_of(y ~ x1 + x2 + x3, smaller_model, frame, condition$method, seed)
    )
  }
  bind_rows(
    log_bf("original", "all predictors", y ~ 1),
    log_bf("rescaled", "all predictors", y ~ 1),
    log_bf("recoded", "all predictors", y ~ 1),
    log_bf("original", "x1", y ~ x2 + x3),
    log_bf("rescaled", "x1", y ~ x2 + x3)
  )
}


## ---- How precise -----------------------------------------------------------------------

## Of the SD of the changes, as a share of that SD, per kind of change
## (`precision_measure` in the plan)
mcse_of_sd <- function(results) {
  changes <- changes_of(results)
  vapply(split(changes$change, paste(changes$bayes_factor, changes$version)), relative_mcse, 1)
}

## The usual standard error of an SD, divided by the SD. It takes the kurtosis from the
## data, because a few large changes make an SD less certain.
relative_mcse <- function(x) {
  centred <- x - mean(x)
  kurtosis <- mean(centred^4) / mean(centred^2)^2
  sqrt((kurtosis - 1) / (4 * length(x)))
}

## Per dataset: the log Bayes factor of a changed version minus that of the original
changes_of <- function(results) {
  original <- results |>
    filter(version == "original") |>
    select(method, dataset, bayes_factor, original = log_bf)
  results |>
    filter(version != "original") |>
    inner_join(original, by = c("method", "dataset", "bayes_factor")) |>
    mutate(change = log_bf - original)
}


## ---- The results tables ----------------------------------------------------------------

## The changes over the datasets: their mean, and their size (the SD and the largest one),
## because changes up and down cancel out in a mean. All that can change a Bayes factor
## is the noise of the draws and of bridge sampling.
summarise_study <- function(results) {
  changes <- changes_of(results) |>
    group_by(method, bayes_factor, version) |>
    summarise(
      datasets = n(),
      quantity = "mean change in log BF",
      expected = 0,
      estimate = mean(change),
      mcse = sd(change) / sqrt(n()),
      distance_in_mcse = (estimate - expected) / mcse,
      sd_of_change = sd(change),
      relative_mcse_of_sd = relative_mcse(change),
      largest_change = max(abs(change)),
      .groups = "drop"
    )
  list(changes = changes)
}
