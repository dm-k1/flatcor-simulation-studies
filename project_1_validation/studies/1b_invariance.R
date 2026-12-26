## =====================================================================
##  Study 1b: is the Bayes factor invariant to units and coding?
##  What is expected and why: docs/validation_tests.md, study 1b
##
##  The plan (plan/1b_invariance.csv) has one row: every dataset is analysed with all four
##  priors.
##    1. an ordinary dataset, and the same in other units and in another coding
##    2. the Bayes factors of all versions, for every prior     bayes_factors_of_versions()
##    3. how much they change, per dataset                      changes_of()
##    4. enough datasets to know the size of the changes        mcse_of_sd()
##    5. the changes: expected 0 for every dataset              summarise_study()
## =====================================================================
library(flatcor)
library(bridgesampling)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/flatcor.R", local = TRUE)
source("project_1_validation/shared/standalone-bayes-factor.R", local = TRUE) # BridgeStan's density


## ---- One dataset -----------------------------------------------------------------------

## An ordinary regression like the package's example, with noise SD 1 and x1, x2 and x3 as
## the true slopes, in three versions. Five Bayes factors per prior: all predictors against
## none, and x1. After recoding x1 is something else, so that one has no counterpart there.
bayes_factors_of_versions <- function(n, x1, x2, x3, correlation) {
  x <- correlated_predictors(n, 3, correlation)
  original <- list(x = x, y = drop(x %*% c(x1, x2, x3)) + rnorm(n))
  data <- list(original = original, rescaled = rescaled(original), recoded = recoded(original))

  fits <- tribble(
    ~bayes_factor    , ~version   ,
    "all predictors" , "original" ,
    "all predictors" , "rescaled" ,
    "all predictors" , "recoded"  ,
    "x1"             , "original" ,
    "x1"             , "rescaled"
  )
  fits <- cross_join(tibble(method = flatcor_priors), fits)
  fits$seed <- new_seeds(nrow(fits))
  results <- bind_rows(lapply(seq_len(nrow(fits)), function(i) {
    fit <- fits[i, ]
    frame <- data.frame(y = data[[fit$version]]$y, data[[fit$version]]$x)
    smaller_model <- if (fit$bayes_factor == "x1") y ~ x2 + x3 else y ~ 1
    bind_cols(
      fit,
      bayes_factor_of(y ~ x1 + x2 + x3, smaller_model, frame, fit$method, fit$seed)
    )
  }))
  main <- c("method", "bayes_factor", "version", "log_bf")
  list(measured = results[main], other = select(results, -all_of(main)), data = data)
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


## ---- How precise -----------------------------------------------------------------------

## Of the SD of the changes, as a share of that SD, per prior and kind of change
## (`target_type` in the plan)
mcse_of_sd <- function(results) {
  changes <- changes_of(results)
  kind <- paste(changes$method, changes$bayes_factor, changes$version)
  vapply(split(changes$change, kind), relative_mcse, 1)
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
