## =====================================================================
##  Study 1b: is the Bayes factor invariant to units and coding?
##  What is expected and why: docs/validation_tests.md, study 1b
##
##  What runs is at the end: simulation(). Its design has one row. All four
##  priors get the same datasets, each on its own worker.
##    1. an ordinary dataset, and the same in other units
##       and in another coding                          data_in_three_versions()
##    2. the Bayes factors of all versions,
##       with one prior                              bayes_factors_of_versions()
##    3. how much they change, per dataset                changes_of()
##    4. enough datasets to know the size of the changes  mcse_of_sd()
##    5. the changes: expected 0 for every dataset        change_tables()
## =====================================================================
library(SimScheduler)
library(flatcor)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/methods.R", local = TRUE)
source("project_1_validation/shared/bayes_factors.R", local = TRUE)


## ---- The data ---------------------------------------------------------------

## An ordinary regression like the package's example, with noise SD 1 and x1, x2
## and x3 as the true slopes, in three versions
data_in_three_versions <- function(n, x1, x2, x3, correlation) {
  x <- correlated_predictors(n, 3, correlation)
  original <- data.frame(y = drop(x %*% c(x1, x2, x3)) + rnorm(n), x)
  list(
    original = original,
    rescaled = rescaled(original),
    recoded = recoded(original)
  )
}

## Other units: x1 -> 100 x1 + 7, x2 -> -0.01 x2, x3 -> x3 - 50, y -> 1000 y - 3
rescaled <- function(data) {
  mutate(
    data,
    x1 = 100 * x1 + 7,
    x2 = -0.01 * x2,
    x3 = x3 - 50,
    y = 1000 * y - 3
  )
}

## Other coding of the same model space: x1, x2 -> x1 + x2, x1 - x2
recoded <- function(data) {
  data.frame(
    y = data$y,
    x1 = data$x1 + data$x2,
    x2 = data$x1 - data$x2,
    x3 = data$x3
  )
}


## ---- The analysis -----------------------------------------------------------

## With one of flatcor_models, in shared/methods.R, five Bayes factors: all
## predictors against none, and x1. After recoding x1 is something else, so that
## one has no counterpart there.
bayes_factors_of_versions <- function(data, method) {
  results <- bind_rows(lapply(names(data), function(version) {
    model <- function(formula) method(formula, data[[version]])
    full <- model(y ~ x1 + x2 + x3)
    bayes_factors <- list(
      `all predictors` = log_bayes_factor(full, model(y ~ 1))
    )
    if (version != "recoded") {
      bayes_factors$x1 <- log_bayes_factor(full, model(y ~ x2 + x3))
    }
    tibble(version, bind_rows(bayes_factors, .id = "bayes_factor"))
  }))
  main <- c("bayes_factor", "version", "log_bf")
  list(measured = results[main], other = select(results, -all_of(main)))
}


## ---- How precise ------------------------------------------------------------

## Of the SD of the changes, as a share of that SD, per prior and kind of change
mcse_of_sd <- function(results) {
  changes_of(results) |>
    group_by(method, bayes_factor, version) |>
    summarise(
      precision = relative_mcse(change),
      .groups = "drop"
    )
}

## The usual standard error of an SD, divided by the SD. It takes the kurtosis
## from the data, because a few large changes make an SD less certain.
relative_mcse <- function(x) {
  centred <- x - mean(x)
  kurtosis <- mean(centred^4) / mean(centred^2)^2
  sqrt((kurtosis - 1) / (4 * length(x)))
}

## Per dataset: the log Bayes factor of a changed version minus that of the
## original
changes_of <- function(results) {
  original <- results |>
    filter(version == "original") |>
    select(method, dataset, bayes_factor, original = log_bf)
  results |>
    filter(version != "original") |>
    inner_join(original, by = c("method", "dataset", "bayes_factor")) |>
    mutate(change = log_bf - original)
}


## ---- The results tables -----------------------------------------------------

## The changes over the datasets: their mean, and their size (the SD and the
## largest one), because changes up and down cancel out in a mean. All that can
## change a Bayes factor is the noise of the draws and of bridge sampling.
change_tables <- function(results) {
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


## ---- What runs --------------------------------------------------------------

design <- create_design(n = 60, x1 = 0.3, x2 = 0.2, x3 = 0, correlation = 0.4)

## Why these numbers: README.md in this folder
simulation(
  design = design,
  generate = data_in_three_versions,
  analyse = bayes_factors_of_versions,
  stop_rule = mcse_of_sd,
  target = 0.0255,
  first_datasets = 50,
  batch = 2,
  summarise = change_tables,
  methods = flatcor_models
)
