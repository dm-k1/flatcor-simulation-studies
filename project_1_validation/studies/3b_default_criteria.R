## =====================================================================
##  Study 3b: do the Bayes factors meet the criteria for default priors?
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  A row of the plan (plan/3b_default_criteria.csv) is one prior, size and criterion
##  (`item`). Its data:
##    set_r_squared       3b.1, 3b.2      a set sample R-squared
##    nested_models       3b.3 to 3b.6    a smaller and a larger model, as n grows
##    sample_covariance   3b.7            predictors only: about the prior, no fits
##    growing_k           3b.8, 3b.9      as nested_models, with more predictors as n grows
##  Then: the log Bayes factor, analyse(); enough datasets, mcse_of_log_bf() or
##  mcse_of_slope(); the results, summarise_study(). For a slope of the log Bayes factor
##  against log n, the rows that differ only in n are `measured_together`.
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

## All but sample_covariance() give the data (x, y) and the predictors of the two models
## that are compared (a against b)

## 3b.1, 3b.2: a set sample R-squared, from a fitted part plus a residual orthogonal
## to it (at n = k + 1 there is none, and R-squared is 1). The whole model against
## the intercept. Every R-squared has the same predictors.
set_r_squared <- function(design, dataset) {
  n <- design$n
  k <- design$k
  to_length_1 <- function(v) v / sqrt(sum(v^2))
  data <- with_seed_of("data", without(design, c("method", "r_squared")), dataset, code = {
    x <- correlated_predictors(n, k, 0)
    centred <- sweep(x, 2, colMeans(x))
    fitted <- to_length_1(drop(centred %*% rnorm(k)))
    residual <- if (n > k + 1) to_length_1(qr.resid(qr(cbind(1, centred)), rnorm(n))) else 0
    list(x = x, y = sqrt(design$r_squared) * fitted + sqrt(1 - design$r_squared) * residual)
  })
  c(data, list(a = colnames(data$x), b = character()))
}

## 3b.3 to 3b.6: the smaller model against the larger one, noise SD 1. The larger
## one is true for "alternative" (x1 is what it adds), the smaller one otherwise.
nested_models <- function(design, dataset) {
  q <- design$k - design$k_small
  slopes <- switch(
    design$setting,
    `x3 null next to two real` = c(0.3, 0.2, 0),
    `x1 real` = c(0.5, rep(0, q)),
    `intercept only` = rep(0, q),
    alternative = c(0.15, 0.2, 0)
  )
  data <- normal_regression(design, dataset, slopes)
  columns <- colnames(data$x)
  smaller <- if (design$setting == "alternative") columns[2:3] else head(columns, design$k_small)
  c(data, list(a = smaller, b = columns))
}

## 3b.7: predictors with correlation .5, for their covariance in the sample
sample_covariance <- function(design, dataset) {
  with_seed_of("data", without(design, "method"), dataset, code = {
    list(x = correlated_predictors(design$n, design$k, 0.5))
  })
}

## 3b.8, 3b.9: as nested_models(), with more predictors as n grows (`growth`). No slope is
## real, or three of 0.3 are; the smaller model is true.
growing_k <- function(design, dataset) {
  slopes <- c(rep(0.3, design$k_small), rep(0, design$k - design$k_small))
  data <- normal_regression(design, dataset, slopes)
  columns <- colnames(data$x)
  c(data, list(a = head(columns, design$k_small), b = columns))
}

## Uncorrelated predictors, one per slope, and noise with SD 1
normal_regression <- function(design, dataset, slopes) {
  with_seed_of("data", without(design, "method"), dataset, code = {
    x <- correlated_predictors(design$n, length(slopes), 0)
    list(x = x, y = drop(x %*% slopes) + rnorm(design$n))
  })
}


## ---- One dataset -----------------------------------------------------------------------

## The log Bayes factor of model a against model b
analyse <- function(data, design, dataset) {
  if (design$data == "sample_covariance") {
    return(prior_against_limit(data, design, dataset))
  }

  frame <- data.frame(y = data$y, data$x)
  model_a <- formula_of(data$a)
  model_b <- formula_of(data$b)
  seed <- seed_of("fit", design, dataset)

  result <- if (design$method %in% flatcor_priors) {
    bayes_factor_of(model_a, model_b, frame, design$method, seed)
  } else {
    reference_bayes_factor(model_a, model_b, frame, design$method)
  }
  # the evidence for the model that is true
  sign <- if (identical(design$setting, "alternative")) -1 else 1
  bind_cols(tibble(seed, log_bf_true = sign * result$log_bf), result)
}

formula_of <- function(columns) {
  reformulate(if (length(columns) == 0) "1" else columns, response = "y")
}

## The two defaults to compare with: no Stan, but the BayesFactor package's
## formula, of each model against the intercept
reference_bayes_factor <- function(model_a, model_b, data, method) {
  scale <- c(`JZS default` = sqrt(2) / 4, `Zellner-Siow` = 1)[[method]]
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


## 3b.7: x1's coefficient drawn from the prior with the sample's covariance, against the
## population's. The largest gap between the two (KS distance), and the gap that chance
## explains, as in study 1a.
prior_against_limit <- function(data, design, dataset, draws = 26569) {
  first_coefficient <- function(covariance, seed) {
    withr::with_seed(
      seed,
      draw_coefficients_from_prior(draws, covariance, prior = design$method)[, 1]
    )
  }
  population <- matrix(0.5, design$k, design$k)
  diag(population) <- 1
  sample <- crossprod(scale(data$x, scale = FALSE)) / design$n
  seed <- seed_of("draws, sample", design, dataset)
  with_sample <- first_coefficient(sample, seed)
  with_population <- first_coefficient(population, seed_of("draws, population", design, dataset))
  tibble(
    seed,
    gap = suppressWarnings(unname(ks.test(with_sample, with_population)$statistic)),
    chance_gap = 1.63 * sqrt(2 / draws)
  )
}


## ---- How precise -----------------------------------------------------------------------

## 3b.1: of the mean log Bayes factor (`precision_measure` in the plan)
mcse_of_log_bf <- function(rows) sd(rows$log_bf) / sqrt(nrow(rows))

## 3b.3 to 3b.6, 3b.8, 3b.9: of the slope (`precision_measure` in the plan). Where only the
## direction matters, the target is a share of the slope itself
## (`precision_target_share_of_slope`), at least `precision_target`.
mcse_of_slope <- function(rows) {
  slope <- slope_of_medians(rows)
  share <- rows$precision_target_share_of_slope[1]
  target <- max(rows$precision_target[1], share * abs(slope$estimate), na.rm = TRUE)
  data.frame(precision = slope$mcse, target)
}

## Slope of the median log BF against log n, with a bootstrap MCSE from resampling
## the datasets within each n. Every group has its own seed, so its MCSE
## does not depend on the other groups.
slope_of_medians <- function(rows) {
  by_n <- split(rows$log_bf_true, rows$n)
  sizes <- as.numeric(names(by_n))
  slope <- function(medians) coef(lm(medians ~ log(sizes)))[[2]]

  with_seed_of("bootstrap", rows[1, "measured_together"], code = {
    bootstrap <- replicate(1000, {
      slope(vapply(by_n, function(v) median(sample(v, replace = TRUE)), numeric(1)))
    })
    tibble(estimate = slope(vapply(by_n, median, numeric(1))), mcse = sd(bootstrap))
  })
}


## ---- The results tables ----------------------------------------------------------------

summarise_study <- function(rows) {
  grows <- filter(rows, data %in% c("nested_models", "growing_k"))
  list(
    predictive_matching = rows |> # 3b.1
      filter(item == "3b.1") |>
      group_by(method, k, n) |>
      summarise(
        datasets = n(),
        divergent = sum(divergent),
        quantity = "log BF at n = k + 1",
        expected = 0,
        estimate = mean(log_bf),
        mcse = sd(log_bf) / sqrt(n()),
        distance_in_mcse = (estimate - expected) / mcse,
        .groups = "drop"
      ),
    information_consistency = rows |> # 3b.2: should increase with R-squared
      filter(item == "3b.2") |>
      select(method, k, n, r_squared, log_bf, error, divergent),
    slopes = bind_rows(lapply(split(grows, grows$measured_together), slope_against_expected)),
    medians = grows |> # what the slopes are made from
      group_by(item, setting, growth, method, k_small, k, n) |>
      summarise(
        datasets = n(),
        divergent = sum(divergent),
        median_log_bf = median(log_bf_true),
        .groups = "drop"
      ),
    intrinsic_consistency = rows |> # 3b.7: below chance's gap for a large n
      filter(item == "3b.7") |>
      select(method, k, n, gap = any_of("gap"), chance_gap = any_of("chance_gap"))
  )
}

## The slope of one group of rows. Without an expected value only its sign is expected:
## positive.
slope_against_expected <- function(rows) {
  group <- distinct(rows, item, setting, growth, method, k_small)
  # the predictors the larger model adds: with growing k they differ with n
  q <- if (rows$data[1] == "nested_models") rows$k[1] - rows$k_small[1] else NA
  bind_cols(group, q = q, datasets = nrow(rows), slope_of_medians(rows)) |>
    mutate(
      expected = expected_slope(item, method, q),
      distance_in_mcse = (estimate - expected) / mcse
    )
}

## Evidence for a true smaller model grows with q / 2 per log n. Against the intercept-only
## model (3b.5) it grows with the prior's shape: the a of R-squared ~ Beta(a, 1).
## independent_partial_r is no Beta, but near zero it is flat on the q partial
## correlations, so its mass within a small R grows like R^q, as for a = q / 2.
expected_slope <- function(item, method, q) {
  switch(
    item,
    `3b.3` = ,
    `3b.4` = q / 2,
    `3b.5` = switch(method, flat_r = 1 / 2, flat_r_squared = 1, q / 2),
    NA_real_
  )
}
