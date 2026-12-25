## =====================================================================
##  Study 3b: do the Bayes factors meet the criteria for default priors?
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  The plan (plan/3b_default_criteria.csv) names the data of each row:
##    set_r_squared   3b.1, 3b.2      a set sample R-squared, one dataset each
##    nested_models   3b.3 to 3b.6    the log Bayes factor as n grows
##    growing_k       3b.8, 3b.9      the same, with more predictors as n grows
##  In the last two, the rows with the same prior and other n give one slope of
##  the median log Bayes factor against log n (`measured_together`). 3b.7 fits
##  no models and has no rows: summarise_study() makes it.
## =====================================================================
library(flatcor)
library(bridgesampling)
library(dplyr)

source("project_1_validation/shared/seeds.R", local = TRUE)
source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/flatcor.R", local = TRUE)
source("project_1_validation/shared/summaries.R", local = TRUE)
source("project_1_validation/shared/standalone-bayes-factor.R", local = TRUE) # BridgeStan's density


## ---- The data --------------------------------------------------------------------------

## Each gives the data (x, y), the predictors of the two models that are compared
## (a against b), and the name of the comparison, which its seed is made from

## 3b.1, 3b.2: a set sample R-squared, from a fitted part plus a residual orthogonal
## to it (at n = k + 1 there is none, and R-squared is 1). The whole model against
## the intercept.
set_r_squared <- function(design, dataset) {
  n <- design$n
  k <- design$k
  to_length_1 <- function(v) v / sqrt(sum(v^2))
  data <- with_stream_of(sprintf("set-r-squared-k%d-n%d", k, n), {
    x <- correlated_predictors(n, k, 0)
    centred <- sweep(x, 2, colMeans(x))
    fitted <- to_length_1(drop(centred %*% rnorm(k)))
    residual <- if (n > k + 1) to_length_1(qr.resid(qr(cbind(1, centred)), rnorm(n))) else 0
    list(x = x, y = sqrt(design$r_squared) * fitted + sqrt(1 - design$r_squared) * residual)
  })
  id <- paste("3b-formula", design$method, k, design$r_squared)
  c(data, list(a = colnames(data$x), b = character(), id = id))
}

## 3b.3 to 3b.6: the smaller model against the larger one, noise SD 1. The larger
## one is true for "alternative" (x1 is what it adds), the smaller one otherwise.
nested_models <- function(design, dataset) {
  q <- design$k - design$k_small
  slopes <- switch(design$setting,
    `x3 null next to two real` = c(0.3, 0.2, 0),
    `x1 real` = c(0.5, rep(0, q)),
    `intercept only` = rep(0, q),
    alternative = c(0.15, 0.2, 0)
  )
  name <- sprintf("nested-%s-q%d-n%d-r%d", design$setting, q, design$n, dataset)
  data <- normal_regression(name, design$n, slopes)
  columns <- colnames(data$x)
  smaller <- if (design$setting == "alternative") columns[2:3] else head(columns, design$k_small)
  id <- paste("3b-rate", design$setting, q, design$n, dataset, design$method)
  c(data, list(a = smaller, b = columns, id = id))
}

## 3b.8, 3b.9: the same, with more predictors as n grows (`growth`). No slope is
## real, or three of 0.3 are; the smaller model is true.
growing_k <- function(design, dataset) {
  slopes <- c(rep(0.3, design$k_small), rep(0, design$k - design$k_small))
  growth <- c(`k = n / 4` = "quarter", `k = sqrt(n)` = "root")[[design$growth]]
  truth <- truth_in_seeds[[design$setting]]
  name <- sprintf("growing-k-n%d-%s-%s-r%d", design$n, growth, truth, dataset)
  data <- normal_regression(name, design$n, slopes)
  columns <- colnames(data$x)
  id <- paste(
    "3b-growing", design$growth, design$n, truth, dataset, names_in_seeds[[design$method]]
  )
  c(data, list(a = head(columns, design$k_small), b = columns, id = id))
}

## `setting` of growing_k as the names of its seeds have it
truth_in_seeds <- c(`no effects` = "null", `three real` = "true")

## Uncorrelated predictors, one per slope, and noise with SD 1
normal_regression <- function(name, n, slopes) {
  with_stream_of(name, {
    x <- correlated_predictors(n, length(slopes), 0)
    list(x = x, y = drop(x %*% slopes) + rnorm(n))
  })
}


## ---- One dataset -----------------------------------------------------------------------

## The log Bayes factor of model a against model b
analyse <- function(data, design, dataset) {
  frame <- data.frame(y = data$y, data$x)
  model_a <- formula_of(data$a)
  model_b <- formula_of(data$b)
  seed <- seed_of(data$id)

  result <- if (design$method %in% flatcor_priors) {
    bayes_factor_of(model_a, model_b, frame, design$method, seed)
  } else {
    reference_bayes_factor(model_a, model_b, frame, design$method)
  }
  # the evidence for the model that is true
  sign <- if (identical(design$setting, "alternative")) -1 else 1
  bind_cols(tibble(id = data$id, seed, log_bf_true = sign * result$log_bf), result)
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
    if (k == 0) return(tibble(k, r_squared = 0, log_bf_intercept = 0, error = 0))
    r_squared <- summary(lm(model, data))$r.squared
    bf <- BayesFactor::linearReg.R2stat(nrow(data), k, r_squared, rscale = scale, simple = FALSE)
    tibble(k, r_squared, log_bf_intercept = bf$bf, error = bf$properror)
  }
  a <- against_intercept(model_a)
  b <- against_intercept(model_b)
  bind_cols(
    tibble(
      log_bf = a$log_bf_intercept - b$log_bf_intercept,
      error = sqrt(a$error^2 + b$error^2), divergent = 0
    ),
    rename_with(a, ~ paste0(.x, "_a")), rename_with(b, ~ paste0(.x, "_b"))
  )
}


## ---- How precise -----------------------------------------------------------------------

## How precise is the slope of one group now? (`precision_measure` in the plan.) A
## direction's target is a share of the slope itself
## (`precision_target_share_of_slope`), at least `precision_target`.
mcse_of_slope <- function(rows) {
  slope <- slope_of_medians(rows)
  share <- rows$precision_target_share_of_slope[1]
  target <- max(rows$precision_target[1], share * abs(slope$estimate), na.rm = TRUE)
  data.frame(precision = slope$mcse, target)
}

## Slope of the median log BF against log n, with a bootstrap MCSE from resampling
## the datasets within each n. Every group has its own random stream, so its MCSE
## does not depend on the other groups.
slope_of_medians <- function(rows) {
  by_n <- split(rows$log_bf_true, rows$n)
  sizes <- as.numeric(names(by_n))
  slope <- function(medians) coef(lm(medians ~ log(sizes)))[[2]]

  with_stream_of(bootstrap_name(rows[1, ]), {
    bootstrap <- replicate(1000, {
      slope(vapply(by_n, function(v) median(sample(v, replace = TRUE)), numeric(1)))
    })
    tibble(estimate = slope(vapply(by_n, median, numeric(1))), mcse = sd(bootstrap))
  })
}

bootstrap_name <- function(row) {
  if (row$data == "growing_k") {
    return(paste(
      "3b-bootstrap-growing", truth_in_seeds[[row$setting]], row$growth,
      match(row$method, names(names_in_seeds))
    ))
  }
  label <- if (row$item == "3b.6") "alternative-slope" else "rates"
  paste0("3b-bootstrap-", label, " ", paste(
    row$item, row$setting, row$k - row$k_small, row$method
  ))
}


## ---- The results tables ----------------------------------------------------------------

## 3b.1 and 3b.2 are about one dataset each, so their errors are bridge
## sampling's own, which are too small: `bridge_shortfall` is the factor that
## study 3a finds (1: not corrected)
summarise_study <- function(rows, bridge_shortfall = 1) {
  formula <- rows |>
    filter(data == "set_r_squared") |>
    mutate(error = bridge_shortfall * error)
  matching <- formula |>
    filter(item == "3b.1") |>
    transmute(
      method, k, n, divergent, quantity = "3b.1 log BF at n = k + 1",
      expected = 0, estimate = log_bf, mcse = error,
      distance_in_mcse = (estimate - expected) / mcse
    )
  information <- formula |>
    filter(item == "3b.2") |>
    transmute(method, r_squared, log_bf, error, divergent, expected = "increases with R-squared")

  slopes <- rows |>
    filter(data != "set_r_squared") |>
    mutate(q = k - k_small) |>
    group_by(data, method, item, setting, growth, measured_together) |>
    group_modify(function(group, key) {
      # q is one number for a rate; for growing k it differs with n
      q <- if (key$data == "nested_models") group$q[1] else NA
      bind_cols(q = q, slope_of_medians(bind_cols(key[rep(1, nrow(group)), ], group)))
    }) |>
    ungroup() |>
    select(-measured_together)
  rates <- slopes |>
    filter(item %in% c("3b.3", "3b.4", "3b.5")) |>
    mutate(
      quantity = "slope of median log BF against log n",
      expected = ifelse(item == "3b.5", mapply(expected_rate, method, q), q / 2),
      distance_in_mcse = (estimate - expected) / mcse
    )

  list(
    predictive_matching = matching,
    information_consistency = information,
    rates = rates,
    beyond_reference = rbind(beyond_reference(matching), beyond_reference(rates)),
    directions = slopes |> # 3b.6, 3b.8, 3b.9
      filter(item %in% c("3b.6", "3b.8", "3b.9")) |>
      mutate(expected = "positive"),
    alternative = alternative_medians(rows),
    growing_medians = rows |>
      filter(data == "growing_k") |>
      group_by(method, n, setting, growth) |>
      summarise(median_log_bf = median(log_bf_true), .groups = "drop"),
    intrinsic_consistency = intrinsic_consistency(),
    divergences = rows |>
      filter(method %in% flatcor_priors) |>
      group_by(method) |>
      summarise(
        bayes_factors = n(), with_divergences = sum(divergent > 0),
        divergent_transitions = sum(divergent)
      )
  )
}

## The rate against the intercept-only model, per log n: the shape a of
## R-squared ~ Beta(a, 1) for q predictors. independent_partial_r is no Beta, but
## near zero it is flat on the q partial correlations, so its mass within a small
## R grows like R^q, as for a = q / 2.
expected_rate <- function(prior, q) {
  switch(prior,
    independent_partial_r = q / 2, joint_partial_r = q / 2, flat_r = 1 / 2, flat_r_squared = 1
  )
}

## 3b.6: the median per n, which should increase with n
alternative_medians <- function(rows) {
  with_stream_of("3b-bootstrap-alternative", {
    rows |>
      filter(item == "3b.6") |>
      group_by(method, n) |>
      summarise(
        median_log_bf = median(log_bf_true),
        mcse = sd(replicate(1000, median(sample(log_bf_true, replace = TRUE)))),
        .groups = "drop"
      ) |>
      mutate(expected = "increases with n")
  })
}

## 3b.7: x1's coefficient drawn from the prior with a sample's covariance, against
## the population's (three predictors, correlation .5). Their KS distance should
## fall below its critical value as n grows.
intrinsic_consistency <- function(n_draws = 26569, sizes = c(30, 300, 100000)) {
  population <- matrix(0.5, 3, 3)
  diag(population) <- 1
  first_coefficient <- function(covariance, prior) {
    draw_coefficients_from_prior(n_draws, covariance, prior = prior)[, 1]
  }
  one_prior <- function(prior) {
    limit <- with_stream_of(paste0("I5-", prior, "-limit"), first_coefficient(population, prior))
    bind_rows(lapply(sizes, function(n) {
      with_stream_of(sprintf("I5-%s-n%d", prior, n), {
        x <- matrix(rnorm(n * 3), n) %*% chol(population)
        values <- first_coefficient(crossprod(scale(x, scale = FALSE)) / n, prior)
        tibble(
          method = prior, n,
          ks_distance = suppressWarnings(unname(ks.test(values, limit)$statistic)),
          critical_at_01 = 1.63 * sqrt(2 / n_draws)
        )
      })
    }))
  }
  bind_rows(lapply(flatcor_priors, one_prior))
}
