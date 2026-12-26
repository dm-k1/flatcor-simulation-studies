## =====================================================================
##  Study 3b, criteria 1 and 2: the Bayes factor when R-squared is set
##  What is expected and why: docs/validation_tests.md, study 3b
##
##  A row of the plan (plan/3b_fixed_r_squared.csv) is one size and R-squared.
##    1. data with exactly that R-squared
##    2. per prior the Bayes factor of all predictors against none
##    3. 3b.1: with n = k + 1 the data say nothing, so its log should be 0
##       3b.2: it should increase as R-squared gets closer to 1
## =====================================================================
library(flatcor)
library(bridgesampling)
library(dplyr)

source("project_1_validation/shared/data.R", local = TRUE)
source("project_1_validation/shared/stan.R", local = TRUE)
source("project_1_validation/shared/flatcor.R", local = TRUE)
source("project_1_validation/shared/standalone-bayes-factor.R", local = TRUE) # BridgeStan's density


## ---- One dataset -----------------------------------------------------------------------

fixed_r_squared <- function(n, k, r_squared) {
  # a fitted part, plus a residual orthogonal to it (at n = k + 1 there is none)
  to_length_1 <- function(v) v / sqrt(sum(v^2))
  x <- correlated_predictors(n, k, 0)
  centred <- sweep(x, 2, colMeans(x))
  fitted <- to_length_1(drop(centred %*% rnorm(k)))
  residual <- if (n > k + 1) to_length_1(qr.resid(qr(cbind(1, centred)), rnorm(n))) else 0
  data <- data.frame(y = sqrt(r_squared) * fitted + sqrt(1 - r_squared) * residual, x)

  all_predictors <- reformulate(colnames(x), response = "y")
  seeds <- setNames(new_seeds(length(flatcor_priors)), flatcor_priors)
  results <- bind_rows(lapply(flatcor_priors, function(method) {
    bind_cols(
      tibble(method, seed = seeds[[method]]),
      bayes_factor_of(all_predictors, y ~ 1, data, method, seeds[[method]])
    )
  }))
  list(
    measured = select(results, method, log_bf),
    other = select(results, -method, -log_bf),
    data = data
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
        mcse = sd(log_bf) / sqrt(n()),
        distance_in_mcse = (estimate - expected) / mcse,
        .groups = "drop"
      ),
    information_consistency = results |> # 3b.2: should increase with R-squared
      filter(criterion == "3b.2") |>
      select(method, k, n, r_squared, log_bf, error, divergent)
  )
}
