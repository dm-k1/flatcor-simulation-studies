test_that("every study reads, with the tasks of its design", {
  files <- Sys.glob(file.path(root, "project_1_validation", "studies", "*.R"))
  expect_length(files, 9)
  tasks <- lapply(sub("[.]R$", "", basename(files)), function(name) {
    study_of(name)$arguments
  })
  expect_length(unlist(tasks, recursive = FALSE), 248)
})

## The exact posterior of the slopes for the priors of BayesFactor. Given g it
## is a t distribution (Liang et al., 2008); g is averaged over a fine grid
exact_posterior <- function(formula, data, scale) {
  fit <- lm(formula, data)
  n <- nrow(data)
  k <- length(coef(fit)) - 1
  r_squared <- summary(fit)$r.squared
  total <- sum((data$y - mean(data$y))^2)
  # g times n, evenly spread on a log scale. Its prior: inverse gamma(1/2,
  # scale^2 n / 2)
  g <- exp(seq(log(1e-3), log(1e9), length.out = 20000))
  log_weight <- (n - 1 - k) /
    2 *
    log(1 + g) -
    (n - 1) / 2 * log(1 + g * (1 - r_squared)) -
    log(g) / 2 -
    scale^2 * n / (2 * g)
  weight <- exp(log_weight - max(log_weight))
  weight <- weight / sum(weight)

  shrunk <- g / (1 + g)
  least_squares <- coef(fit)[-1]
  unscaled <- summary(fit)$cov.unscaled
  unscaled <- diag(unscaled)[-1]
  # sigma^2 given g: its scale, with n - 1 degrees of freedom
  noise <- total * (1 - shrunk * r_squared) / (n - 1)
  mean_shrunk <- sum(weight * shrunk)
  variance <- sum(weight * shrunk * noise) *
    (n - 1) /
    (n - 3) *
    unscaled +
    sum(weight * (shrunk - mean_shrunk)^2) * least_squares^2
  list(
    mean = unname(mean_shrunk * least_squares),
    sd = unname(sqrt(variance)),
    share_below = function(at) {
      vapply(
        seq_along(at),
        function(i) {
          spread <- sqrt(shrunk * noise * unscaled[[i]])
          sum(
            weight * pt((at[i] - shrunk * least_squares[[i]]) / spread, n - 1)
          )
        },
        1
      )
    }
  )
}

test_that("JZS and Zellner-Siow: Bayes factors and estimates from one model", {
  bayes <- study_of("3b_nested_models")$functions
  estimates <- study_of("2b_estimation")$functions
  data <- withr::with_seed(1, data.frame(x1 = rnorm(60), x2 = rnorm(60)))
  data$y <- withr::with_seed(2, 0.4 * data$x1 + rnorm(60))
  against_none <- function(formula, k, scale) {
    r_squared <- summary(lm(formula, data))$r.squared
    BayesFactor::linearReg.R2stat(
      60,
      k,
      r_squared,
      rscale = scale,
      simple = FALSE
    )$bf
  }
  scales <- c(`JZS default` = sqrt(2) / 4, `Zellner-Siow` = 1)
  for (name in names(scales)) {
    method <- bayes$all_models[[name]]
    both <- method(y ~ x1 + x2, data)
    log_bf <- function(a, b) bayes$log_bayes_factor(a, b)$log_bf
    x1_only <- against_none(y ~ x1, 1, scales[[name]])
    expect_equal(log_bf(method(y ~ x1, data), method(y ~ 1, data)), x1_only)
    expect_equal(log_bf(method(y ~ 1, data), method(y ~ x1, data)), -x1_only)
    difference <- against_none(y ~ x1 + x2, 2, scales[[name]]) - x1_only
    expect_equal(log_bf(both, method(y ~ x1, data)), difference)

    # 4,000 draws: a mean is at most 4 / sqrt(4000) SDs away
    slopes <- withr::with_seed(1, estimates$slopes_of(both, c("x1", "x2")))
    exact <- exact_posterior(y ~ x1 + x2, data, scales[[name]])
    expect_lt(max(abs(slopes$estimate - exact$mean) / exact$sd), 0.063)
    expect_equal(slopes$sd / exact$sd, c(1, 1), tolerance = 0.05)
    # 2.5% is outside on each side, with an MCSE of 0.25%
    expect_lt(max(abs(exact$share_below(slopes$lower) - 0.025)), 0.01)
    expect_lt(max(abs(exact$share_below(slopes$upper) - 0.975)), 0.01)
  }
})
