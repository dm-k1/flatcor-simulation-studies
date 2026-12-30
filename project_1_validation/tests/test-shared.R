## The functions of shared/, that several studies use
shared <- shared_functions()

test_that("predictors have the correlation that was asked, centred or not", {
  x <- withr::with_seed(1, shared$correlated_predictors(1e5, 3, 0.4))
  expect_equal(colnames(x), c("x1", "x2", "x3"))
  expect_equal(
    unname(cor(x)),
    shared$correlation_matrix(3, 0.4),
    tolerance = 0.02
  )
  centred <- withr::with_seed(
    1,
    shared$correlated_predictors(50, 2, 0, centred = TRUE)
  )
  expect_equal(unname(colMeans(centred)), c(0, 0))
  # the covariance of the sample, divided by n
  expect_equal(shared$covariance_of(centred), cov(centred) * 49 / 50)
})

test_that("data from the prior: R-squared follows from the slopes and noise", {
  data <- withr::with_seed(1, shared$data_from_prior("flat_r", 50, 3))
  expect_equal(dim(data$x), c(50, 3))
  expect_length(data$y, 50)
  expect_equal(c(data$intercept, data$noise_sd), c(0, 1))
  explained <- sum(
    (data$slopes %*% shared$covariance_of(data$x)) * data$slopes
  )
  expect_equal(data$r_squared, explained / (explained + 1))

  drawn <- withr::with_seed(
    1,
    shared$data_from_prior("flat_r", 50, 3, draw_intercept_and_sd = TRUE)
  )
  expect_true(drawn$intercept != 0 && drawn$noise_sd != 1)
  explained <- sum(
    (drawn$slopes %*% shared$covariance_of(drawn$x)) * drawn$slopes
  )
  expect_equal(drawn$r_squared, explained / (explained + drawn$noise_sd^2))
})

test_that("data from the prior: correlation .3, and the noise SD drawn", {
  data <- withr::with_seed(
    1,
    shared$data_from_prior("flat_r", 1e5, 3, draw_intercept_and_sd = TRUE)
  )
  expect_gt(abs(log(data$noise_sd)), 0.1) # not 1 by chance
  noise <- data$y - data$intercept - drop(data$x %*% data$slopes)
  # four times the MCSE
  expect_lt(abs(mean(noise)) / data$noise_sd, 4 / sqrt(1e5))
  expect_lt(abs(sd(noise) / data$noise_sd - 1), 4 / sqrt(2e5))
  correlations <- cor(data$x)[lower.tri(diag(3))]
  expect_lt(max(abs(correlations - 0.3)), 4 / sqrt(1e5))
})

test_that("a dataset grows from the first to the last number of people", {
  expect_equal(shared$growing_n(50, 5000, 3), c(50, 500, 5000))
})

test_that("every method fits with its own prior or scale", {
  shared <- shared_functions()
  shared$fit_flatcor <- function(formula, data, prior, ...) prior
  priors <- vapply(
    shared$flatcor_models,
    function(method) method(y ~ x1, NULL),
    ""
  )
  expect_equal(unname(priors), names(shared$flatcor_models))
  expect_equal(shared$flatcor_priors, names(shared$flatcor_models))
  expect_equal(
    names(shared$all_models),
    c(names(shared$flatcor_models), "JZS default", "Zellner-Siow")
  )
  # BayesFactor cannot make the model without predictors
  expect_null(shared$default_model(y ~ 1, NULL, scale = 1))
})

test_that("a fit gets the settings and a seed that is kept with it", {
  shared <- shared_functions()
  shared$flatcor_brm <- function(formula, data, ...) list(...)
  withr::local_dir(withr::local_tempdir())
  withr::local_options(mc.cores = 2)
  one <- withr::with_seed(1, shared$fit_flatcor(y ~ x1, NULL, "flat_r"))
  seed <- withr::with_seed(1, shared$new_seed())
  expect_equal(attr(one, "seed"), seed)
  expect_equal(one$seed, seed)
  expect_equal(
    c(one$chains, one$cores, one$iter, one$warmup),
    c(4, 2, 11000, 1000)
  )
  expect_equal(one$prior, "flat_r")
  expect_equal(c(one$control$adapt_delta, one$sig_figs), c(0.95, 18))
  # flatcor's own priors for the intercept and sigma, or those that are asked
  expect_equal(one$other_priors, reference_priors())
  proper <- shared$proper_priors()
  one <- shared$fit_flatcor(y ~ x1, NULL, "flat_r", other_priors = proper)
  expect_equal(one$other_priors, proper)
})

test_that("random numbers inside a fit do not change the next seed", {
  shared <- shared_functions()
  withr::local_dir(withr::local_tempdir())
  seeds <- function(random_numbers) {
    shared$flatcor_brm <- function(...) list(runif(random_numbers))
    fit <- function() attr(shared$fit_flatcor(y ~ x1, NULL, "flat_r"), "seed")
    withr::with_seed(1, c(fit(), fit()))
  }
  expect_equal(seeds(5), seeds(0))
})

test_that("R-squared of every draw is b' Sigma b / sigma^2, as a share", {
  x <- cbind(x1 = c(-1, 0, 1), x2 = c(1, -2, 1))
  draws <- posterior::as_draws_array(array(
    rep(c(1, 2, 2, 1), 3),
    dim = c(2, 2, 3),
    dimnames = list(NULL, NULL, c("b_x1", "b_x2", "sigma"))
  ))
  local_mocked_bindings(
    standata = function(...) list(X = cbind(1, x)),
    .package = "brms"
  )
  all <- unclass(posterior::as_draws_matrix(shared$draws_with_r_squared(draws)))
  f_squared <- rowSums(
    (all[, c("b_x1", "b_x2")] %*% shared$covariance_of(x)) *
      all[, c("b_x1", "b_x2")]
  ) /
    all[, "sigma"]^2
  expect_equal(
    unname(all[, "R_squared"]),
    unname(f_squared / (1 + f_squared))
  )
})

test_that("divergent transitions: over all chains, after the warmup", {
  local_mocked_bindings(
    get_sampler_params = function(object, inc_warmup = TRUE) {
      warmup <- if (inc_warmup) c(1, 1)
      list(
        cbind(divergent__ = c(warmup, 0, 1, 1)),
        cbind(divergent__ = c(warmup, 0, 0, 1))
      )
    },
    .package = "rstan"
  )
  expect_equal(shared$divergent_transitions(list(fit = NULL)), 3)
})

test_that("a Bayes factor is the difference of two log marginal likelihoods", {
  # BayesFactor's model without predictors: the evidence is that of no model
  none <- shared$log_bayes_factor(NULL, NULL)
  expect_equal(c(none$log_bf, none$error, none$divergent), c(0, 0, 0))

  shared <- shared_functions()
  shared$marginal_likelihood <- function(fit) fit$evidence
  model <- function(log, error, seed) {
    structure(
      list(
        evidence = list(log = log, error = error, seed = seed, divergent = 1)
      ),
      class = "brmsfit"
    )
  }
  both <- shared$log_bayes_factor(model(-10, 0.3, 1), model(-12, 0.4, 2))
  expect_equal(
    unlist(both),
    c(log_bf = 2, error = 0.5, seed_a = 1, seed_b = 2, divergent = 2)
  )
})

test_that("without x1 the other slopes come from the prior without it", {
  shared <- shared_functions()
  covariance <- NULL
  shared$draw_coefficients_from_prior <- function(n, given, prior) {
    covariance <<- given
    matrix(1, n, ncol(given))
  }
  without <- withr::with_seed(
    1,
    shared$data_from_prior("flat_r", 50, 3, without_x1 = TRUE)
  )
  expect_equal(covariance, shared$covariance_of(without$x)[-1, -1])
  expect_equal(without$slopes, c(0, 1, 1))
  with <- withr::with_seed(1, shared$data_from_prior("flat_r", 50, 3))
  expect_equal(covariance, shared$covariance_of(with$x))
  expect_equal(with$slopes, c(1, 1, 1))
})

test_that("bridge sampling starts from the seed of the fit", {
  shared <- shared_functions()
  shared$bridgestan_density <- function(fit, dir) "density"
  shared$divergent_transitions <- function(fit) 2
  local_mocked_bindings(
    bridge_sampler = function(samples, seed = NULL, ...) {
      list(logml = -10, samples = samples, seed = seed)
    },
    error_measures = function(bridge) {
      list(cv = if (identical(bridge$seed, 7)) 0.1 else NA)
    },
    .package = "bridgesampling"
  )
  expect_equal(
    shared$marginal_likelihood(structure(list(), seed = 7)),
    list(log = -10, error = 0.1, seed = 7, divergent = 2)
  )
})
