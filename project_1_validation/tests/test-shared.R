## The functions of shared/, that several studies use
library(flatcor)

shared <- new.env(parent = globalenv())
withr::with_dir(root, {
  for (file in c("data.R", "stan.R", "methods.R", "bayes_factors.R")) {
    sys.source(file.path("project_1_validation", "shared", file), shared)
  }
})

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

  without <- withr::with_seed(
    1,
    shared$data_from_prior("flat_r", 50, 3, without_x1 = TRUE)
  )
  expect_equal(without$slopes[[1]], 0)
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

test_that("a dataset grows from the first to the last number of people", {
  expect_equal(shared$growing_n(50, 5000, 3), c(50, 500, 5000))
})

test_that("every method fits with its own prior or scale", {
  shared$fit_flatcor <- function(formula, data, prior, ...) prior
  withr::defer(sys.source(
    file.path(root, "project_1_validation", "shared", "stan.R"),
    shared
  ))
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
  shared$flatcor_brm <- function(formula, data, ...) list(...)
  withr::defer(rm("flatcor_brm", envir = shared))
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

test_that("divergent transitions are counted over all chains", {
  local_mocked_bindings(
    get_sampler_params = function(...) {
      list(
        cbind(divergent__ = c(0, 1, 1)),
        cbind(divergent__ = c(0, 0, 1))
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

  evidence <- shared$marginal_likelihood
  shared$marginal_likelihood <- function(fit) fit$evidence
  withr::defer(shared$marginal_likelihood <- evidence)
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
  study <- study_of("3a_calibration")$functions
  covariance <- NULL
  study$draw_coefficients_from_prior <- function(n, given, prior) {
    covariance <<- given
    matrix(1, n, ncol(given))
  }
  without <- withr::with_seed(
    1,
    study$data_from_prior("flat_r", 50, 3, without_x1 = TRUE)
  )
  expect_equal(covariance, study$covariance_of(without$x)[-1, -1])
  expect_equal(without$slopes, c(0, 1, 1))
  with <- withr::with_seed(1, study$data_from_prior("flat_r", 50, 3))
  expect_equal(covariance, study$covariance_of(with$x))
  expect_equal(with$slopes, c(1, 1, 1))
})
