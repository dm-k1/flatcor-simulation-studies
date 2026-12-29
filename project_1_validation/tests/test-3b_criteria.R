nested <- open_plan("3b_nested_models")
study <- nested$functions
plan <- nested$plan
methods <- names(study$all_models)

test_that("3b.1, 3b.2: the data have exactly the R-squared of the plan", {
  opened <- open_plan("3b_fixed_r_squared")
  for (task in names(opened$arguments)) {
    arguments <- opened$arguments[[task]]
    data <- data_of(opened, task)
    expect_equal(
      range(data$r_squared),
      c(arguments$from_r_squared, arguments$to_r_squared)
    )
    r_squared <- vapply(
      data$observed,
      function(observed) {
        suppressWarnings(summary(lm(y ~ ., observed)))$r.squared
      },
      numeric(1)
    )
    expect_equal(r_squared, data$r_squared)
    # the same people and predictors at every step
    predictors <- lapply(data$observed, function(observed) observed[-1])
    expect_length(unique(predictors), 1)
    expect_equal(dim(predictors[[1]]), c(arguments$n, arguments$k))
  }
  # 3b.2 goes up in the steps .9, .99, .999 and .9999
  expect_equal(1 - data$r_squared, 10^-(1:4))
})

test_that("3b.2: the table says in how many datasets the evidence rose", {
  functions <- open_plan("3b_fixed_r_squared")$functions
  results <- expand.grid(r_squared = c(0.999, 0.9, 0.99), dataset = 1:4)
  results$log_bf <- 10 * results$r_squared
  # in one dataset it goes down at the last step
  results$log_bf[results$dataset == 2 & results$r_squared == 0.999] <- 0
  results <- cbind(
    results,
    criterion = "3b.2",
    method = "flat_r",
    k = 3,
    n = 20,
    divergent = 0
  )
  results <- rbind(results, transform(results[1, ], criterion = "3b.1"))
  table <- functions$summarise_study(results)$information_consistency
  expect_equal(table$r_squared, c(0.9, 0.99, 0.999))
  expect_equal(table$share_that_rose, c(NA, 1, 0.75))
  expect_equal(table$lowest, c(9, 9.9, 0))
})

test_that("3b.2: the rate is the slope against -log(1 - R-squared) within a dataset", {
  functions <- open_plan("3b_fixed_r_squared")$functions
  results <- expand.grid(r_squared = c(0.9, 0.99, 0.999), dataset = 1:3)
  results$log_bf <- results$dataset +
    (5 + results$dataset) * -log(1 - results$r_squared)
  results <- merge(
    results,
    data.frame(method = c("flat_r", "independent_partial_r"))
  )
  results <- cbind(results, criterion = "3b.2", k = 3, n = 20, divergent = 0)
  results <- rbind(results, transform(results[1, ], criterion = "3b.1"))
  table <- functions$summarise_study(results)$information_rate
  expect_equal(table$datasets, c(3, 3))
  expect_equal(table$estimate, c(7, 7))
  expect_equal(table$lowest, c(6, 6))
  expect_equal(table$highest, c(8, 8))
  expect_equal(table$expected, c(7, NA)) # flat_r, independent_partial_r
})

## One growing dataset of a row of the plan
grown <- function(i) {
  data_of(nested, names(nested$arguments)[(i - 1) * length(methods) + 1])
}

test_that("a dataset grows as the plan says, and within bridge sampling's limits", {
  for (i in seq_len(nrow(plan))) {
    data <- grown(i)
    n <- data$steps$n
    k <- data$steps$k
    expect_equal(range(n), c(plan$arg_from_n[i], plan$arg_to_n[i]))
    expect_length(n, plan$arg_steps[i])
    expect_equal(vapply(data$observed, nrow, 1), n)
    expect_equal(vapply(data$observed, ncol, 1), k + 1) # with y
    # every step is the first people and predictors of the last one
    all <- data$observed[[length(n)]][-1]
    expect_true(all(mapply(
      function(observed, n, k) {
        identical(observed[-1], all[seq_len(n), seq_len(k), drop = FALSE])
      },
      data$observed,
      n,
      k
    )))
    # the larger model is true in 3b.6 and 3b.10
    expect_identical(
      data$larger_is_true,
      plan$label_criterion[i] %in% c("3b.6", "3b.10")
    )
    expect_equal(
      data$in_both,
      sum(!is.na(plan[i, c("arg_x1", "arg_x2", "arg_x3")]))
    )
    expect_true(all(diff(n) > 0 & diff(k) >= 0))
    expect_true(all(k > data$in_both & k <= 90 & n > k + 1))
    if (is.na(plan$arg_k_grows[i])) {
      expect_equal(k, rep(data$in_both + plan$arg_tested[i], length(n)))
    } else {
      expect_equal(
        k,
        floor(if (plan$arg_k_grows[i] == "n/4") n / 4 else sqrt(n))
      )
    }
  }
})

test_that("every step compares two nested models on the same data", {
  opened <- open_plan("3b_nested_models") # its functions change here
  opened$functions$log_bayes_factor <- function(model_a, model_b) {
    tibble::tibble(
      log_bf = nrow(model_a$data),
      nested = identical(model_a$data, model_b$data) &&
        all(model_a$predictors %in% model_b$predictors),
      tested = length(model_b$predictors) - length(model_a$predictors)
    )
  }
  sees <- function(formula, data, ...) {
    list(data = data, predictors = all.vars(formula)[-1])
  }
  for (i in seq_len(nrow(plan))) {
    data <- grown(i)
    one <- opened$functions$evidence_as_data_grow(data, sees)
    expect_true(all(one$other$nested))
    expect_equal(one$other$tested, data$steps$k - data$in_both)
    # the evidence is for the true model
    sign <- if (data$larger_is_true) -1 else 1
    expect_equal(one$measured$log_bf_true, sign * data$steps$n)
  }
})

test_that("the slopes in the data are those of the plan, or in 3b.10 what R-squared needs", {
  data <- withr::with_seed(
    1,
    study$growing_data(
      50,
      1e5,
      2,
      x1 = 0.2,
      x2 = 0,
      tested = 1,
      tested_slope = 0.15
    )
  )
  expect_equal(
    unname(coef(lm(y ~ ., data$observed[[2]]))),
    c(0, 0.2, 0, 0.15),
    tolerance = 0.05
  )

  # 3b.10: together they explain the same, however many there are
  data <- withr::with_seed(
    1,
    study$growing_data(
      2500,
      40000,
      3,
      k_grows = "sqrt(n)",
      total_r_squared = 0.2
    )
  )
  for (observed in data$observed[-1]) {
    fit <- lm(y ~ ., observed)
    expect_equal(summary(fit)$adj.r.squared, 0.2, tolerance = 0.1)
    slope <- sqrt(0.25 / (ncol(observed) - 1))
    expect_equal(mean(coef(fit)[-1]) / slope, 1, tolerance = 0.05)
  }
})

## 50 datasets whose log Bayes factors grow with log n: with this slope on average
grown_evidence <- function(criterion, slope, methods = "flat_r") {
  row <- plan[plan$label_criterion == criterion, ][1, ]
  names(row) <- sub("^(arg|label)_", "", names(row))
  results <- merge(
    row,
    expand.grid(n = c(50, 500, 5000), dataset = 1:50, method = methods)
  )
  results$log_bf_true <- (slope + qnorm(ppoints(50))[results$dataset]) *
    log(results$n)
  results
}

test_that("a target is a tenth of the rate, or of the slope when only its sign matters", {
  target <- function(...) {
    study$mcse_of_growth(grown_evidence(...), 0.051)$target
  }
  for (criterion in c("3b.9", "3b.10")) {
    expect_equal(target(criterion, 2), 0.1 * 2)
    expect_equal(target(criterion, -2), 0.1 * 2)
    expect_equal(target(criterion, 0.1), 0.051)
  }
  expect_equal(target("3b.8", 2, "joint_partial_r"), 0.1 * 2)
  expect_equal(
    target("3b.8", 2, c("flat_r", "flat_r_squared")),
    0.051 * c(1 / 4, 1 / 2)
  )
  expect_equal(target("3b.6", 2), 0.051 * (log(1.0225) / 2 - log(10) / 9000)) # from 500 to 5000
  expect_equal(target("3b.3", 2), 0.051 / 2) # the rate is 1/2, whatever the slope
  # every method has its own rate
  expect_equal(
    target("3b.5", 2, c("flat_r", "flat_r_squared")),
    0.051 * c(1 / 2, 1)
  )
})

test_that("the MCSE is that of the mean of one slope per dataset", {
  results <- grown_evidence("3b.3", 0.7)
  slopes <- vapply(
    split(results, results$dataset),
    function(one) coef(lm(log_bf_true ~ log(n), one))[[2]],
    numeric(1)
  )
  expect_equal(study$growth_per_dataset(results)$growth, unname(slopes))
  now <- study$mcse_of_growth(results, 0.051)
  expect_equal(now$precision, sd(slopes) / sqrt(50))
  # what is needed is a number of datasets, not of steps
  expect_equal(
    now$needed,
    SimScheduler::datasets_needed(now$precision, now$target, 50)
  )
})

test_that("3b.6: the evidence is measured per person, over the last step", {
  results <- grown_evidence("3b.6", 0)
  results$log_bf_true <- (results$n * 0.01)^2 # the first step does not count
  growth <- study$growth_per_dataset(results[sample(nrow(results)), ])$growth
  expect_equal(growth, rep((50^2 - 5^2) / 4500, 50))
})

test_that("the results table has every slope, next to the rate that is expected", {
  results <- merge(
    plan,
    expand.grid(method = methods, dataset = 1:4, n = c(50, 500, 5000))
  )
  names(results) <- sub("^(arg|label)_", "", names(results))
  results$k <- 10
  results$log_bf_true <- c(-1, 0.5, 1, 1.5)[results$dataset] * log(results$n)
  results$divergent <- 0
  slopes <- study$summarise_study(results)$growth
  per_person <- slopes$criterion == "3b.6"
  expect_equal(slopes$per, ifelse(per_person, "person", "log n"))
  expect_equal(slopes$estimate, ifelse(per_person, 0.5 * log(10) / 4500, 0.5))
  expect_equal(slopes$share_that_grew, rep(0.75, nrow(slopes)))
  expected <- function(criterion, tested, method) {
    slopes$expected[
      slopes$criterion == criterion &
        slopes$tested %in% tested &
        slopes$method == method
    ]
  }
  expect_equal(expected("3b.4", 3, "flat_r"), 1.5)
  expect_equal(expected("3b.5", 3, "flat_r"), 0.5)
  expect_equal(expected("3b.5", 3, "flat_r_squared"), 1)
  for (method in setdiff(methods, c("flat_r", "flat_r_squared"))) {
    expect_equal(expected("3b.5", 3, method), 1.5)
  }
  expect_equal(
    unique(slopes$expected[per_person]),
    log(1.0225) / 2 - log(10) / 9000
  )
  grows <- function(method) {
    rows <- slopes[slopes$criterion == "3b.8" & slopes$method == method, ]
    rows$expected[match(c("n/4", "sqrt(n)"), rows$k_grows)]
  }
  expect_equal(grows("flat_r"), c(1 / 4, 3 / 8))
  expect_equal(grows("flat_r_squared"), c(1 / 2, 3 / 4))
  for (method in setdiff(methods, c("flat_r", "flat_r_squared"))) {
    expect_equal(grows(method), c(NA_real_, NA_real_))
  }
  expect_true(all(is.na(slopes$expected[
    slopes$criterion %in% c("3b.9", "3b.10")
  ])))
})

test_that("3b.7: the prior settles down as n grows, for every prior", {
  opened <- open_plan("3b_prior_as_n_grows")
  expect_length(opened$arguments, 4)
  withr::local_seed(3)
  for (task in names(opened$arguments)) {
    data <- data_of(opened, task)
    expect_equal(range(data$n), c(30, 100000))
    expect_equal(nrow(data$x), 100000)
    one <- analysis_of(opened, task, data)
    expect_equal(one$measured$n, data$n)
    # at the last step; 1 in 100 is just above it
    expect_lt(tail(one$measured$gap, 1), 1.2 * one$other$chance_gap[1])
  }
  results <- data.frame(
    prior = "flat_r",
    k = 3,
    n = c(30, 30, 100),
    gap = c(0.02, 0.01, 0.005)
  )
  table <- opened$functions$summarise_study(cbind(
    results,
    chance_gap = 0.014
  ))[[1]]
  expect_equal(table$mean_gap, c(0.015, 0.005))
  expect_equal(table$share_below_chance, c(0.5, 1))
})
