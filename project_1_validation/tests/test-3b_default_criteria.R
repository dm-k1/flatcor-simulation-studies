root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
opened <- withr::with_dir(root, SimScheduler::read_study("3b_default_criteria"))
study <- opened$functions
plan <- opened$plan

test_that("every slope has its own group, over all its n", {
  groups <- split(plan, plan$measured_together)
  expect_length(groups, 56)
  for (group in groups) {
    expect_gt(nrow(group), 2)
    expect_false(anyDuplicated(group$n) > 0)
    # growing k: the number of predictors differs with n; a rate: only n does
    same <- setdiff(names(group), c("n", "task", if (group$generate[1] == "growing_k") "k"))
    expect_true(all(vapply(group[same], function(x) length(unique(x)) == 1, NA)))
  }
})

test_that("each kind of row gives nested models on data of the plan's size", {
  compares_models <- plan$generate != "sample_covariance"
  for (i in which(!duplicated(plan[c("generate", "setting", "growth", "k")]) & compares_models)) {
    condition <- opened$conditions[[i]]
    case <- study[[condition$generate]](condition, 1)
    expect_equal(dim(case$x), c(condition$n, condition$k))
    small <- if (condition$generate == "set_r_squared") case$b else case$a
    large <- if (condition$generate == "set_r_squared") case$a else case$b
    expect_length(small, condition$k_small)
    expect_true(all(small %in% large))
    expect_equal(large, colnames(case$x))
    if (condition$generate == "growing_k") {
      expect_equal(
        condition$k,
        floor(eval(str2lang(sub("k = ", "", condition$growth)), condition["n"]))
      )
    }
  }
})

## Log Bayes factors that grow with log n, with this slope
group_rows <- function(item, slope, method = "flat_r") {
  group <- plan[plan$item == item & plan$method == method, ]
  group <- group[group$measured_together == group$measured_together[1], ]
  results <- group[rep(seq_len(nrow(group)), each = 50), ]
  results$log_bf_true <- slope * log(results$n) + rep(qnorm(ppoints(50)), nrow(group))
  results
}

test_that("a direction's target is a share of its slope, and at least the plan's", {
  target <- function(...) study$mcse_of_slope(group_rows(...))$target
  expect_equal(target("3b.6", 2), 0.1 * 2)
  expect_equal(target("3b.6", -2), 0.1 * 2)
  expect_equal(target("3b.6", 0.1), 0.051)
  expect_equal(target("3b.3", 2), 0.0255) # a rate: the plan's
})

test_that("the slope and its MCSE are the same every time, whatever else is measured", {
  results <- group_rows("3b.8", 0.7)
  slope <- study$slope_of_medians(results)
  expect_equal(slope$estimate, 0.7)
  expect_gt(slope$mcse, 0)
  expect_identical(study$slope_of_medians(results), slope)
})

test_that("3b.7: the prior settles down as n grows, for every prior", {
  tasks <- which(plan$item == "3b.7")
  expect_length(tasks, 12)
  results <- dplyr::bind_rows(lapply(tasks, function(i) {
    condition <- opened$conditions[[i]]
    cbind(plan[i, ], study$analyse(condition, study$sample_covariance(condition, 1), 1))
  }))
  results[c("log_bf", "log_bf_true", "error", "divergent")] <- NA_real_
  table <- study$summarise_study(results)
  gaps <- table$intrinsic_consistency
  expect_equal(nrow(gaps), 12)
  largest <- gaps[gaps$n == 100000, ]
  expect_true(all(largest$gap < 1.2 * largest$chance_gap)) # 1 in 100 is just above it
  expect_equal(nrow(table$slopes), 0) # no slopes in these rows, and no error
})

test_that("the results tables have every slope, against the rate that is expected", {
  tasks <- plan[!plan$generate %in% c("set_r_squared", "sample_covariance"), ]
  results <- tasks[rep(seq_len(nrow(tasks)), each = 3), ]
  results$log_bf_true <- 0.5 * log(results$n) + c(-1, 0, 1)
  results$log_bf <- results$log_bf_true
  results$error <- 0.01
  results$divergent <- 0
  results$dataset <- 1:3
  table <- study$summarise_study(results)
  expect_equal(nrow(table$slopes), 56)
  expect_equal(table$slopes$estimate, rep(0.5, 56))
  expect_equal(nrow(table$medians), nrow(tasks))
  expected <- function(item, method, q) {
    slopes <- table$slopes
    slopes$expected[slopes$item == item & slopes$method == method & slopes$q %in% q]
  }
  expect_equal(expected("3b.4", "flat_r", 3), 1.5)
  expect_equal(expected("3b.5", "flat_r", 3), 0.5)
  expect_equal(expected("3b.5", "flat_r_squared", 3), 1)
  expect_equal(expected("3b.5", "joint_partial_r", 3), 1.5)
  expect_true(all(is.na(table$slopes$expected[table$slopes$item %in% c("3b.6", "3b.8", "3b.9")])))
})
