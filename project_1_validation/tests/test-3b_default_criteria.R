root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
plan_file <- "project_1_validation/plan/3b_default_criteria.csv"
study <- withr::with_dir(root, load_study(plan_file))
plan <- withr::with_dir(root, read_plan(plan_file))

test_that("every slope has its own group, over all its n", {
  groups <- split(plan, plan$measured_together)
  expect_length(groups, 56)
  for (group in groups) {
    expect_gt(nrow(group), 2)
    expect_false(anyDuplicated(group$n) > 0)
    # growing k: the number of predictors differs with n; a rate: only n does
    same <- setdiff(names(group), c("n", "task", if (group$data[1] == "growing_k") "k"))
    expect_true(all(vapply(group[same], function(x) length(unique(x)) == 1, NA)))
  }
})

test_that("each kind of row gives nested models on data of the plan's size", {
  compares_models <- plan$data != "sample_covariance"
  for (i in which(!duplicated(plan[c("data", "setting", "growth", "k")]) & compares_models)) {
    design <- design_of(plan, i)
    case <- study[[design$data]](design, 1)
    expect_equal(dim(case$x), c(design$n, design$k))
    small <- if (design$data == "set_r_squared") case$b else case$a
    large <- if (design$data == "set_r_squared") case$a else case$b
    expect_length(small, design$k_small)
    expect_true(all(small %in% large))
    expect_equal(large, colnames(case$x))
    if (design$data == "growing_k") {
      expect_equal(design$k, floor(eval(str2lang(sub("k = ", "", design$growth)), design["n"])))
    }
  }
})

## Log Bayes factors that grow with log n, with this slope
group_rows <- function(item, slope, method = "flat_r") {
  group <- plan[plan$item == item & plan$method == method, ]
  group <- group[group$measured_together == group$measured_together[1], ]
  rows <- group[rep(seq_len(nrow(group)), each = 50), ]
  rows$log_bf_true <- slope * log(rows$n) + rep(qnorm(ppoints(50)), nrow(group))
  rows
}

test_that("a direction's target is a share of its slope, and at least the plan's", {
  target <- function(...) study$mcse_of_slope(group_rows(...))$target
  expect_equal(target("3b.6", 2), 0.1 * 2)
  expect_equal(target("3b.6", -2), 0.1 * 2)
  expect_equal(target("3b.6", 0.1), 0.051)
  expect_equal(target("3b.3", 2), 0.0255) # a rate: the plan's
})

test_that("the slope and its MCSE are the same every time, whatever else is measured", {
  rows <- group_rows("3b.8", 0.7)
  slope <- study$slope_of_medians(rows)
  expect_equal(slope$estimate, 0.7)
  expect_gt(slope$mcse, 0)
  expect_identical(study$slope_of_medians(rows), slope)
})

test_that("3b.7: the prior settles down as n grows, for every prior", {
  tasks <- which(plan$item == "3b.7")
  expect_length(tasks, 12)
  rows <- dplyr::bind_rows(lapply(tasks, function(i) {
    design <- design_of(plan, i)
    cbind(plan[i, ], study$analyse(study$sample_covariance(design, 1), design, 1))
  }))
  rows[c("log_bf", "log_bf_true", "error", "divergent")] <- NA_real_
  table <- study$summarise_study(rows)
  gaps <- table$intrinsic_consistency
  expect_equal(nrow(gaps), 12)
  largest <- gaps[gaps$n == 100000, ]
  expect_true(all(largest$gap < 1.2 * largest$chance_gap)) # 1 in 100 is just above it
  expect_equal(nrow(table$slopes), 0) # no slopes in these rows, and no error
})

test_that("the results tables have every slope, against the rate that is expected", {
  tasks <- plan[!plan$data %in% c("set_r_squared", "sample_covariance"), ]
  rows <- tasks[rep(seq_len(nrow(tasks)), each = 3), ]
  rows$log_bf_true <- 0.5 * log(rows$n) + c(-1, 0, 1)
  rows$log_bf <- rows$log_bf_true
  rows$error <- 0.01
  rows$divergent <- 0
  rows$dataset <- 1:3
  table <- study$summarise_study(rows)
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
