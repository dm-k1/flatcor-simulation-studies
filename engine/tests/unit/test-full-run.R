declared <- list(
  a1 = list(study = "1a", batches = data.frame(n = 1:2), needs = character(0)),
  b1 = list(study = "1b", cells = data.frame(n = 1), needs = "c-repeats"),
  c1 = list(study = "3a", cells = data.frame(n = 1), needs = character(0)),
  `c-repeats` = list(study = "3a", cells = data.frame(n = 1), needs = character(0))
)

test_that("without a request every part runs", {
  parts <- parts_to_run(declared)
  expect_named(parts$until_target, c("b1", "c1", "c-repeats"))
  expect_equal(parts$once, list(a1 = data.frame(n = 1:2)))
  expect_equal(parts$until_target$b1$name, "b1")
})

test_that("a study run alone brings the parts it needs, and no others", {
  parts <- parts_to_run(declared, "1b")
  expect_named(parts$until_target, c("b1", "c-repeats"))
  expect_length(parts$once, 0)
  expect_error(parts_to_run(declared, c("1b", "9z")), "No study 9z")
})

test_that("the budget is the project's, unless one is given for this run", {
  withr::local_envvar(VALIDATION_BUDGET_CORE_HOURS = NA)
  expect_identical(budget_of_run(), run_budget)
  withr::local_envvar(VALIDATION_BUDGET_CORE_HOURS = "3000")
  expect_equal(budget_of_run(), 3000)
  withr::local_envvar(VALIDATION_BUDGET_CORE_HOURS = "3,000")
  expect_error(budget_of_run(), "not a number")
})

test_that("a run never continues with another commit of the package", {
  store <- file.path(withr::local_tempdir(), "store")
  keep_to_one_commit("abc", store)
  expect_no_error(keep_to_one_commit("abc", store))
  expect_error(keep_to_one_commit("def", store), "started with")
})
