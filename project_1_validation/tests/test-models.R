test_that("the Stan files in git are what flatcor and brms write now", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
  withr::with_dir(root, {
    tools <- new.env()
    sys.source("project_1_validation/models/compile.R", tools)
    stored <- lapply(tools$stan_files(), tools$read_stan)
    names(stored) <- sub("[.]stan$", "", basename(tools$stan_files()))
    now <- tools$stan_code_now()
  })
  # if not: write_stan_files(), models/compile.R
  expect_identical(stored[sort(names(stored))], now[sort(names(now))])
})
