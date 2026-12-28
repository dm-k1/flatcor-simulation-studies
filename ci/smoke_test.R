## =====================================================================
##  The smoke test: a small run of every study, with real fits
##    Rscript ci/smoke_test.R
##
##  It copies the code to cache/smoke/, makes the plans there small, and runs
##  run.R as a real run does. Every kind of data and every method is in it, with a
##  few datasets each, so it shows that everything works, not what the results
##  are. Then it checks that
##    - every study is done and makes its results tables
##    - a second run finds nothing to do
##    - one dataset per study gives the same numbers when it is run again: the last of the
##      first batch, so the datasets before it changed nothing
## =====================================================================

library(SimScheduler)


## ---- Small plans ------------------------------------------------------------------------

## The smallest tasks that together have every function, every text (a prior, a criterion),
## and one predictor, two and more. A dataset that grows, does so in three steps up to 300
small_plan <- function(plan) {
  if ("arg_to_n" %in% names(plan)) {
    plan$arg_to_n <- pmin(plan$arg_to_n, 300)
    plan$arg_steps <- 3
  }
  texts <- plan[grepl("^(arg|label)_", names(plan)) & vapply(plan, is.character, NA)]
  k <- predictors(plan)
  texts$predictors <- c("one", "two", "more")[pmin(k, 3)]
  covers <- vapply(
    names(texts),
    function(name) paste(plan$generate, name, texts[[name]]),
    plan$generate
  )
  covers <- matrix(covers, nrow(plan)) # also when the plan has one row
  n <- if ("arg_to_n" %in% names(plan)) plan$arg_to_n else plan$arg_n
  seen <- character()
  keep <- integer()
  for (row in order(n * k)) {
    if (!all(covers[row, ] %in% seen)) {
      seen <- union(seen, covers[row, ])
      keep <- c(keep, row)
    }
  }
  plan <- plan[sort(keep), ]
  # a batch of two datasets and one of one; 3b's nested models, the slowest, run in batches of
  # one in a real run too, so there two datasets show as much
  plan$batch <- pmin(plan$batch, 2)
  plan$first <- pmin(plan$first, ifelse(plan$batch == 1, 2, 3))
  # so wide that the first datasets are nearly always enough
  plan$target <- ifelse(plan$target_type == "count", 1, 10)
  plan
}

## `arg_k`, or in 3b's nested models the slopes that are there and the tested ones
predictors <- function(plan) {
  if ("arg_k" %in% names(plan)) {
    return(plan$arg_k)
  }
  slopes <- rowSums(!is.na(plan[grepl("^arg_x", names(plan))]))
  if ("arg_tested" %in% names(plan)) {
    # when the predictors grow with n: at most n / 4
    slopes + ifelse(is.na(plan$arg_tested), plan$arg_to_n / 4, plan$arg_tested)
  } else {
    slopes
  }
}

copy_with_small_plans <- function(folder) {
  unlink(folder, recursive = TRUE)
  code <- system2("git", c("ls-files", "run.R", "project_*"), stdout = TRUE)
  code <- code[!grepl("/results/", code)]
  for (file in code) {
    dir.create(dirname(file.path(folder, file)), recursive = TRUE, showWarnings = FALSE)
    file.copy(file, file.path(folder, file))
  }
  # models that are compiled already; their dates say that they are up to date
  dir.create(file.path(folder, "cache"))
  if (dir.exists("cache/flatcor_models")) {
    file.copy(
      "cache/flatcor_models",
      file.path(folder, "cache"),
      recursive = TRUE,
      copy.date = TRUE
    )
  }
  for (file in Sys.glob(file.path(folder, "project_*", "plan", "*.csv"))) {
    plan <- utils::read.csv(file, na.strings = "", check.names = FALSE)
    plan[setdiff(c("first", "measured_together"), names(plan))] <- NA
    write_plan(small_plan(plan), file)
  }
}


## ---- The run and the checks -------------------------------------------------------------

run <- function() {
  if (system2("Rscript", "run.R") != 0) stop("run.R failed: see above")
}

saved_batches <- function() {
  files <- Sys.glob(c("project_*/batches/*/*/batches.rds", "project_*/batches/*/*/*/batches.rds"))
  stats::setNames(file.mtime(files), files)
}

check_study <- function(plan_file) {
  study <- tools::file_path_sans_ext(basename(plan_file))
  results <- file.path(dirname(dirname(plan_file)), "results", "per_dataset", paste0(study, ".csv"))
  if (!file.exists(results)) {
    stop(study, " is not finished")
  }
  tables <- summarise_plan(study)
  first <- read_results(study)$task[1]
  methods <- read_study(study)$plan$methods
  method <- if (!is.na(methods[1])) read_results(study)$method[1]
  saved <- read_batch(study, first, 1, method)$results
  dataset <- max(saved$dataset)
  saved <- as.data.frame(saved[saved$dataset == dataset, ])
  again <- as.data.frame(run_one(study, first, dataset, method)$results)
  same <- intersect(names(saved), names(again))
  same <- same[vapply(saved[same], is.numeric, NA)]
  different <- all.equal(saved[same], again[same], check.attributes = FALSE)
  if (length(same) == 0 || !isTRUE(different)) {
    stop(
      study,
      ": dataset ",
      dataset,
      " of ",
      first,
      " is not the same again: ",
      toString(different)
    )
  }
  message(study, ": ", length(tables), " results tables; dataset ", dataset, " the same again")
}

copy_with_small_plans("cache/smoke")
setwd("cache/smoke")
run()
before <- saved_batches()
run()
if (!identical(before, saved_batches())) {
  stop("A second run changed or added batches")
}
for (plan_file in Sys.glob("project_*/plan/*.csv")) {
  check_study(plan_file)
}
message("Smoke test passed")
