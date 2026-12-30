## =====================================================================
##  The smoke test: a small run of every study, with real fits
##    Rscript ci/smoke_test.R
##
##  It copies the code to cache/smoke/, makes the studies there small, and runs
##  run.R as a real run does. A small study has the rows of its `small` design
##  (or all of them), with a few datasets each. So it shows that everything
##  works, not what the results are. Then it checks that
##    - every study is done and makes its results tables, and no fit failed
##    - the numbers are right where the answer is known: a Bayes factor of 1 in
##      3b.1, and the slopes of one large dataset in 2b
##    - a second run finds nothing to do
##    - one dataset per study gives the same numbers when it is run again: the
##      last of the first batch, so the datasets before it changed nothing
## =====================================================================

library(SimScheduler)


## ---- Small studies ----------------------------------------------------------

## The study's file, with simulation() changed: the design is `small` when there
## is one, a task has a few datasets, and a stopping rule is so wide that those
## are nearly always enough. Everything else stays the same, so the same code
## runs. The comments get lost, which changes nothing
make_small <- function(file) {
  code <- as.list(parse(file, keep.source = FALSE, encoding = "UTF-8"))
  end <- length(code)
  call <- code[[end]]
  if (!identical(call[[1]], quote(simulation))) {
    stop(file, " does not end with simulation()")
  }
  if (!is.null(call$small)) {
    call$design <- call$small
    call$small <- NULL
  }
  # a batch of two datasets and one of one; 3b's nested models, the slowest, run
  # in batches of one in a real run too, so there two datasets show as much
  call$batch <- min(eval(call$batch), 2)
  if (is.null(call$stop_rule)) {
    call$datasets_needed <- 1
  } else {
    few <- if (call$batch == 1) 2 else 3
    call$first_datasets <- min(eval(call$first_datasets), few)
    call$target <- 10
  }
  code[[end]] <- call
  writeLines(unlist(lapply(code, deparse)), file)
}

copy_with_small_studies <- function(folder) {
  unlink(folder, recursive = TRUE)
  code <- system2("git", c("ls-files", "run.R", "project_*"), stdout = TRUE)
  code <- code[!grepl("/results/", code)]
  for (file in code) {
    dir.create(
      dirname(file.path(folder, file)),
      recursive = TRUE,
      showWarnings = FALSE
    )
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
  for (file in Sys.glob(file.path(folder, "project_*", "studies", "*.R"))) {
    make_small(file)
  }
}


## ---- The run and the checks -------------------------------------------------

run <- function() {
  if (system2("Rscript", "run.R") != 0) stop("run.R failed: see above")
}

saved_batches <- function() {
  files <- Sys.glob(c(
    "project_*/batches/*/*/batches.rds",
    "project_*/batches/*/*/*/batches.rds"
  ))
  stats::setNames(file.mtime(files), files)
}

## It has results, and its tables can be made
check_finished <- function(study_file) {
  study <- tools::file_path_sans_ext(basename(study_file))
  results <- file.path(
    dirname(dirname(study_file)),
    "results",
    "per_dataset",
    paste0(study, ".csv")
  )
  if (!file.exists(results)) {
    stop(study, " is not finished")
  }
  message(study, ": ", length(summarise_results(study)), " results tables")
}

## The last dataset of the first batch gives the same numbers when it is run
## again
check_same_again <- function(study) {
  all <- read_results(study)
  first <- all$task[1]
  method <- if ("method" %in% names(all)) all$method[1]
  saved <- read_batch(study, first, 1, method)$results
  dataset <- max(saved$dataset)
  saved <- as.data.frame(saved[saved$dataset == dataset, ])
  again <- as.data.frame(run_one(study, first, dataset, method)$results)
  same <- intersect(names(saved), names(again))
  same <- same[vapply(saved[same], is.numeric, NA)]
  comparison <- all.equal(saved[same], again[same], check.attributes = FALSE)
  if (length(same) == 0 || !isTRUE(comparison)) {
    stop(
      study,
      ": dataset ",
      dataset,
      " of ",
      first,
      " is not the same again: ",
      toString(comparison)
    )
  }
  message(study, ": dataset ", dataset, " the same again")
}

## In a real run another dataset takes the place of a failed one. Here none may
## fail
check_failed <- function() {
  files <- Sys.glob("project_*/progress/*.csv")
  if (length(files) != length(Sys.glob("project_*/studies/*.R"))) {
    stop("Not every study has its progress in project_*/progress/")
  }
  for (file in files) {
    progress <- utils::read.csv(file)
    failed <- progress$task[progress$failed > 0]
    if (length(failed) > 0) {
      stop("Datasets failed in ", file, ": ", toString(unique(failed)))
    }
  }
}

## 3b.1: with n = k + 1 the data say nothing, so the log Bayes factor is exactly
## 0. Not with independent partial correlations: its answer differs per dataset
## So far at most 0.08, depending on the processor: such a perfect fit is hard
## to sample
check_known_bayes_factors <- function() {
  results <- read_results("3b_fixed_r_squared")
  known <- results[
    results$criterion == "3b.1" & results$method != "independent_partial_r",
  ]
  largest <- max(abs(known$log_bf))
  if (nrow(known) == 0 || !isTRUE(largest < 0.2)) {
    stop(
      "3b.1: no results, or a log Bayes factor that must be 0 is ",
      signif(largest, 3),
      " away from it"
    )
  }
  message(
    "3b.1: ",
    nrow(known),
    " log Bayes factors, at most ",
    signif(largest, 2),
    " from 0"
  )
}

## 2b: with 10,000 people the standard error is 0.01, so 0.05 is far too much
## for chance
check_known_slopes <- function() {
  results <- read_results("2b_estimation")
  known <- results[results$n == 10000, ]
  largest <- max(abs(known$estimate - known$truth))
  if (nrow(known) == 0 || !isTRUE(largest < 0.05)) {
    stop(
      "2b: no results, or with 10,000 people a slope is ",
      signif(largest, 3),
      " away from the truth"
    )
  }
  message(
    "2b: ",
    nrow(known),
    " known slopes, at most ",
    signif(largest, 2),
    " away"
  )
}

copy_with_small_studies("cache/smoke")
setwd("cache/smoke")
run()
check_failed()
before <- saved_batches()
run()
if (!identical(before, saved_batches())) {
  stop("A second run changed or added batches")
}
for (study_file in Sys.glob("project_*/studies/*.R")) {
  check_finished(study_file)
  check_same_again(tools::file_path_sans_ext(basename(study_file)))
}
check_known_bayes_factors()
check_known_slopes()
message("Smoke test passed")
