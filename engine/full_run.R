## =====================================================================
##  A full run from start to finish (run_all.R calls full_run())
##
##    1. from scratch, if asked (always for the smoke test and the dry run)
##    2. one commit of the package under test per run
##    3. what the workers share, built once (prepare_models())
##    4. the scheduler: every batch of every part the studies declare
##       (engine/workers/scheduler.R); with VALIDATION_FIRST_ROUND=1 the run
##       stops here, after every cell's first round, with the estimate of
##       what is left
##    5. the pipeline: every study's results, from the saved batches (_targets.R)
##    6. which results there are, and the check of them
##       (engine/tests/check_results.R)
##
##  `requested`: the studies to run (their codes, as "3a"), or none for all.
##  A study's steps in the pipeline end in _<study>, so tar_make() can run
##  one study's steps alone.
## =====================================================================

full_run <- function(requested = character(0)) {
  started <- Sys.time()
  fresh <- identical(Sys.getenv("VALIDATION_FRESH"), "1")
  refuse_clashing_requests(requested, fresh)

  ## 1. From scratch: always for the smoke test, on request for a real run
  if (smoke || fresh) unlink(c(store, file.path(results_root, "studies")), recursive = TRUE)
  # a recording run replaces every recording, so none is left from an older
  # design or package (engine/tests/dry_run.R)
  if (recording) unlink(recordings_folder, recursive = TRUE)

  ## 2. One commit of the package under test per run
  package_commit <- utils::packageDescription(tested_package)$RemoteSha %||%
    "not installed from GitHub"
  keep_to_one_commit(package_commit, store)

  ## 3. What the workers share, built before any of them starts
  ## (<project>/settings/settings.R): done here, once, so no worker's own
  ## compile rebuilds a shared file under another
  prepare_models()

  ## 4. The scheduler: every part the studies declare
  parts <- parts_to_run(declared_parts, requested)
  all_done <- run_parts(
    parts$until_target, parts$once, store, budget_of_run(),
    # the dry run samples nothing: every batch in this process
    workers = if (dry) 0 else worker_count(),
    spent_elsewhere = pipeline_core_hours(store),
    one_extension = smoke,
    first_round = first_round
  )
  if (!all_done) {
    stop(
      "Stopped: what the run still expects to cost does not fit the budget. Every finished ",
      "batch is saved. To go on, raise the budget (run_budget, <project>/settings/settings.R) ",
      "or change a target (<project>/settings/stopping_rule.R, or a study's deltas), and start ",
      "again: the run continues where it was. The study results are made only when every ",
      "cell is done.",
      call. = FALSE
    )
  }
  # the first round only: the results wait for the run's end
  if (first_round) {
    cli::cli_alert_info(paste(
      "Stopped after the first round. To continue, run the same command without",
      "VALIDATION_FIRST_ROUND=1: the first round's batches are kept."
    ))
    return(invisible())
  }

  ## 5. The pipeline: every study's results. The batches the scheduler ran
  ## are read from the store (batch_rows(), engine/workers/batches.R), not run
  ## again; what is left takes seconds
  if (length(requested) == 0) {
    targets::tar_make(store = store)
  } else {
    targets::tar_make(names = tidyselect::ends_with(!!paste0("_", requested)), store = store)
  }

  ## 6. Which results there are, and the check of them
  results_folder <- file.path(results_root, "studies")
  list_results(results_folder)
  studies_run <- if (length(requested) > 0) {
    requested
  } else {
    unique(vapply(declared_parts, `[[`, "", "study"))
  }
  check_results(results_folder, studies_run, package_commit, smoke)

  minutes <- one_decimal(as.numeric(difftime(Sys.time(), started, units = "mins")))
  cli::cli_alert_success("Run took {minutes} minutes.")
}


## ---- The steps -----------------------------------------------------------------------

## Stops for kinds of run that do not go together
refuse_clashing_requests <- function(requested, fresh) {
  if (fresh && length(requested) > 0) {
    stop(
      "VALIDATION_FRESH=1 starts the whole validation from scratch: run it without ",
      "naming studies. To redo one study, mark its steps outdated first, ",
      "targets::tar_invalidate(names = tidyselect::ends_with(\"_<study>\")), then ",
      "Rscript run_all.R <study>."
    )
  }
  if (dry && recording) stop("VALIDATION_DRY=1 replays recordings; it cannot also record them.")
  if (recording && !smoke) {
    stop(
      "Recordings for the dry run come from a smoke test: VALIDATION_SMOKE=1 VALIDATION_RECORD=1"
    )
  }
}

## The store remembers the commit of the package under test (tested_package,
## <project>/settings/settings.R) it was started with: continuing with
## another would mix two versions in one results file, so that stops the run
keep_to_one_commit <- function(package_commit, store) {
  commit_file <- file.path(store, paste0(tested_package, "_commit"))
  if (!file.exists(commit_file)) {
    dir.create(store, recursive = TRUE, showWarnings = FALSE)
    writeLines(package_commit, commit_file)
    return(invisible())
  }
  started_with <- readLines(commit_file)
  if (!identical(started_with, package_commit)) {
    stop(
      "This run was started with ", tested_package, " ", started_with, "; installed now is ",
      package_commit, ". Continuing would mix the two in the results. Install the ",
      "first again (renv::restore()), or start from scratch: VALIDATION_FRESH=1 Rscript run_all.R"
    )
  }
}

## The parts to run, of all `declared` ones (engine/study_form.R): every part,
## or those of the requested studies, with the parts their results also use
## (`needs`), so a study run alone gives the same results as in a full run.
##   until_target   the parts that run until their targets are reached
##   once           the batches of the parts that run once
parts_to_run <- function(declared, requested = character(0)) {
  unknown <- setdiff(requested, vapply(declared, `[[`, "", "study"))
  if (length(unknown) > 0) {
    stop("No study ", paste(unknown, collapse = ", "), " in ", project, call. = FALSE)
  }
  if (length(requested) > 0) {
    wanted <- names(Filter(function(part) part$study %in% requested, declared))
    needed <- unlist(lapply(declared[wanted], `[[`, "needs"))
    declared <- declared[names(declared) %in% c(wanted, needed)]
  }
  until_target <- Filter(function(part) !is.null(part$cells), declared)
  for (name in names(until_target)) until_target[[name]]$name <- name
  once <- lapply(Filter(function(part) !is.null(part$batches), declared), `[[`, "batches")
  list(until_target = until_target, once = once)
}

## The budget, in core hours: the project's (run_budget,
## <project>/settings/settings.R), or for one run
## VALIDATION_BUDGET_CORE_HOURS=3000
budget_of_run <- function() {
  given <- Sys.getenv("VALIDATION_BUDGET_CORE_HOURS")
  if (!nzchar(given)) return(run_budget)
  budget <- suppressWarnings(as.numeric(given))
  if (is.na(budget)) stop("VALIDATION_BUDGET_CORE_HOURS is not a number: ", given, call. = FALSE)
  budget
}

## The core hours the pipeline's own steps have cost so far (a run that
## continues): every step's seconds, times the cores a batch keeps busy
pipeline_core_hours <- function(store) {
  if (!file.exists(file.path(store, "meta", "meta"))) return(0)
  steps <- targets::tar_meta(fields = c("type", "seconds"), store = store)
  sum(steps$seconds[steps$type %in% c("stem", "branch")], na.rm = TRUE) * cores_per_batch / 3600
}

## Every results file there is, with when and with what it was made
list_results <- function(results_folder) {
  for (file in sort(list.files(results_folder, pattern = "^study_.*[.]rds$", full.names = TRUE))) {
    setup <- readRDS(file)$setup
    name <- basename(file)
    version <- setup[[tested_package]]
    package_short <- substr(setup[[paste0(tested_package, "_commit")]], 1, 7)
    kind <- if (isTRUE(setup$smoke)) " (smoke test)" else ""
    cli::cli_alert_info(paste(
      "{name}: finished {setup$finished}, commit {setup$commit},",
      "{tested_package} {version} ({package_short}){kind}"
    ))
  }
}
