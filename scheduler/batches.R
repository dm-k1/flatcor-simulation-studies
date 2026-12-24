## =====================================================================
##  Tasks and their batches
##
##  <project>/batches/<study>/
##    asked_for.csv         how many datasets each task has been given so far
##    <task>/task.rds       what cached() compares the code and design with
##    <task>/batch_001.rds  list(rows, datasets): the results, and per dataset
##                          its seed, seconds and error (NA: it succeeded)
##
##  A task's datasets are numbered 1, 2, 3, ... It uses the first ones that
##  succeed, as many as it was asked for. So its results do not depend on the
##  order of the batches, their size, or whether the run was interrupted.
## =====================================================================

## ---- Running datasets -------------------------------------------------------------------

## Runs some datasets of one task; a failing dataset does not stop the others.
## This is all a worker does. It gets only what it is given, so it uses `::`.
run_datasets <- function(run_one, design, datasets, seeds) {
  run_dataset <- function(dataset, seed) {
    started <- proc.time()[["elapsed"]]
    rows <- tryCatch(
      withr::with_seed(
        seed, run_one(design, dataset), .rng_kind = "Mersenne-Twister",
        .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection"
      ),
      error = identity
    )
    error <- NA_character_
    if (inherits(rows, "error")) {
      error <- rlang::cnd_message(rows)
    } else if (!is.data.frame(rows)) {
      error <- "run_one() did not return a data frame"
    } else if (any(c("dataset", "task") %in% names(rows))) {
      error <- "run_one() returned a column `dataset` or `task`: the scheduler adds these"
    } else {
      rows$dataset <- rep(dataset, nrow(rows))
    }
    seconds <- proc.time()[["elapsed"]] - started
    list(rows = if (is.na(error)) rows, info = data.frame(dataset, seed, seconds, error))
  }
  results <- Map(run_dataset, datasets, seeds)
  rows <- lapply(results, `[[`, "rows")
  list(
    # results that do not fit in one table are saved as they are: measuring reports it
    rows = tryCatch(dplyr::bind_rows(rows), error = function(e) rows),
    datasets = dplyr::bind_rows(lapply(results, `[[`, "info"))
  )
}

## The seed R starts a dataset with. A study may set its own seeds as well.
seeds_of <- function(study, task, datasets) {
  names <- paste(study, task, datasets)
  abs(vapply(names, digest::digest2int, 1L, USE.NAMES = FALSE)) %% .Machine$integer.max
}


## ---- Files ------------------------------------------------------------------------------

## Write under another name, then rename: a run that stops leaves no half files
write_whole <- function(file, write) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  partial <- tempfile(tmpdir = dirname(file), fileext = ".partial")
  write(partial)
  if (!file.rename(partial, file)) stop("Could not write ", file)
}

batch_file <- function(folder, number) file.path(folder, sprintf("batch_%03d.rds", number))

batch_files <- function(folder) list.files(folder, "^batch_[0-9]+[.]rds$", full.names = TRUE)

save_batch <- function(batch, file) {
  if (file.exists(file)) stop(file, " exists already: is another run using this study?")
  write_whole(file, function(partial) saveRDS(batch, partial))
}

## The smallest batch numbers without a file
free_numbers <- function(folder, how_many) {
  taken <- as.integer(gsub("\\D", "", basename(batch_files(folder))))
  utils::head(setdiff(seq_len(length(taken) + how_many), taken), how_many)
}


## ---- The state of a task ----------------------------------------------------------------

## A study with its tasks as they are now, from the plan and the saved batches
open_study <- function(plan_file, retry_failed = FALSE) {
  name <- sub("[.]csv$", "", basename(plan_file))
  project <- dirname(dirname(plan_file))
  folder <- file.path(project, "batches", name)
  plan <- read_plan(plan_file)
  asked_file <- file.path(folder, "asked_for.csv")
  asked <- if (file.exists(asked_file)) utils::read.csv(asked_file, colClasses = c("character", NA))

  tasks <- lapply(seq_len(nrow(plan)), function(i) {
    row <- plan[i, ]
    started <- length(batch_files(file.path(folder, row$task))) > 0
    before <- if (row$stop != "count" && started) asked$datasets[match(row$task, asked$task)]
    together <- row[["measured_together"]]
    task <- list(
      name = row$task, study = name, folder = file.path(folder, row$task), row = row,
      design = design_of(plan, i),
      group = paste0(name, "/", if (length(together) && !is.na(together)) together else row$task),
      batch = row$batch,
      wanted = max(row$first, before, na.rm = TRUE)
    )
    task$datasets <- datasets_so_far(task$folder, retry_failed)
    task
  })
  names(tasks) <- paste0(name, "/", plan$task)
  list(
    name = name, folder = folder, functions = load_study(plan_file), tasks = tasks,
    progress_file = file.path(project, "progress", paste0(name, ".csv"))
  )
}

## Every dataset that has run. One that failed and later succeeded counts once,
## as succeeded. With retry_failed, the failed ones count as not run.
datasets_so_far <- function(folder, retry_failed) {
  datasets <- dplyr::bind_rows(
    data.frame(dataset = numeric(), seed = numeric(), seconds = numeric(), error = character()),
    lapply(batch_files(folder), function(file) readRDS(file)$datasets)
  )
  datasets <- datasets[order(datasets$dataset, !is.na(datasets$error)), ]
  datasets <- datasets[!duplicated(datasets$dataset), ]
  if (retry_failed) datasets[is.na(datasets$error), ] else datasets
}

failed_datasets <- function(task) task$datasets$dataset[!is.na(task$datasets$error)]

## The datasets a task uses: the first that did not fail, as many as asked for
datasets_used <- function(task) {
  failed <- failed_datasets(task)
  utils::head(setdiff(seq_len(task$wanted + length(failed)), failed), task$wanted)
}

datasets_missing <- function(task) setdiff(datasets_used(task), task$datasets$dataset)

## A task's results: the rows of its datasets, with the columns of its plan row
rows_of <- function(task) {
  rows <- dplyr::bind_rows(lapply(batch_files(task$folder), function(file) readRDS(file)$rows))
  if (nrow(rows) == 0) return(NULL)
  rows <- rows[rows$dataset %in% datasets_used(task), ]
  rows <- rows[order(rows$dataset), ]
  from_plan <- task$row[setdiff(names(task$row), names(rows))]
  cbind(rows, from_plan[rep(1, nrow(rows)), , drop = FALSE], row.names = NULL)
}


## ---- Looking at results -----------------------------------------------------------------

## One saved batch: read_batch("1b_invariance", "flat_r_k3_n60", 2)
read_batch <- function(study, task, number) {
  file <- plan_file_of(study)
  name <- sub("[.]csv$", "", basename(file))
  readRDS(batch_file(file.path(dirname(dirname(file)), "batches", name, task), number))
}

## The same datasets again, with the same seeds and the present code. Saves nothing.
rerun_batch <- function(study, task, number) {
  opened <- open_study(plan_file_of(study))
  design <- opened$tasks[[paste0(opened$name, "/", task)]]$design
  datasets <- read_batch(study, task, number)$datasets
  run_datasets(opened$functions$run_one, design, datasets$dataset, datasets$seed)
}

## Every result of a study so far, and its results tables
read_results <- function(study) {
  opened <- open_study(plan_file_of(study))
  short <- sum(vapply(opened$tasks, function(task) length(datasets_missing(task)) > 0, NA))
  if (short > 0) warning(short, " tasks do not have all their datasets yet", call. = FALSE)
  dplyr::bind_rows(lapply(opened$tasks, rows_of))
}

summarise_plan <- function(study) {
  load_study(plan_file_of(study))$summarise_study(read_results(study))
}
