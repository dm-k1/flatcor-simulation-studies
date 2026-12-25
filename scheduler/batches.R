## =====================================================================
##  Tasks and their batches
##
##  <project>/batches/<study>/
##    asked_for.csv         how many datasets each task has been given so far
##    <task>/task.rds       what cached() compares the code and design with
##    <task>/batch_001.rds  list(rows, datasets, master_seed): the results, and per
##                          dataset its seed, seconds and error (NA: it succeeded)
##
##  A task's datasets are numbered 1, 2, 3, ... It uses the first ones that
##  succeed, as many as it was asked for. So its results do not depend on the
##  order of the batches, their size, or whether the run was interrupted.
## =====================================================================

## ---- Running datasets -------------------------------------------------------------------

## One dataset of one task, once: makes the data and analyses them. The seed is all
## that differs from calling the study's two functions yourself.
run_dataset <- function(make_data, analyse, design, dataset, seed) {
  withr::with_seed(
    seed,
    {
      data <- make_data(design, dataset)
      list(data = data, rows = analyse(data, design, dataset))
    },
    .rng_kind = "Mersenne-Twister",
    .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )
}

## Several datasets of one task, one after the other; a failing one does not stop the
## others. This is all a worker does. It gets only what it is given, so both
## functions use `::`.
run_batch <- function(make_data, analyse, design, datasets, seeds) {
  results <- Map(
    function(dataset, seed) {
      started <- proc.time()[["elapsed"]]
      rows <- tryCatch(
        run_dataset(make_data, analyse, design, dataset, seed)$rows,
        error = identity
      )
      error <- if (inherits(rows, "error")) {
        rlang::cnd_message(rows)
      } else if (!is.data.frame(rows)) {
        "analyse() did not return a data frame"
      } else if (any(c("dataset", "task") %in% names(rows))) {
        "analyse() returned a column `dataset` or `task`: the scheduler adds these"
      } else {
        NA_character_
      }
      if (is.na(error)) {
        rows$dataset <- rep(dataset, nrow(rows))
      }
      seconds <- proc.time()[["elapsed"]] - started
      list(rows = if (is.na(error)) rows, info = data.frame(dataset, seed, seconds, error))
    },
    datasets,
    seeds
  )
  rows <- lapply(results, `[[`, "rows")
  list(
    # results that do not fit in one table are saved as they are: measuring reports it
    rows = tryCatch(dplyr::bind_rows(rows), error = function(e) rows),
    datasets = dplyr::bind_rows(lapply(results, `[[`, "info"))
  )
}

## The seed R starts each dataset with, from the master seed and the dataset's name.
## Not one per batch, so the batch size does not change the results. A study may
## set seeds of its own as well, from the same master seed (load_study()).
seeds_of <- function(master_seed, study, task, datasets) {
  seeds <- vapply(
    paste(study, task, datasets),
    function(name) {
      digest::digest2int(name, seed = as.integer(master_seed))
    },
    1L,
    USE.NAMES = FALSE
  )
  abs(seeds) %% .Machine$integer.max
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
  if (file.exists(file)) {
    stop(file, " exists already: is another run using this study?")
  }
  write_whole(file, function(partial) saveRDS(batch, partial))
}

## The smallest batch numbers without a file
free_numbers <- function(folder, how_many) {
  taken <- as.integer(gsub("\\D", "", basename(batch_files(folder))))
  utils::head(setdiff(seq_len(length(taken) + how_many), taken), how_many)
}


## ---- The state of a task ----------------------------------------------------------------

## The master seed of a study's saved batches (NULL: there are none)
saved_seed <- function(folder) {
  files <- Sys.glob(file.path(folder, "*", "batch_*.rds"))
  if (length(files) > 0) readRDS(files[1])$master_seed
}

## A study with its tasks as they are now, from the plan and the saved batches.
## `seed`: the master seed; NULL: that of the saved batches
open_study <- function(plan_file, seed = NULL, retry_failed = FALSE) {
  name <- sub("[.]csv$", "", basename(plan_file))
  project <- dirname(dirname(plan_file))
  folder <- file.path(project, "batches", name)
  plan <- read_plan(plan_file)
  saved <- saved_seed(folder)
  seed <- seed %||% saved %||% 0
  if (!is.null(saved) && saved != seed) {
    stop(
      folder,
      " has batches with master seed ",
      saved,
      ", not ",
      seed,
      ". Move or delete that folder to run the study with another seed.",
      call. = FALSE
    )
  }
  asked_file <- file.path(folder, "asked_for.csv")
  asked <- if (file.exists(asked_file)) utils::read.csv(asked_file, colClasses = c("character", NA))

  tasks <- lapply(seq_len(nrow(plan)), function(i) {
    row <- plan[i, ]
    started <- length(batch_files(file.path(folder, row$task))) > 0
    before <- if (row$precision_measure != "none" && started) {
      asked$datasets[match(row$task, asked$task)]
    }
    group <- if (is.na(row$measured_together)) row$task else row$measured_together
    task <- list(
      name = row$task,
      study = name,
      folder = file.path(folder, row$task),
      row = row,
      design = design_of(plan, i),
      group = paste0(name, "/", group),
      batch = row$batch,
      wanted = max(row$first, before, na.rm = TRUE)
    )
    task$datasets <- datasets_so_far(task$folder, retry_failed)
    task
  })
  names(tasks) <- paste0(name, "/", plan$task)
  list(
    name = name,
    plan_file = plan_file,
    seed = seed,
    folder = folder,
    functions = load_study(plan_file, seed),
    tasks = tasks,
    progress_file = file.path(project, "progress", paste0(name, ".csv")),
    results_file = file.path(project, "results", "per_dataset", paste0(name, ".csv"))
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
  if (nrow(rows) == 0) {
    return(NULL)
  }
  rows <- rows[rows$dataset %in% datasets_used(task), ]
  rows <- rows[order(rows$dataset), ]
  from_plan <- task$row[setdiff(names(task$row), names(rows))]
  cbind(rows, from_plan[rep(1, nrow(rows)), , drop = FALSE], row.names = NULL)
}


## ---- Looking at results -----------------------------------------------------------------

## `study` is its name, such as "1b_invariance", or its plan file; `task` as in the
## results and the progress file.

## One dataset again (or one that never ran), with the seeds it has in a run and the
## present code: list(data, rows). Saves nothing.
run_one <- function(study, task, dataset) {
  opened <- open_study(plan_file_of(study))
  task <- find_task(opened, task)
  seed <- seeds_of(opened$seed, opened$name, task$name, dataset)
  functions <- opened$functions
  run_dataset(functions[[task$design$data]], functions$analyse, task$design, dataset, seed)
}

## One saved batch, and the same datasets again. Saves nothing.
read_batch <- function(study, task, number) {
  opened <- open_study(plan_file_of(study))
  readRDS(batch_file(find_task(opened, task)$folder, number))
}

rerun_batch <- function(study, task, number) {
  opened <- open_study(plan_file_of(study))
  design <- find_task(opened, task)$design
  datasets <- read_batch(study, task, number)$datasets
  functions <- opened$functions
  run_batch(functions[[design$data]], functions$analyse, design, datasets$dataset, datasets$seed)
}

find_task <- function(opened, task) {
  opened$tasks[[paste0(opened$name, "/", task)]] %||%
    stop(opened$name, " has no task ", task, call. = FALSE)
}

## Every result of a study so far
read_results <- function(study) results_of(open_study(plan_file_of(study)))

results_of <- function(opened) {
  short <- sum(vapply(opened$tasks, function(task) length(datasets_missing(task)) > 0, NA))
  if (short > 0) {
    warning(short, " tasks do not have all their datasets yet", call. = FALSE)
  }
  dplyr::bind_rows(lapply(opened$tasks, rows_of))
}

## The final table of a study: results/per_dataset/<study>.csv, every row that
## analyse() gave, with its task and dataset (what run_one() needs) and design. The
## columns that hold tables themselves stay in the batches.
save_results <- function(study) {
  opened <- open_study(plan_file_of(study))
  rows <- results_of(opened)
  plan <- names(opened$tasks[[1]]$row)
  not_design <- plan[match("precision_measure", plan):length(plan)]
  first <- c("task", "dataset", intersect(plan, names(rows)))
  rows <- rows[setdiff(unique(c(first, names(rows))), setdiff(not_design, "task"))]
  rows <- cbind(master_seed = rep(opened$seed, nrow(rows)), rows[!vapply(rows, is.list, NA)])
  write_whole(opened$results_file, function(partial) {
    utils::write.csv(rows, partial, row.names = FALSE, na = "")
  })
  opened$results_file
}

## The results tables. `...`: what a study's summarise_study() takes besides its rows
summarise_plan <- function(study, ...) {
  opened <- open_study(plan_file_of(study))
  opened$functions$summarise_study(results_of(opened), ...)
}
