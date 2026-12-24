## =====================================================================
##  The scheduler: runs the tasks of one or more plans until each has enough
##
##  A task is a row of a plan, a batch some of its datasets, and a group the
##  tasks that are judged together (most often one). When the last batch of a
##  group is back, its study's judge() gives the Monte Carlo SE (MCSE) of each
##  quantity and its target. If one is short, the group gets the datasets it is
##  estimated to lack, at the end of the queue. No group waits for another.
##
##    workers           batches at the same time; 0: in this process
##    budget            core hours. The run stops when what it has spent and still
##                      expects is more; what is running is finished and saved
##    cores_per_batch   the cores one batch keeps busy
##    extra             what results also depend on, such as a program's version
##    max_failed        a task with more failed datasets is set aside
##    max_lost          times a batch may lose its worker before that
##    retry_failed      run the datasets that failed in earlier runs again
##    first_round_only  judge every group once, and report what is still needed
##
##  A run that stopped goes on where it was. Returns the progress table.
## =====================================================================
run_plans <- function(..., workers, budget, cores_per_batch = 1, extra = NULL, max_failed = 5,
                      max_lost = 3, retry_failed = FALSE, first_round_only = FALSE) {
  run <- new.env()
  run$studies <- lapply(c(...), open_study, retry_failed = retry_failed)
  names(run$studies) <- vapply(run$studies, `[[`, "", "folder")
  run$tasks <- do.call(c, unname(lapply(run$studies, `[[`, "tasks")))
  run$groups <- split(names(run$tasks), factor(
    vapply(run$tasks, `[[`, "", "group"), unique(vapply(run$tasks, `[[`, "", "group"))
  ))
  if (anyDuplicated(names(run$tasks))) stop("Two plans have the same name", call. = FALSE)
  run$status <- lapply(run$groups, function(ids) list(state = "waiting"))
  run$queue <- list() # batches waiting for a worker
  run$running <- list() # batches at a worker
  run$cores_per_batch <- cores_per_batch
  run$settings <- list(
    max_failed = max_failed, max_lost = max_lost, first_round_only = first_round_only
  )

  check_code(run, extra)
  for (group in names(run$groups)) next_step(run, group)
  if (length(run$queue) > 0) work(run, workers, budget)
  write_progress(run)
  report(run)
  invisible(progress_of(run))
}

work <- function(run, workers, budget) {
  # before the workers start, so they inherit it
  one_thread_each()
  for (study in run$studies) {
    prepare <- study$functions$prepare
    if (!is.null(prepare)) prepare(unname(lapply(study$tasks, `[[`, "design")))
  }
  pool <- start_workers(workers)
  on.exit(pool$stop())
  last_report <- Sys.time()
  over <- FALSE
  repeat {
    over <- over || hours_spent(run) + sum(hours_expected(run)) > budget
    if (over) run$queue <- list() # nothing new starts; what is running comes back
    while (length(run$queue) > 0 && length(run$running) < pool$size) {
      batch <- run$queue[[1]]
      run$queue <- run$queue[-1]
      run$running[[batch$id]] <- batch
      pool$start(batch)
    }
    if (length(run$running) == 0) break
    take_back(run, pool$next_back())
    if (difftime(Sys.time(), last_report, units = "mins") > 10) {
      report(run)
      last_report <- Sys.time()
    }
  }
  if (over) {
    message("Stopped: more than the budget of ", budget, " core hours is needed.")
    for (group in names(run$groups)) {
      if (run$status[[group]]$state == "running") run$status[[group]]$state <- "stopped"
    }
  }
}

## Linear algebra on one thread: a thread per core in every worker overloads the
## machine. A value set from outside is kept.
one_thread_each <- function() {
  threads <- c(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  unset <- threads[!nzchar(Sys.getenv(names(threads)))]
  if (length(unset) > 0) do.call(Sys.setenv, as.list(unset))
}


## ---- Does the code still belong to the saved batches? -----------------------------------

## Before anything runs: stops if the code, design, packages or `extra` of a task
## with saved batches changed, and leaves those batches as they are
check_code <- function(run, extra) {
  changed <- lapply(run$tasks, function(task) {
    functions <- run$studies[[dirname(task$folder)]]$functions
    tryCatch(
      check_task(functions$run_one, task$design, task$folder, extra),
      cached_stop = function(e) e$changed %||% "task.rds cannot be read"
    )
  })
  changed <- Filter(Negate(is.null), changed)
  if (length(changed) == 0) return(invisible())
  stop(
    "Nothing was run: saved batches belong to other code or another design.\n",
    paste0("  ", names(changed), ": ", vapply(changed, toString, ""), "\n"),
    "To run a task again, delete its folder in batches/. If the change cannot affect the\n",
    "results, delete only its task.rds, and the batches are kept.",
    call. = FALSE
  )
}

## cached() reads what `run_one` calls; this block itself computes nothing
check_task <- function(run_one, design, folder, extra) {
  withr::with_preserve_seed(suppressMessages(cached::cached(
    "task",
    {
      set.seed(1) # so the random state does not count
      run_one
      design
    },
    extra = extra, dir = folder, on_change = "stop", rerun = length(batch_files(folder)) == 0
  )))
  NULL
}


## ---- One group --------------------------------------------------------------------------

## A group with no batches out: run what it lacks, or judge it
next_step <- function(run, group) {
  ids <- run$groups[[group]]
  tasks <- run$tasks[ids]
  failed <- vapply(tasks, function(task) length(failed_datasets(task)), 1L)
  if (any(failed > run$settings$max_failed)) {
    return(set_aside(run, group, "too many datasets failed"))
  }
  batches <- unlist(lapply(ids, function(id) batches_missing(run, id)), recursive = FALSE)
  if (length(batches) > 0) {
    run$status[[group]]$state <- "running"
    run$queue <- c(run$queue, batches)
    return(invisible())
  }
  if (tasks[[1]]$row$stop != "mcse") return(finish(run, group))

  verdict <- judge_group(run, tasks)
  if (!is.null(verdict$problem)) return(set_aside(run, group, verdict$problem))
  run$status[[group]][c("mcse", "target")] <- verdict[c("mcse", "target")]
  if (verdict$mcse <= verdict$target) return(finish(run, group))

  for (id in ids) run$tasks[[id]]$wanted <- more_datasets(run$tasks[[id]], verdict)
  save_asked_for(run, tasks[[1]]$folder)
  if (run$settings$first_round_only) {
    run$status[[group]]$state <- "needs more"
  } else {
    next_step(run, group)
  }
}

## The MCSE and target of the quantity that is furthest from its target
judge_group <- function(run, tasks) {
  study <- run$studies[[dirname(tasks[[1]]$folder)]]
  plan <- dplyr::bind_rows(lapply(tasks, `[[`, "row"))
  seed <- seeds_of(study$name, tasks[[1]]$group, 0)
  table <- tryCatch(
    {
      rows <- dplyr::bind_rows(lapply(tasks, rows_of))
      withr::with_seed(seed, study$functions$judge(rows, plan))
    },
    error = identity
  )
  if (inherits(table, "error")) {
    return(list(problem = paste("judge() failed:", rlang::cnd_message(table))))
  }
  if (!is.data.frame(table)) return(list(problem = "judge() did not return a data frame"))
  usable <- c(table$mcse, table$target)
  if (NROW(table) == 0 || length(usable) != 2 * nrow(table) || !all(is.finite(usable)) ||
        any(table$target <= 0)) {
    return(list(problem = "judge() gave no usable mcse and target"))
  }
  worst <- which.max(table$mcse / table$target)
  list(mcse = table$mcse[worst], target = table$target[worst])
}

## An MCSE shrinks with the square root of the datasets, so a task needs
## datasets x (mcse / target)^2: what it lacks, in whole batches, at least one
more_datasets <- function(task, verdict) {
  lacking <- task$wanted * ((verdict$mcse / verdict$target)^2 - 1)
  task$wanted + task$batch * max(1, ceiling(lacking / task$batch))
}

finish <- function(run, group) {
  run$status[[group]]$state <- "done"
  datasets <- sum(vapply(run$tasks[run$groups[[group]]], `[[`, 1, "wanted"))
  message(group, ": done, ", datasets, " datasets")
}

## The other groups go on; this one's waiting batches do not
set_aside <- function(run, group, reason) {
  run$status[[group]]$state <- paste("set aside:", reason)
  run$queue <- Filter(function(batch) batch$group != group, run$queue)
  message(group, ": set aside, ", reason)
}


## ---- Batches ----------------------------------------------------------------------------

batches_missing <- function(run, id) {
  task <- run$tasks[[id]]
  datasets <- datasets_missing(task)
  parts <- unname(split(datasets, ceiling(seq_along(datasets) / task$batch)))
  files <- batch_file(task$folder, free_numbers(task$folder, length(parts)))
  Map(function(datasets, file) {
    list(
      id = file, task = id, group = task$group, file = file, lost = 0, design = task$design,
      run_one = run$studies[[dirname(task$folder)]]$functions$run_one,
      datasets = datasets, seeds = seeds_of(task$study, task$name, datasets)
    )
  }, parts, files, USE.NAMES = FALSE)
}

## A batch is back: save it, and if it was its group's last, take the next step
take_back <- function(run, back) {
  batch <- run$running[[back$id]]
  run$running[[back$id]] <- NULL
  aside <- function() startsWith(run$status[[batch$group]]$state, "set aside")

  if (!is.null(back$lost)) {
    batch$lost <- batch$lost + 1
    message(batch$id, ": lost, ", back$lost)
    if (batch$lost >= run$settings$max_lost && !aside()) {
      set_aside(run, batch$group, paste("a batch was lost", batch$lost, "times"))
    }
    if (!aside()) run$queue <- c(list(batch), run$queue)
    return(invisible())
  }

  save_batch(back$result, batch$file)
  run$tasks[[batch$task]]$datasets <- rbind(run$tasks[[batch$task]]$datasets, back$result$datasets)
  failed <- length(failed_datasets(run$tasks[[batch$task]]))
  if (failed > run$settings$max_failed && !aside()) {
    set_aside(run, batch$group, "too many datasets failed")
  }
  groups_out <- vapply(c(run$queue, run$running), `[[`, "", "group")
  if (!aside() && !batch$group %in% groups_out) next_step(run, batch$group)
  write_progress(run)
}

## One file per study, so the tasks of a group get their datasets in one step. A
## run that stops halfway then knows what it had asked for.
save_asked_for <- function(run, folder) {
  folder <- dirname(folder)
  file <- file.path(folder, "asked_for.csv")
  tasks <- run$studies[[folder]]$tasks
  now <- data.frame(
    task = vapply(tasks, `[[`, "", "name"),
    datasets = vapply(run$tasks[names(tasks)], `[[`, 1, "wanted")
  )
  if (file.exists(file)) { # rows that are not in the plan now
    before <- utils::read.csv(file, colClasses = c("character", NA))
    now <- rbind(now, before[!before$task %in% now$task, ])
  }
  write_whole(file, function(partial) utils::write.csv(now, partial, row.names = FALSE))
}


## ---- Cost and progress ------------------------------------------------------------------

in_hours <- function(run, seconds) seconds * run$cores_per_batch / 3600

hours_spent <- function(run) {
  in_hours(run, sum(vapply(run$tasks, function(task) sum(task$datasets$seconds), 1)))
}

## Per task: the datasets it lacks, times its median seconds per dataset. 0 while
## none is back, and for a task that is set aside.
hours_expected <- function(run) {
  vapply(run$tasks, function(task) {
    aside <- startsWith(run$status[[task$group]]$state, "set aside")
    if (aside || nrow(task$datasets) == 0) return(0)
    in_hours(run, length(datasets_missing(task)) * stats::median(task$datasets$seconds))
  }, 1)
}

progress_of <- function(run) {
  rows <- lapply(run$tasks, function(task) {
    status <- run$status[[task$group]]
    data.frame(
      study = task$study, task = task$name, judged_as = sub("^[^/]*/", "", task$group),
      stop = task$row$stop, status = status$state, asked_for = task$wanted,
      still_needed = length(datasets_missing(task)), failed = length(failed_datasets(task)),
      mcse = status$mcse %||% NA, target = status$target %||% NA,
      core_hours = in_hours(run, sum(task$datasets$seconds))
    )
  })
  do.call(rbind, unname(rows))
}

write_progress <- function(run) {
  progress <- progress_of(run)
  for (study in run$studies) {
    write_whole(study$progress_file, function(partial) {
      utils::write.csv(progress[progress$study == study$name, ], partial, row.names = FALSE)
    })
  }
}

report <- function(run) {
  states <- vapply(run$status, `[[`, "", "state")
  message(sprintf(
    "%d of %d groups done, %d set aside. Core hours: %.1f spent, about %.1f more expected.",
    sum(states == "done"), length(states), sum(startsWith(states, "set aside")),
    hours_spent(run), sum(hours_expected(run))
  ))
}
