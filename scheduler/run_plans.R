## =====================================================================
##  The scheduler: runs the tasks of one or more plans until each has enough
##
##  A task is a row of a plan, a batch some of its datasets, and a group the
##  tasks that are measured together (most often one). When the last batch of a
##  group is back, two functions named in the plan are asked in turn:
##    1. `precision_measure`: how precise are the results now?
##    2. `sample_size_rule`: how many datasets would reach `precision_target`?
##  The datasets the group still lacks join the end of the queue, and once they
##  are back it is measured again. No group waits for another.
##
##    seed              the master seed: every other seed is made from it. Another one
##                      repeats the whole simulation with fresh random numbers
##    workers           batches at the same time; 0: in this process
##    budget            core hours. The run stops when what it has spent and still
##                      expects is more; what is running is finished and saved
##    cores_per_batch   the cores one batch keeps busy
##    extra             what results also depend on, such as a program's version
##    max_failed        a task with more failed datasets is set aside
##    max_lost          times a batch may lose its worker before that
##    retry_failed      run the datasets that failed in earlier runs again
##    first_round_only  measure every group once, and report what is still needed
##
##  A run that stopped goes on where it was. A study whose tasks are all done gets
##  its final table (save_results()). Returns the progress table.
## =====================================================================
run_plans <- function(
  ...,
  seed = 0,
  workers,
  budget,
  cores_per_batch = 1,
  extra = NULL,
  max_failed = 5,
  max_lost = 3,
  retry_failed = FALSE,
  first_round_only = FALSE
) {
  if (!is.numeric(seed) || length(seed) != 1 || !(seed %% 1 == 0) %in% TRUE) {
    stop("`seed` must be one whole number", call. = FALSE)
  }
  run <- new.env()
  run$seed <- seed
  run$studies <- lapply(c(...), open_study, seed = seed, retry_failed = retry_failed)
  names(run$studies) <- vapply(run$studies, `[[`, "", "folder")
  run$tasks <- do.call(c, unname(lapply(run$studies, `[[`, "tasks")))
  run$groups <- split(
    names(run$tasks),
    factor(
      vapply(run$tasks, `[[`, "", "group"),
      unique(vapply(run$tasks, `[[`, "", "group"))
    )
  )
  if (anyDuplicated(names(run$tasks))) {
    stop("Two plans have the same name", call. = FALSE)
  }
  run$status <- lapply(run$groups, function(ids) list(state = "waiting"))
  run$queue <- list() # batches waiting for a worker
  run$running <- list() # batches at a worker
  run$cores_per_batch <- cores_per_batch
  run$settings <- list(
    max_failed = max_failed,
    max_lost = max_lost,
    first_round_only = first_round_only
  )

  check_code(run, extra)
  for (study in run$studies) {
    save_asked_for(run, study$folder)
  }
  for (group in names(run$groups)) {
    next_step(run, group)
  }
  if (length(run$queue) > 0) {
    work(run, workers, budget)
  }
  write_progress(run)
  report(run)
  progress <- progress_of(run)
  for (study in run$studies) {
    if (all(progress$status[progress$study == study$name] == "done")) {
      message(study$name, ": all results in ", save_results(study$plan_file))
    }
  }
  invisible(progress)
}

work <- function(run, workers, budget) {
  # before the workers start, so they inherit it
  one_thread_each()
  pool <- start_workers(workers)
  on.exit(pool$stop())
  last_report <- Sys.time()
  over <- FALSE
  repeat {
    over <- over || hours_spent(run) + sum(hours_expected(run)) > budget
    # nothing new starts; what is running comes back
    if (over) {
      run$queue <- list()
    }
    while (length(run$queue) > 0 && length(run$running) < pool$size) {
      batch <- run$queue[[1]]
      run$queue <- run$queue[-1]
      run$running[[batch$id]] <- batch
      pool$start(batch)
    }
    if (length(run$running) == 0) {
      break
    }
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
      check_task(
        functions[[task$design$data]],
        functions$analyse,
        task$design,
        task$folder,
        extra
      ),
      cached_stop = function(e) e$changed %||% "task.rds cannot be read"
    )
  })
  changed <- Filter(Negate(is.null), changed)
  if (length(changed) == 0) {
    return(invisible())
  }
  stop(
    "Nothing was run: saved batches belong to other code or another design.\n",
    paste0("  ", names(changed), ": ", vapply(changed, toString, ""), "\n"),
    "To run a task again, delete its folder in batches/. If the change cannot affect the\n",
    "results, delete only its task.rds, and the batches are kept.",
    call. = FALSE
  )
}

## cached() reads what the two functions call; this block itself computes nothing
check_task <- function(make_data, analyse, design, folder, extra) {
  withr::with_preserve_seed(suppressMessages(cached::cached(
    "task",
    {
      set.seed(1) # so the random state does not count
      make_data
      analyse
      design
    },
    extra = extra,
    dir = folder,
    on_change = "stop",
    rerun = length(batch_files(folder)) == 0
  )))
  NULL
}


## ---- One group --------------------------------------------------------------------------

## A group with no batches out: run what it lacks, or measure it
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
  if (tasks[[1]]$row$precision_measure == "none") {
    return(finish(run, group))
  }

  now <- tryCatch(measure(run, tasks), error = identity)
  if (inherits(now, "error")) {
    return(set_aside(run, group, rlang::cnd_message(now)))
  }
  run$status[[group]][c("precision", "target")] <- now[c("precision", "target")]
  if (now$precision <= now$target) {
    return(finish(run, group))
  }

  rule <- sample_size_rule(
    run$studies[[dirname(tasks[[1]]$folder)]]$functions,
    tasks[[1]]$row$sample_size_rule
  )
  wanted <- tryCatch(
    vapply(tasks, function(task) more_datasets(task, now, rule), 1),
    error = identity
  )
  if (inherits(wanted, "error")) {
    return(set_aside(run, group, rlang::cnd_message(wanted)))
  }
  for (id in ids) {
    run$tasks[[id]]$wanted <- wanted[[id]]
  }
  save_asked_for(run, dirname(tasks[[1]]$folder))
  if (run$settings$first_round_only) {
    run$status[[group]]$state <- "needs more"
  } else {
    next_step(run, group)
  }
}

## How precise a group is now: the study's function, named in the plan's
## `precision_measure`, gets every row so far. It returns a number per quantity,
## smaller when more precise (such as an MCSE), to compare with the plan's
## `precision_target`; or a data frame with columns `precision` and `target`. The
## quantity furthest from its target counts.
measure <- function(run, tasks) {
  study <- run$studies[[dirname(tasks[[1]]$folder)]]
  name <- tasks[[1]]$row$precision_measure
  rows <- dplyr::bind_rows(lapply(tasks, rows_of))
  now <- withr::with_seed(
    seeds_of(run$seed, study$name, tasks[[1]]$group, 0),
    study$functions[[name]](rows)
  )
  if (!is.data.frame(now)) {
    targets <- vapply(tasks, function(task) as.numeric(task$row$precision_target), 1)
    now <- list(precision = now, target = min(targets))
  }
  numbers <- c(now$precision, now$target)
  if (
    length(now$precision) == 0 ||
      length(now$target) == 0 ||
      !is.numeric(numbers) ||
      !all(is.finite(numbers)) ||
      any(now$target <= 0)
  ) {
    stop(name, "() gave no usable precision, or there is no target", call. = FALSE)
  }
  now <- data.frame(precision = now$precision, target = now$target)
  now[which.max(now$precision / now$target), ]
}

## What a task is asked for next: in whole batches, and at least one more
more_datasets <- function(task, now, rule) {
  lacking <- rule(now$precision, now$target, task$wanted) - task$wanted
  if (!is.numeric(lacking) || length(lacking) != 1 || !is.finite(lacking)) {
    stop(task$row$sample_size_rule, "() did not give one number", call. = FALSE)
  }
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
  functions <- run$studies[[dirname(task$folder)]]$functions
  Map(
    function(datasets, file) {
      list(
        id = file,
        task = id,
        group = task$group,
        file = file,
        lost = 0,
        work = list(
          make_data = functions[[task$design$data]],
          analyse = functions$analyse,
          design = task$design,
          datasets = datasets,
          seeds = seeds_of(run$seed, task$study, task$name, datasets)
        )
      )
    },
    parts,
    files,
    USE.NAMES = FALSE
  )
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
    if (!aside()) {
      run$queue <- c(list(batch), run$queue)
    }
    return(invisible())
  }

  save_batch(c(back$result, master_seed = run$seed), batch$file)
  run$tasks[[batch$task]]$datasets <- rbind(run$tasks[[batch$task]]$datasets, back$result$datasets)
  failed <- length(failed_datasets(run$tasks[[batch$task]]))
  if (failed > run$settings$max_failed && !aside()) {
    set_aside(run, batch$group, "too many datasets failed")
  }
  groups_out <- vapply(c(run$queue, run$running), `[[`, "", "group")
  if (!aside() && !batch$group %in% groups_out) {
    next_step(run, batch$group)
  }
  write_progress(run)
}

## One file per study, so the tasks of a group get their datasets in one step. A
## run that stops halfway then knows what it had asked for.
save_asked_for <- function(run, folder) {
  file <- file.path(folder, "asked_for.csv")
  tasks <- run$studies[[folder]]$tasks
  now <- data.frame(
    task = vapply(tasks, `[[`, "", "name"),
    datasets = vapply(run$tasks[names(tasks)], `[[`, 1, "wanted")
  )
  if (file.exists(file)) {
    # rows that are not in the plan now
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
  vapply(
    run$tasks,
    function(task) {
      aside <- startsWith(run$status[[task$group]]$state, "set aside")
      if (aside || nrow(task$datasets) == 0) {
        return(0)
      }
      in_hours(run, length(datasets_missing(task)) * stats::median(task$datasets$seconds))
    },
    1
  )
}

progress_of <- function(run) {
  rows <- lapply(run$tasks, function(task) {
    status <- run$status[[task$group]]
    data.frame(
      study = task$study,
      task = task$name,
      group = sub("^[^/]*/", "", task$group),
      precision_measure = task$row$precision_measure,
      status = status$state,
      asked_for = task$wanted,
      still_needed = length(datasets_missing(task)),
      failed = length(failed_datasets(task)),
      precision = status$precision %||% NA,
      precision_target = status$target %||% NA,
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
    sum(states == "done"),
    length(states),
    sum(startsWith(states, "set aside")),
    hours_spent(run),
    sum(hours_expected(run))
  ))
}
