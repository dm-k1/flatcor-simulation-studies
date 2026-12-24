## =====================================================================
##  A plan and its study
##
##  <project>/plan/<study>.csv      one row per task. The columns before
##                                  `stop` are the design; `stop` and what
##                                  follows say how much to run
##  <project>/studies/<study>.R     its functions, in the order they are used:
##                                    the one named in `data`(design, dataset)
##                                    analyse(data, design, dataset)
##                                    the one named in `stop`(rows)
##                                    summarise_study(rows)
## =====================================================================

## A plan as a table. Text stays text (a column of only "true" too) and numbers
## are doubles, because a study may make its seeds from these values.
read_plan <- function(file) {
  plan <- utils::read.csv(
    file, colClasses = "character", na.strings = "", strip.white = TRUE, check.names = FALSE
  )
  plan[] <- lapply(plan, function(column) {
    if (all(is.na(column))) return(NA) # fits with text and with numbers
    number <- suppressWarnings(as.numeric(column))
    if (any(is.na(number) & !is.na(column))) column else number
  })
  check_plan(plan, file)
  plan$task <- vapply(seq_len(nrow(plan)), function(i) task_name(design_of(plan, i)), "")
  same <- duplicated(tolower(plan$task))
  if (any(same)) stop(file, ": two rows have the same design: ", toString(plan$task[same]))
  plan
}

check_plan <- function(plan, file) {
  wrong <- function(...) stop(file, ": ", ..., call. = FALSE)
  if (!all(c("data", "stop", "first", "batch") %in% names(plan))) {
    wrong("needs the columns `data`, `stop`, `first` and `batch`")
  }
  if (match("data", names(plan)) > match("stop", names(plan))) wrong("`data` must be before `stop`")
  if (nrow(plan) == 0) wrong("has no rows")
  if ("task" %in% names(plan)) wrong("a column cannot be called `task`")
  if (anyNA(plan[c("data", "stop")])) wrong("`data` or `stop` is blank in some rows")
  whole <- vapply(plan[c("first", "batch")], function(x) {
    is.numeric(x) && all(x >= 1 & x %% 1 == 0) %in% TRUE
  }, NA)
  if (!all(whole)) wrong("`first` and `batch` must be whole numbers, 1 or more")
  stops <- tapply(plan$stop, plan[["measured_together"]] %||% plan$stop, unique, simplify = FALSE)
  if (any(lengths(stops) > 1)) wrong("tasks measured together need the same `stop`")
}

## The design of a row, without its blank cells, so a new column for other rows
## leaves this one as it was
design_of <- function(plan, i) {
  design <- as.list(plan[i, seq_len(match("stop", names(plan)) - 1), drop = FALSE])
  Filter(Negate(is.na), design)
}

## flat_r_k3_n60: text as it is, numbers after their column's name
task_name <- function(design) {
  parts <- Map(function(name, value) {
    if (is.character(value)) value else paste0(name, format(value, digits = 15, scientific = FALSE))
  }, names(design), design)
  gsub("[^A-Za-z0-9._-]+", "-", paste(parts, collapse = "_"))
}

## A study's functions, in an environment of their own. They find the scheduler's
## master seed there as `master_seed`, to make the seeds they set themselves.
load_study <- function(plan_file, seed = 0) {
  file <- file.path(dirname(dirname(plan_file)), "studies", sub("csv$", "R", basename(plan_file)))
  functions <- new.env(parent = globalenv())
  functions$master_seed <- as.integer(seed)
  sys.source(file, functions, keep.source = FALSE)
  plan <- read_plan(plan_file)
  for (name in c("analyse", unique(plan$data), setdiff(plan$stop, "count"))) {
    if (!is.function(functions[[name]])) {
      stop(file, " needs a function ", name, "(), for ", plan_file, call. = FALSE)
    }
  }
  functions
}

## A study by its name, such as "1b_invariance", or by its plan file
plan_file_of <- function(study) {
  if (file.exists(study)) return(study)
  files <- Sys.glob(file.path("*", "plan", paste0(study, ".csv")))
  if (length(files) != 1) {
    stop(length(files), " plans are called ", study, "; give the plan file", call. = FALSE)
  }
  files
}
