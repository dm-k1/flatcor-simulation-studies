## =====================================================================
##  A plan and its study
##
##  <project>/plan/<study>.csv      one row per task. The columns before
##                                  `stop` are the design; `stop` and what
##                                  follows say how much to run
##  <project>/studies/<study>.R     its functions: run_one(design, dataset),
##                                  judge(rows, plan), and if needed
##                                  prepare(designs) and summarise_study(rows)
## =====================================================================

## A plan as a table. Text stays text (a column of only "true" too) and numbers
## are doubles, because a study may make its seeds from these values.
read_plan <- function(file) {
  plan <- utils::read.csv(
    file, colClasses = "character", na.strings = "", strip.white = TRUE, check.names = FALSE
  )
  plan[] <- lapply(plan, function(column) {
    number <- suppressWarnings(as.numeric(column))
    is_text <- all(is.na(column)) || any(is.na(number) & !is.na(column))
    if (is_text) column else number
  })
  check_plan(plan, file)
  plan$task <- vapply(seq_len(nrow(plan)), function(i) task_name(design_of(plan, i)), "")
  same <- duplicated(tolower(plan$task))
  if (any(same)) stop(file, ": two rows have the same design: ", toString(plan$task[same]))
  plan
}

check_plan <- function(plan, file) {
  wrong <- function(...) stop(file, ": ", ..., call. = FALSE)
  if (!all(c("stop", "first") %in% names(plan))) wrong("needs the columns `stop` and `first`")
  if (nrow(plan) == 0) wrong("has no rows")
  if ("task" %in% names(plan)) wrong("a column cannot be called `task`")
  if (!all(plan$stop %in% c("mcse", "count", "inside"))) {
    wrong("`stop` must be mcse, count or inside")
  }
  sizes <- plan[plan$stop != "inside", intersect(c("first", "batch"), names(plan)), drop = FALSE]
  whole <- vapply(sizes, function(x) is.numeric(x) && all(x >= 1 & x %% 1 == 0) %in% TRUE, NA)
  if (nrow(sizes) > 0 && (length(sizes) < 2 || !all(whole))) {
    wrong("`first` and `batch` must be whole numbers, 1 or more")
  }
  stops <- tapply(plan$stop, plan[["judged_together"]] %||% plan$stop, unique, simplify = FALSE)
  if (any(lengths(stops) > 1)) wrong("tasks judged together need the same `stop`")
}

## The design of a row, without its blank cells, so a new column for other rows
## leaves this one as it was. A task that stops itself (`inside`) also gets the
## columns after `stop`: there they change the result.
design_of <- function(plan, i, all_columns = FALSE) {
  before_stop <- names(plan)[seq_len(match("stop", names(plan)) - 1)]
  columns <- if (all_columns) setdiff(names(plan), "task") else before_stop
  design <- as.list(plan[i, columns, drop = FALSE])
  Filter(Negate(is.na), design)
}

## flat_r_k3_n60: text as it is, numbers after their column's name
task_name <- function(design) {
  parts <- Map(function(name, value) {
    if (is.character(value)) value else paste0(name, format(value, digits = 15, scientific = FALSE))
  }, names(design), design)
  gsub("[^A-Za-z0-9._-]+", "-", paste(parts, collapse = "_"))
}

## A study's functions, in an environment of their own
load_study <- function(plan_file) {
  file <- file.path(dirname(dirname(plan_file)), "studies", sub("csv$", "R", basename(plan_file)))
  functions <- new.env(parent = globalenv())
  sys.source(file, functions, keep.source = FALSE)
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
