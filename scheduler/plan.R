## =====================================================================
##  A plan and its study
##
##  <project>/plan/<study>.csv      one row per task. The columns before
##                                  `precision_measure` are the design; that
##                                  one and what follows (`how_much`) say how
##                                  much to run
##  <project>/studies/<study>.R     its functions, in the order they are used:
##                                    the one named in `data`(design, dataset)
##                                    analyse(data, design, dataset)
##                                    the one named in `precision_measure`(rows)
##                                    summarise_study(rows)
## =====================================================================

## A plan as a table. Text stays text (a column of only "true" too) and numbers
## are doubles, because a study may make its seeds from these values.
read_plan <- function(file) {
  plan <- utils::read.csv(
    file,
    colClasses = "character",
    na.strings = "",
    strip.white = TRUE,
    check.names = FALSE
  )
  plan[] <- lapply(plan, function(column) {
    # NA alone fits with text and with numbers
    if (all(is.na(column))) {
      return(NA)
    }
    number <- suppressWarnings(as.numeric(column))
    if (any(is.na(number) & !is.na(column))) column else number
  })
  check_plan(plan, file)
  plan$task <- vapply(seq_len(nrow(plan)), function(i) task_name(design_of(plan, i)), "")
  same <- duplicated(tolower(plan$task))
  if (any(same)) {
    stop(file, ": two rows have the same design: ", toString(plan$task[same]))
  }
  plan
}

## The columns on how much to run: the same in every plan, blank where not used. After
## them a study may have its own, which only its own functions use.
how_much <- c(
  "precision_measure",
  "precision_target",
  "sample_size_rule",
  "first",
  "batch",
  "measured_together"
)

check_plan <- function(plan, file) {
  wrong <- function(...) stop(file, ": ", ..., call. = FALSE)
  start <- match("precision_measure", names(plan))
  if (names(plan)[1] != "data") {
    wrong("the first column must be `data`")
  }
  if (!identical(names(plan)[start + seq_along(how_much) - 1], how_much)) {
    wrong("after the design, the columns must be ", toString(how_much), ", in this order")
  }
  if (nrow(plan) == 0) {
    wrong("has no rows")
  }
  if ("task" %in% names(plan)) {
    wrong("a column cannot be called `task`")
  }
  if (anyNA(plan[c("data", "precision_measure")])) {
    wrong("`data` or `precision_measure` is blank in some rows")
  }
  if (any((plan$precision_measure == "none") != is.na(plan$sample_size_rule))) {
    wrong("`sample_size_rule` must be blank where `precision_measure` is none, and only there")
  }
  whole <- vapply(
    plan[c("first", "batch")],
    function(x) {
      is.numeric(x) && all(x >= 1 & x %% 1 == 0) %in% TRUE
    },
    NA
  )
  if (!all(whole)) {
    wrong("`first` and `batch` must be whole numbers, 1 or more")
  }
  how <- unique(plan[c("measured_together", "precision_measure", "sample_size_rule")])
  if (anyDuplicated(how$measured_together[!is.na(how$measured_together)])) {
    wrong("tasks measured together need the same `precision_measure` and `sample_size_rule`")
  }
}

## The design of a row, without its blank cells, so a new column for other rows
## leaves this one as it was
design_of <- function(plan, i) {
  design <- as.list(plan[i, seq_len(match("precision_measure", names(plan)) - 1), drop = FALSE])
  Filter(Negate(is.na), design)
}

## flat_r_k3_n60: text as it is, numbers after their column's name
task_name <- function(design) {
  parts <- Map(
    function(name, value) {
      if (is.character(value)) {
        value
      } else {
        paste0(name, format(value, digits = 15, scientific = FALSE))
      }
    },
    names(design),
    design
  )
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
  for (name in c("analyse", unique(plan$data), setdiff(plan$precision_measure, "none"))) {
    if (!is.function(functions[[name]])) {
      stop(file, " needs a function ", name, "(), for ", plan_file, call. = FALSE)
    }
  }
  for (name in unique(stats::na.omit(plan$sample_size_rule))) {
    if (!is.function(sample_size_rule(functions, name))) {
      stop(
        "The sample size rule ",
        name,
        "() is not in ",
        file,
        " and not one of the ",
        "scheduler's: ",
        toString(names(sample_size_rules)),
        call. = FALSE
      )
    }
  }
  functions
}

## The scheduler's own rules for the plan's `sample_size_rule`: how many datasets
## would reach the target? A study can have others, with the same arguments.
sample_size_rules <- list(
  # an MCSE is SD / sqrt(datasets), and the SD stays about the same: half the MCSE
  # takes four times the datasets
  square_root = function(precision, target, datasets) datasets * (precision / target)^2
)

## A study's own sample size rule, or else the scheduler's with that name
sample_size_rule <- function(functions, name) functions[[name]] %||% sample_size_rules[[name]]

## A study by its name, such as "1b_invariance", or by its plan file
plan_file_of <- function(study) {
  if (file.exists(study)) {
    return(study)
  }
  files <- Sys.glob(file.path("*", "plan", paste0(study, ".csv")))
  if (length(files) != 1) {
    stop(length(files), " plans are called ", study, "; give the plan file", call. = FALSE)
  }
  files
}
