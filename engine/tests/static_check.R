## =====================================================================
##  The static check: seconds, nothing sampled, nothing run but the
##  definitions.
##
##    Rscript engine/tests/static_check.R          (PROJECT=<project> with several)
##
##    1. every R file parses
##    2. the pipeline is valid (targets::tar_validate()) and its steps can be
##       listed (targets::tar_manifest(), which runs _targets.R and with it
##       every design.R)
##    3. every function the pipeline's code calls exists: in its own files,
##       in a package it loads, or as a package::function that package has
##    4. the code keeps to the declared way (section 4 below): every
##       expensive call inside a seam the dry run replays, every file a step needs or makes declared
##       as a step, every results file read made by a step
##
##  It stops with an error listing the problems. The dry run (engine/tests/dry_run.R)
##  tests what this cannot: the tables handed from step to step.
## =====================================================================

found <- new.env()
found$problems <- character(0)
note <- function(...) found$problems <- unique(c(found$problems, sprintf(...)))

## ---- 1. Every R file parses --------------------------------------------------------
# which project (PROJECT; engine/run_mode.R): its code is checked below
source(file.path("engine", "run_mode.R"))
r_files <- c(
  "_targets.R", "run_all.R",
  list.files(c("engine", "shared", project), pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
)
for (file in r_files) {
  parsed <- tryCatch(parse(file), error = function(e) e)
  if (inherits(parsed, "error")) note("%s does not parse: %s", file, conditionMessage(parsed))
}
cli::cli_alert_success("1. {length(r_files)} R file{?s} parsed")

## ---- 2. The pipeline --------------------------------------------------------------
manifest <- tryCatch(
  {
    targets::tar_validate()
    targets::tar_manifest(fields = c("name", "command"))
  },
  error = function(e) {
    note("the pipeline is not valid: %s", conditionMessage(e))
    NULL
  }
)
if (!is.null(manifest)) {
  cli::cli_alert_success("2. the pipeline is valid: {nrow(manifest)} step{?s}")
}

## ---- 3. Every function called exists ------------------------------------------------
## The pipeline's code as the workers have it: the files _targets.R sources
## (code_files(), engine/load_code.R, which also reads the project's
## settings), the engine's files only a full run uses, and the packages
## every step loads
source(file.path("engine", "load_code.R"))
pipeline_files <- c(
  code_files(),
  file.path("engine", c(
    "load_code.R", "full_run.R", "pipeline/pipeline_setup.R", "tests/check_results.R",
    "workers/worker_setup.R",
    "workers/scheduler.R"
  ))
)
# the packages the pipeline loads (step_packages, <project>/settings/settings.R)
for (package in c("targets", step_packages)) {
  suppressPackageStartupMessages(library(package, character.only = TRUE))
}
code <- new.env()
for (file in pipeline_files) sys.source(file, envir = code)

## Call heads in an expression: the names called (f in f(...)), and pkg::f
## pairs, leaving out names that are defined in it (arguments and local
## assignments) so local helpers count as defined
calls_in <- function(expression) {
  called <- character(0)
  namespaced <- list()
  defined <- character(0)
  walk <- function(e) {
    if (is.function(e)) {
      defined <<- c(defined, names(formals(e)))
      walk(body(e))
      return()
    }
    if (!is.call(e)) return()
    head <- e[[1]]
    if (is.symbol(head)) {
      name <- as.character(head)
      if (name %in% c("<-", "=", "<<-", "assign") && length(e) >= 2) {
        target <- e[[2]]
        if (is.symbol(target)) defined <<- c(defined, as.character(target))
        if (is.character(target)) defined <<- c(defined, target)
      }
      if (name == "function") defined <<- c(defined, names(e[[2]]))
      if (name == "for") defined <<- c(defined, as.character(e[[2]]))
      # inside a formula, names are columns, not calls; quoted code is a
      # step's command (engine/pipeline/pipeline_steps.R), checked as such from the manifest
      if (name %in% c("~", "quote", "bquote")) return()
      called <<- c(called, name)
    } else if (is.call(head) && deparse(head[[1]]) %in% c("::", ":::")) {
      namespaced[[length(namespaced) + 1]] <<- c(as.character(head[[2]]), as.character(head[[3]]))
    } else {
      walk(head)
    }
    for (argument in as.list(e)[-1]) if (!missing(argument)) walk(argument)
  }
  walk(expression)
  list(called = setdiff(unique(called), defined), namespaced = unique(namespaced))
}

## Functions that work on columns inside dplyr verbs, called by name there
column_helpers <- c("n", "across", "everything", "where", "starts_with", "ends_with")

check_calls <- function(expression, where) {
  calls <- calls_in(expression)
  for (name in setdiff(calls$called, column_helpers)) {
    if (!exists(name, envir = code, mode = "function")) {
      note("%s calls %s(), which is not defined", where, name)
    }
  }
  for (pair in calls$namespaced) {
    if (!requireNamespace(pair[1], quietly = TRUE)) {
      note("%s calls %s::%s, but %s is not installed", where, pair[1], pair[2], pair[1])
    } else if (!exists(pair[2], envir = asNamespace(pair[1]))) {
      note("%s calls %s::%s, which %s does not have", where, pair[1], pair[2], pair[1])
    }
  }
}

functions <- Filter(function(name) is.function(code[[name]]), ls(code))
for (name in functions) check_calls(code[[name]], sprintf("%s()", name))
if (!is.null(manifest)) {
  for (i in seq_len(nrow(manifest))) {
    check_calls(str2lang(manifest$command[[i]]), sprintf("step %s", manifest$name[[i]]))
  }
}
cli::cli_alert_success(
  "3. calls checked in {length(functions)} function{?s} and the pipeline's steps"
)

## ---- 4. The declared way -------------------------------------------------------------
## The pipeline's code keeps to three rules, so that targets knows what every
## step needs and makes, and the dry run can stand in for every expensive
## call:
##   a. every expensive call (expensive_calls) is inside one of the seams
##      the dry run replays (replayed_functions), and every seam listed
##      exists; both lists are the project's (<project>/settings/dry_run_seams.R)
##   b. files are read and written only where it is declared: a study's results
##      file (save_study_results_file(), a "file" step), the plans and the
##      batches the scheduler runs (both in the store), the
##      recordings, the compile lock and the final check. Any other file a
##      step needs or makes is a step of its own (tar_target(..., format = "file"))
##   c. every study that declares parts has a step that makes its results
##      file: results_<study>, format = "file"

file_calls <- c(
  "readRDS", "saveRDS", "load", "save", "read.csv", "write.csv", "readLines", "writeLines",
  "read_csv", "write_csv", "fread", "fwrite", "file.exists", "file.rename", "file.copy",
  "unlink", "dir.create", "list.files", "ggsave", "png", "pdf"
)
allowed_file_use <- c(
  "save_study_results_file", "read_plan", "write_plan", "project_folders",
  "run_batch", "read_batch", "new_run", "as_read_back", "code_files", "shared_files",
  "full_run", "keep_to_one_commit", "pipeline_core_hours", "list_results",
  "check_results_file", "check_results", "write_per_dataset", "read_per_dataset",
  project_file_functions # the project's own (<project>/settings/settings.R)
)

## The seams, as the project lists them (<project>/settings/dry_run_seams.R, which the dry
## run's file sources; sourced on their own, they replace nothing)
overlay <- new.env()
sys.source(file.path("engine", "tests", "dry_run.R"), envir = overlay)
seams <- overlay$replayed_functions
expensive_calls <- overlay$expensive_calls
for (skipped in names(overlay$skipped_in_dry_run)) {
  if (!exists(skipped, envir = code, mode = "function")) {
    note(
      "the dry run skips %s(), which does not exist (<project>/settings/dry_run_seams.R)",
      skipped
    )
  }
}
# a function of the package under test may be replaced by name: called as
# f(), never as package::f(), which would pass the replacement by
package_seams <- intersect(seams, getNamespaceExports(tested_package))
for (seam in setdiff(seams, package_seams)) {
  if (!exists(seam, envir = code, mode = "function")) {
    note(
      "the dry run replays %s(), which does not exist (<project>/settings/dry_run_seams.R)",
      seam
    )
  }
}

## The calls in an expression as (name, how) pairs: name is f for f(...),
## pkg::f(...) and x$f(...); how is "plain", "::" or "$"
calls_with_context <- function(expression) {
  found <- list()
  walk <- function(e) {
    if (is.function(e)) return(walk(body(e)))
    if (!is.call(e)) return()
    head <- e[[1]]
    if (is.symbol(head)) {
      found[[length(found) + 1]] <<- c(name = as.character(head), how = "plain")
    } else if (is.call(head) && deparse(head[[1]]) %in% c("::", ":::", "$")) {
      how <- if (deparse(head[[1]]) == "$") "$" else "::"
      found[[length(found) + 1]] <<- c(name = as.character(head[[3]]), how = how)
    } else {
      walk(head)
    }
    for (argument in as.list(e)[-1]) if (!missing(argument)) walk(argument)
  }
  walk(expression)
  found
}

# not the functions in the top-level shared/, which do the fitting: the rules
# are for the code that calls them (expensive_calls names them)
shared_code <- new.env()
for (file in shared_files()) sys.source(file, envir = shared_code)
for (name in setdiff(functions, ls(shared_code))) {
  calls <- calls_with_context(code[[name]])
  for (call in calls) {
    called <- call[["name"]]
    how <- call[["how"]]
    # the base sample() also exists: only x$sample() is Stan's
    stan_sample <- called == "sample" && how == "$"
    replaced_by_name <- called %in% package_seams && how == "plain"
    is_expensive <- called %in% setdiff(expensive_calls, "sample") || stan_sample
    if (is_expensive && !(name %in% seams) && !replaced_by_name) {
      note(
        paste(
          "%s() calls %s() outside the seams the dry run replays: move it into one,",
          "or add %s() to replayed_functions with its replacement",
          "(<project>/settings/dry_run_seams.R)"
        ),
        name, called, name
      )
    }
    if (called %in% file_calls && !(name %in% allowed_file_use)) {
      note(
        "%s() uses %s(): a file a step needs or makes is a step of its own (format = \"file\")",
        name, called
      )
    }
  }
}

if (!is.null(manifest)) {
  formats <- targets::tar_manifest(fields = c("name", "format"))
  is_results_file_step <- function(study) {
    step <- formats[formats$name == paste0("results_", study), ]
    nrow(step) == 1 && identical(step$format[[1]], "file")
  }
  # a full run reads, at the end, the results file of every study that declares parts
  declared_studies <- unique(vapply(code$declared_parts, `[[`, "", "study"))
  for (study in declared_studies) {
    if (!is_results_file_step(study)) {
      note(
        "study %s declares parts, but no step results_%s (format = \"file\") makes its results",
        study, study
      )
    }
  }
}
cli::cli_alert_success(
  "4. the declared way: expensive calls in seams, files declared, results made by steps"
)

## ---- The verdict ----------------------------------------------------------------------
if (length(found$problems) > 0) {
  stop(
    sprintf("The static check found %d problem(s):\n", length(found$problems)),
    paste0("  - ", found$problems, collapse = "\n"),
    call. = FALSE
  )
}
cli::cli_alert_success("The static check found no problems.")
