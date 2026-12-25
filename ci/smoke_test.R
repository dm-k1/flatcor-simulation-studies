## =====================================================================
##  The smoke test: a small run of every study, with real fits
##    Rscript ci/smoke_test.R
##
##  It copies the code to cache/smoke/, makes the plans there small, and runs
##  run.R as a real run does. Every kind of data and every method is in it, with a
##  few datasets each, so it shows that everything works, not what the results
##  are. Then it checks that
##    - every study is done and makes its results tables
##    - a second run finds nothing to do
##    - one dataset per study gives the same numbers when it is run again
## =====================================================================

## ---- Small plans ------------------------------------------------------------------------

## The smallest tasks that together have every kind of data with every method, and
## every other text of the design (an item, a distribution). Of tasks that are
## measured together: those with the three smallest n
small_plan <- function(plan) {
  unit <- ifelse(
    is.na(plan$measured_together),
    paste("row", seq_len(nrow(plan))),
    plan$measured_together
  )
  design <- plan[seq_len(match("precision_measure", names(plan)) - 1)]
  texts <- design[vapply(design, is.character, NA)]
  covers <- mapply(function(name, text) paste(plan$data, name, text), names(texts), texts)
  size <- tapply(plan$n * plan$k, unit, max)
  seen <- character()
  keep <- integer()
  for (one in names(sort(size))) {
    rows <- which(unit == one)
    if (all(covers[rows, ] %in% seen)) {
      next
    }
    seen <- union(seen, covers[rows, ])
    keep <- c(keep, rows[plan$n[rows] %in% utils::head(sort(unique(plan$n[rows])), 3)])
  }
  plan <- plan[sort(keep), ]
  plan$first <- pmin(plan$first, 4)
  plan$batch <- pmin(plan$batch, 2)
  # so wide that the first datasets are nearly always enough
  plan$precision_target <- ifelse(is.na(plan$precision_target), NA, 10)
  plan
}

copy_with_small_plans <- function(folder) {
  unlink(folder, recursive = TRUE)
  code <- system2("git", c("ls-files", "scheduler", "run.R", "project_*"), stdout = TRUE)
  code <- code[!grepl("/results/", code)]
  for (file in code) {
    dir.create(dirname(file.path(folder, file)), recursive = TRUE, showWarnings = FALSE)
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
  for (file in Sys.glob(file.path(folder, "project_*", "plan", "*.csv"))) {
    plan <- utils::read.csv(file, na.strings = "", check.names = FALSE)
    utils::write.csv(small_plan(plan), file, na = "", row.names = FALSE, quote = FALSE)
  }
}


## ---- The run and the checks -------------------------------------------------------------

run <- function() {
  if (system2("Rscript", "run.R") != 0) stop("run.R failed: see above")
}

saved_batches <- function() {
  files <- Sys.glob("project_*/batches/*/*/batch_*.rds")
  stats::setNames(file.mtime(files), files)
}

check_study <- function(plan_file) {
  study <- tools::file_path_sans_ext(basename(plan_file))
  results <- file.path(dirname(dirname(plan_file)), "results", "per_dataset", paste0(study, ".csv"))
  if (!file.exists(results)) {
    stop(study, " is not finished")
  }
  tables <- summarise_plan(study)
  first <- read_plan(plan_file)$task[1]
  saved <- readRDS(Sys.glob(file.path(
    dirname(dirname(plan_file)),
    "batches",
    study,
    first,
    "batch_001.rds"
  )))$rows
  saved <- as.data.frame(saved[saved$dataset == 1, ])
  again <- as.data.frame(run_one(study, first, 1)$rows)
  same <- intersect(names(saved), names(again))
  same <- same[vapply(saved[same], is.numeric, NA)]
  different <- all.equal(saved[same], again[same], check.attributes = FALSE)
  if (length(same) == 0 || !isTRUE(different)) {
    stop(study, ": dataset 1 of ", first, " is not the same again: ", toString(different))
  }
  message(study, ": ", length(tables), " results tables; dataset 1 the same again")
}

copy_with_small_plans("cache/smoke")
setwd("cache/smoke")
run()
before <- saved_batches()
run()
if (!identical(before, saved_batches())) {
  stop("A second run changed or added batches")
}
for (file in list.files("scheduler", "[.]R$", full.names = TRUE)) {
  source(file)
}
for (plan_file in Sys.glob("project_*/plan/*.csv")) {
  check_study(plan_file)
}
message("Smoke test passed")
