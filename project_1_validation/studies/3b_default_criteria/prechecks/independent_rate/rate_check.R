## Pre-check of 3b.5 (intercept-only rate) for independent_partial_r, with
## joint_partial_r as control: does its rate match the expected q / 2?
## Run from the repository root:
##   Rscript project_1_validation/studies/3b_default_criteria/prechecks/\
##     independent_rate/rate_check.R [n_datasets] [cores]
## Reuses the study's rate_bayes_factor_3b() and slopes_by_group(); only the prior
## list is set here (the study's own files are not changed). See README.md.
args <- commandArgs(trailingOnly = TRUE)
n_datasets <- if (length(args) >= 1) as.integer(args[1]) else 20
cores <- if (length(args) >= 2) as.integer(args[2]) else 7
Sys.setenv(PROJECT = "project_1_validation")
source(file.path("engine", "load_code.R"))
load_code()

# the two priors compared here (names are flatcor's labels)
project_priors <- c("joint_partial_r", "independent_partial_r")
contenders <- stats::setNames(project_priors, flatcor::prior_labels()[project_priors])

compile_flatcor_models()  # once, before forking
out_dir <- "project_1_validation/studies/3b_default_criteria/prechecks/independent_rate"
# per-fit files (resumable) and all rows: in the gitignored cache
cache_dir <- file.path("cache", "prechecks", "independent_rate")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

cells <- merge(
  data.frame(item = "3b.5", setting = "intercept only", k_small = 0, q = c(1, 2, 3, 5)),
  data.frame(n = c(50, 200, 1000, 5000))
)
cells <- merge(cells, data.frame(prior = project_priors, stringsAsFactors = FALSE))
jobs <- merge(cells, data.frame(replication = seq_len(n_datasets)))
# longest jobs first for balance
jobs <- jobs[order(-jobs$n, -jobs$q), ]
t0 <- Sys.time()
# one file per finished job, so a restart resumes where it stopped
parts <- file.path(cache_dir, "parts")
dir.create(parts, showWarnings = FALSE)
part_file <- function(j) {
  file.path(parts, sprintf("%s_q%d_n%d_r%d.rds", j$prior, j$q, j$n, j$replication))
}
todo <- which(!file.exists(vapply(seq_len(nrow(jobs)), function(i) part_file(jobs[i, ]), "")))
message(length(todo), " of ", nrow(jobs), " jobs to do")
invisible(parallel::mclapply(todo, function(i) {
  j <- jobs[i, ]
  cell <- j[names(cells)]
  r <- tryCatch(rate_bayes_factor_3b(cell, j$replication), error = function(e) {
    message("failed: ", conditionMessage(e))
    NULL
  })
  if (!is.null(r)) saveRDS(r, part_file(j))
  message(format(Sys.time(), "%H:%M:%S"), " done ", basename(part_file(j)))
  NULL
}, mc.cores = cores, mc.preschedule = FALSE))
rows <- lapply(list.files(parts, full.names = TRUE), readRDS)
rates <- dplyr::bind_rows(rows)
saveRDS(rates, file.path(cache_dir, "rates.rds"))
cat("elapsed min:", format(difftime(Sys.time(), t0, units = "mins")), "\n")

res <- rates |>
  group_by(setting, q, prior) |>
  slopes_by_group("independent-rate-check") |>
  ungroup() |>
  mutate(slope = estimate, SE = mcse, expected = q / 2, z = (slope - expected) / SE) |>
  left_join(count(rates, q, prior, name = "datasets_total"), by = c("q", "prior")) |>
  mutate(datasets_per_n = n_datasets) |>
  select(prior, q, slope, SE, expected, z, datasets_per_n, datasets_total)
print(as.data.frame(res), digits = 3)
write.csv(res, file.path(out_dir, "rate_table.csv"), row.names = FALSE)
