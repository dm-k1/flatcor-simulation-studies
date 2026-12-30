## =====================================================================
##  What runs now
##    Rscript run.R          every study
##    Rscript run.R 1b 3b    only these
##    Rscript run.R estimate how long will it take? Studies can follow:
##                           estimate 1b 3b
## =====================================================================
library(SimScheduler) # run_simulations(): how a study is written is in ?studies


## ---- What you can change ----------------------------------------------------

# or "estimate": how long will it take? "smoke": does everything work?
mode <- "full"
# one: a fit runs its four chains after each other. That takes longer per fit,
# but only the sampling can use more cores, so with many fits waiting one core
# each gets the most done
cores_per_worker <- 1
budget <- 2500 # core hours
seed <- 0 # the master seed: every other seed is made from it


## ---- The run ----------------------------------------------------------------

source("project_1_validation/models/compile.R") # does nothing if they are there
compile_models()

studies <- Sys.glob("project_1_validation/studies/*.R")
only <- commandArgs(TRUE)
if (isTRUE(only[1] %in% c("full", "estimate", "smoke"))) {
  mode <- only[1] # instead of the one above
  only <- only[-1]
}
if (length(only) > 0) {
  unknown <- only[!only %in% sub("_.*", "", basename(studies))]
  if (length(unknown) > 0) {
    stop("No such study: ", toString(unknown))
  }
  studies <- studies[sub("_.*", "", basename(studies)) %in% only]
}

# one core is for this process
workers <- max(1, (parallelly::availableCores() - 1) %/% cores_per_worker)

run_simulations(
  studies,
  mode = mode,
  seed = seed,
  workers = workers,
  cores_per_worker = cores_per_worker,
  budget = budget,
  log_folder = "cache/logs/workers",
  extra = list(cmdstan = cmdstanr::cmdstan_version())
)
