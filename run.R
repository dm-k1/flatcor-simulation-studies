## =====================================================================
##  What runs now:  Rscript run.R
##  How it works: scheduler/README.md
## =====================================================================
for (file in list.files("scheduler", "[.]R$", full.names = TRUE)) source(file)

source("project_1_validation/models/compile.R") # does nothing if they are there
compile_models()

cores_per_batch <- 4 # Stan runs its four chains at the same time

run_plans(
  Sys.glob("project_1_validation/plan/*.csv"),
  seed = 0, # the master seed: every other seed is made from it
  # a batch per four cores, and one core for this process
  workers = max(1, (parallelly::availableCores() - 1) %/% cores_per_batch),
  cores_per_batch = cores_per_batch,
  budget = 2500, # core hours
  extra = list(cmdstan = cmdstanr::cmdstan_version())
)
