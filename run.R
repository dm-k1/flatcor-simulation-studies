## =====================================================================
##  What runs now:  Rscript run.R
##  How it works: scheduler/README.md
## =====================================================================
for (file in list.files("scheduler", "[.]R$", full.names = TRUE)) source(file)

cores_per_batch <- 4 # Stan runs its four chains at the same time

run_plans(
  "project_1_validation/plan/1b_invariance.csv",
  # a batch per four cores, and one core for this process
  workers = max(1, (parallelly::availableCores() - 1) %/% cores_per_batch),
  cores_per_batch = cores_per_batch,
  budget = 2500, # core hours
  extra = list(cmdstan = cmdstanr::cmdstan_version())
)
