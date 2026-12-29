## =====================================================================
##  The plan of study 3a, part B: how much noise is in the Bayes factors?
##  Why these numbers: plan/README.md. After a change, write the CSV again:
##    Rscript project_1_validation/plan/3a_noise.R
## =====================================================================
library(SimScheduler)

priors <- c(
  "independent_partial_r",
  "joint_partial_r",
  "flat_r",
  "flat_r_squared"
)

size <- function(n, k) {
  create_plan(
    generate = "data_from_prior",
    analyse = "repeated_bayes_factor",
    arg_prior = priors,
    arg_n = n,
    arg_k = k,
    arg_runs = 5,
    target_type = "mcse_of_spread",
    target = 0.2,
    first = 15,
    batch = 5
  )
}

plan <- rbind(
  size(n = 50, k = 3),
  size(n = 200, k = 8)
)
write_plan(plan, "project_1_validation/plan/3a_noise.csv")
