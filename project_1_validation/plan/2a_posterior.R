## =====================================================================
##  The plan of study 2a: ranks in the posterior
##  Why these numbers: plan/README.md. After a change, write the CSV again:
##    Rscript project_1_validation/plan/2a_posterior.R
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
    generate = "truth_and_data",
    analyse = "ranks_in_posterior",
    arg_prior = priors,
    arg_n = n,
    arg_k = k,
    target_type = "mcse",
    target = 0.01275,
    first = 500,
    batch = 25
  )
}

plan <- rbind(
  size(n = 60, k = 8),
  size(n = 50, k = 3)
)
write_plan(plan, "project_1_validation/plan/2a_posterior.csv")
