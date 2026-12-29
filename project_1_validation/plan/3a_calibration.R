## =====================================================================
##  The plan of study 3a, part A: are the Bayes factors right?
##  Why these numbers: plan/README.md. After a change, write the CSV again:
##    Rscript project_1_validation/plan/3a_calibration.R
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
    generate = "half_without_x1",
    analyse = "probability_without_x1",
    arg_prior = priors,
    arg_n = n,
    arg_k = k,
    target_type = "mcse",
    target = 0.0255,
    first = 50,
    batch = 10
  )
}

plan <- rbind(
  size(n = 50, k = 3),
  size(n = 200, k = 8)
)
write_plan(plan, "project_1_validation/plan/3a_calibration.csv")
