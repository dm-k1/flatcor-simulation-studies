## =====================================================================
##  The plan of study 3b, criterion 7: the prior itself as n grows
##  Why these numbers: plan/README.md. After a change, write the CSV again:
##    Rscript project_1_validation/plan/3b_prior_as_n_grows.R
## =====================================================================
library(SimScheduler)

plan <- create_plan(
  generate = "growing_sample",
  analyse = "gap_to_limit",
  arg_prior = c(
    "independent_partial_r",
    "joint_partial_r",
    "flat_r",
    "flat_r_squared"
  ),
  arg_from_n = 30,
  arg_to_n = 100000,
  arg_steps = 4,
  arg_k = 3,
  target_type = "count",
  target = 20,
  batch = 5,
  label_criterion = "3b.7"
)
write_plan(plan, "project_1_validation/plan/3b_prior_as_n_grows.csv")
