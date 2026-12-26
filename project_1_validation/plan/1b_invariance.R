## =====================================================================
##  The plan of study 1b: other units and another coding
##  Why these numbers: plan/README.md. After a change, write the CSV again:
##    Rscript project_1_validation/plan/1b_invariance.R
## =====================================================================
library(SimScheduler)

plan <- create_plan(
  generate = "data_in_three_versions",
  analyse = "bayes_factors_of_versions",
  arg_n = 60,
  arg_x1 = 0.3,
  arg_x2 = 0.2,
  arg_x3 = 0,
  arg_correlation = 0.4,
  methods = "flatcor_models",
  target_type = "mcse_of_sd",
  target = 0.1,
  first = 50,
  batch = 2
)
write_plan(plan, "project_1_validation/plan/1b_invariance.csv")
