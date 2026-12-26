## =====================================================================
##  The plan of study 3b, criterion 7: the prior itself as n grows
##  Why these numbers: plan/README.md. After a change, write the CSV again:
##    Rscript project_1_validation/plan/3b_prior_as_n_grows.R
## =====================================================================
library(SimScheduler)

plan <- create_plan(
  function_name = "prior_against_limit",
  arg_n = c(30, 300, 100000),
  arg_k = 3,
  target_type = "count",
  target = 1,
  label_criterion = "3b.7"
)
write_plan(plan, "project_1_validation/plan/3b_prior_as_n_grows.csv")
