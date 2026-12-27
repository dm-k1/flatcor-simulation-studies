## =====================================================================
##  The plan of study 3b, criteria 1 and 2: data with a set R-squared
##  Why these numbers: plan/README.md. After a change, write the CSV again:
##    Rscript project_1_validation/plan/3b_fixed_r_squared.R
## =====================================================================
library(SimScheduler)

## 3b.1: one person more than there are predictors
perfect_fit <- function(k) {
  create_plan(
    generate = "set_r_squared",
    analyse = "evidence_for_predictors",
    arg_n = k + 1,
    arg_k = k,
    arg_from_r_squared = 1,
    arg_to_r_squared = 1,
    arg_steps = 1,
    methods = "flatcor_models",
    target_type = "mcse",
    target = 0.0486,
    first = 20,
    batch = 5,
    label_criterion = "3b.1"
  )
}

plan <- rbind(
  perfect_fit(k = 1),
  perfect_fit(k = 2),
  perfect_fit(k = 3)
)

## 3b.2: in every dataset R-squared gets closer and closer to 1
plan <- dplyr::bind_rows(
  plan,
  create_plan(
    generate = "set_r_squared",
    analyse = "evidence_for_predictors",
    arg_n = 20,
    arg_k = 3,
    arg_from_r_squared = 0.9,
    arg_to_r_squared = 0.9999,
    arg_steps = 4, # .9, .99, .999 and .9999
    methods = "flatcor_models",
    target_type = "count",
    target = 20,
    batch = 5,
    label_criterion = "3b.2"
  )
)
write_plan(plan, "project_1_validation/plan/3b_fixed_r_squared.csv")
