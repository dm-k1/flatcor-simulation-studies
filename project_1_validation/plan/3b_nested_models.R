## =====================================================================
##  The plan of study 3b, criteria 3 to 6 and 8 to 10: two nested models as a dataset grows
##  Why these numbers: plan/README.md. After a change, write the CSV again:
##    Rscript project_1_validation/plan/3b_nested_models.R
## =====================================================================
library(SimScheduler)

## One way for a dataset to grow, and so one slope of the evidence against log n.
##   from_n, to_n   the first and last number of people, with `steps` in all
##   x1, x2, x3     the true slopes of the predictors in both models (NA: not there)
##   tested         how many predictors only the larger model has, or
##   k_grows        all predictors of the larger model, "n/4" or "sqrt(n)"
##   tested_slope   the true slope of the tested ones, or
##   total_r_squared   what they explain together, in equal parts
##   target         see plan/README.md
grows <- function(
  criterion,
  from_n = 50,
  to_n = 5000,
  steps = 4,
  x1 = NA,
  x2 = NA,
  x3 = NA,
  tested = NA,
  k_grows = NA,
  tested_slope = 0,
  total_r_squared = NA,
  target = 0.051
) {
  create_plan(
    generate = "growing_data",
    analyse = "evidence_as_data_grow",
    arg_from_n = from_n,
    arg_to_n = to_n,
    arg_steps = steps,
    arg_x1 = x1,
    arg_x2 = x2,
    arg_x3 = x3,
    arg_tested = tested,
    arg_k_grows = k_grows,
    arg_tested_slope = tested_slope,
    arg_total_r_squared = total_r_squared,
    methods = "all_models",
    target_type = "mcse_of_slope",
    target = target,
    first = 50,
    batch = 1, # one dataset is all steps already
    label_criterion = criterion
  )
}

all_real <- function(...) {
  grows("3b.10", tested_slope = NA, total_r_squared = 0.2, target = 0.51, ...)
}

plan <- rbind(
  # the tested predictors do nothing, next to real ones or alone
  grows("3b.3", x1 = 0.3, x2 = 0.2, tested = 1),
  grows("3b.4", x1 = 0.5, tested = c(1, 3, 6)),
  grows("3b.5", tested = c(1, 3, 6)),
  # the tested predictor is real
  grows("3b.6", from_n = 200, steps = 3, x1 = 0.2, x2 = 0, tested = 1, tested_slope = 0.15),
  # more predictors as n grows, that do nothing
  grows("3b.8", to_n = 360, k_grows = "n/4"),
  grows("3b.8", to_n = 2000, steps = 6, k_grows = "sqrt(n)"),
  # the same next to three real ones
  grows("3b.9", to_n = 360, x1 = 0.3, x2 = 0.3, x3 = 0.3, k_grows = "n/4"),
  grows("3b.9", to_n = 2000, steps = 6, x1 = 0.3, x2 = 0.3, x3 = 0.3, k_grows = "sqrt(n)"),
  # more predictors as n grows, that are all real
  all_real(to_n = 360, k_grows = "n/4"),
  all_real(to_n = 2000, steps = 6, k_grows = "sqrt(n)")
)
write_plan(plan, "project_1_validation/plan/3b_nested_models.csv")
