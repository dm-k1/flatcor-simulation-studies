## =====================================================================
##  The plan of study 1a: draws from the prior
##  Why these numbers: plan/README.md. After a change, write the CSV again:
##    Rscript project_1_validation/plan/1a_prior_sampling.R
## =====================================================================
library(SimScheduler)

predictors <- function(k, correlation) {
  create_plan(
    generate = "exact_predictors",
    analyse = "prior_draws",
    arg_n = 60,
    arg_k = k,
    arg_correlation = correlation,
    methods = "flatcor_models",
    target_type = "chance_gap",
    target = 0.01,
    first = 1
  )
}

plan <- rbind(
  predictors(k = 1, correlation = 0),
  predictors(k = c(3, 8), correlation = c(0, 0.4))
)
write_plan(plan, "project_1_validation/plan/1a_prior_sampling.csv")
