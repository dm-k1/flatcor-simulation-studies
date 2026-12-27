## =====================================================================
##  The plan of study 2b: estimates of known slopes
##  Why these numbers: plan/README.md. After a change, write the CSV again:
##    Rscript project_1_validation/plan/2b_estimation.R
## =====================================================================
library(SimScheduler)

## x2: the true slope of x2; others: that of every predictor after it (NA: there are none)
slopes <- function(name, k, x2, others = NA) {
  create_plan(
    generate = "known_slopes",
    analyse = "estimated_slopes",
    arg_n = c(50, 200),
    arg_k = k,
    arg_correlation = c(0, 0.7),
    arg_x1 = 0.2,
    arg_x2 = x2,
    arg_others = others,
    methods = "all_models",
    target_type = "mcse_of_score",
    target = 0.0255,
    first = 475,
    batch = 25,
    label_slopes = name
  )
}

plan <- rbind(
  slopes("sparse", k = 2, x2 = 0.3),
  slopes("dense", k = 2, x2 = 0.1),
  slopes("sparse", k = 10, x2 = 0.3, others = 0),
  slopes("dense", k = 10, x2 = 0.1, others = 0.1)
)
write_plan(plan, "project_1_validation/plan/2b_estimation.csv")
