## =====================================================================
##  The plan of study 3b, criteria 3 to 6, 8 and 9: two nested models as n grows
##  Why these numbers: plan/README.md. After a change, write the CSV again:
##    Rscript project_1_validation/plan/3b_nested_models.R
## =====================================================================
library(SimScheduler)

## One slope of the evidence against log n, so these rows are measured together.
##   x1, x2, x3     the true slopes of the predictors in both models (NA: not there)
##   tested         how many predictors only the larger model has: one number, or one per n
##   tested_slope   their true slope
##   target         MCSE as a share of the slope: 0.2 is enough to see its sign
over_n <- function(
  criterion,
  n,
  x1 = NA,
  x2 = NA,
  x3 = NA,
  tested,
  tested_slope = 0,
  name,
  target = 0.2
) {
  plan <- create_plan(
    function_name = "nested_models",
    arg_n = n,
    arg_x1 = x1,
    arg_x2 = x2,
    arg_x3 = x3,
    arg_tested = NA,
    arg_tested_slope = tested_slope,
    target_type = "relative_mcse",
    target = target,
    first = 50,
    batch = 5,
    measured_together = paste(criterion, name),
    label_criterion = criterion
  )
  plan$arg_tested <- tested
  plan
}

n <- c(50, 200, 1000, 5000)
few <- c(50, 100, 200, 360)
many <- c(50, 100, 200, 500, 1000, 2000)

known_rate <- 0.051 # the size of the slope matters too

plan <- rbind(
  # the tested predictors do nothing, next to real ones or alone
  over_n("3b.3", n, x1 = 0.3, x2 = 0.2, tested = 1, name = "tests 1", target = known_rate),
  over_n("3b.4", n, x1 = 0.5, tested = 1, name = "tests 1", target = known_rate),
  over_n("3b.4", n, x1 = 0.5, tested = 3, name = "tests 3", target = known_rate),
  over_n("3b.4", n, x1 = 0.5, tested = 6, name = "tests 6", target = known_rate),
  over_n("3b.5", n, tested = 1, name = "tests 1", target = known_rate),
  over_n("3b.5", n, tested = 3, name = "tests 3", target = known_rate),
  over_n("3b.5", n, tested = 6, name = "tests 6", target = known_rate),
  # the tested predictor is real
  over_n("3b.6", n[-1], x1 = 0.2, x2 = 0, tested = 1, tested_slope = 0.15, name = "tests 1"),
  # more predictors as n grows, that do nothing
  over_n("3b.8", few, tested = floor(few / 4), name = "k = n / 4"),
  over_n("3b.8", many, tested = floor(sqrt(many)), name = "k = sqrt(n)"),
  # the same next to three real ones
  over_n("3b.9", few, 0.3, 0.3, 0.3, tested = floor(few / 4) - 3, name = "k = n / 4"),
  over_n("3b.9", many, 0.3, 0.3, 0.3, tested = floor(sqrt(many)) - 3, name = "k = sqrt(n)")
)
write_plan(plan, "project_1_validation/plan/3b_nested_models.csv")
