## =====================================================================
##  Does every function that the code calls exist? In seconds, without running
##  anything. From the project folder:
##    Rscript ci/static_check.R
## =====================================================================
source("ci/standalone-missing-functions.R")

files <- c(
  "run.R",
  list.files(c("project_1_validation", "ci"), "[.]R$", recursive = TRUE, full.names = TRUE)
)
# testthat attaches itself, so no file says library(testthat)
missing <- missing_functions(files, packages = "testthat")
if (nrow(missing) > 0) {
  print(missing)
  quit(status = 1)
}
cat("Every function that", length(files), "files call exists.\n")
