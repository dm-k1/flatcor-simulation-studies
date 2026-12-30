## =====================================================================
##  Does every function that the code calls exist, is everything made before it
##  is used, and do our own functions get the right arguments? In seconds,
##  without running anything. From the project folder:
##    Rscript ci/static_check.R
## =====================================================================
source("ci/standalone-dmk-missing-functions.R")
source("ci/standalone-dmk-script-problems.R")

files <- c(
  "run.R",
  list.files(
    c("project_1_validation", "ci"),
    "[.]R$",
    recursive = TRUE,
    full.names = TRUE
  )
)
# testthat attaches itself, so no file says library(testthat)
missing <- missing_functions(files, packages = "testthat")
# without the copied checkers: a name that is made twice is not checked, and
# theirs would count too
problems <- script_problems(files[!startsWith(basename(files), "standalone-")])
if (nrow(missing) > 0) {
  print(missing)
}
if (nrow(problems) > 0) {
  print(problems)
}
if (nrow(missing) + nrow(problems) > 0) {
  quit(status = 1)
}
cat(
  "No missing functions, wrong order or wrong arguments in",
  length(files),
  "files.\n"
)
