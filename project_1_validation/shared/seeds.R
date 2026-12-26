## =====================================================================
##  Randomness: every seed is made in one way, from
##    the master seed      run_plans(seed = ), which the scheduler gives each study
##    what it is for       such as "data" or "fit"
##    what it depends on   columns of the condition, with their values
##    the dataset          its number
##  So the same thing gets the same numbers in any order and on any machine, and
##  another master seed gives everything fresh ones.
## =====================================================================

## Leave out of `depends_on` what should not change the numbers: data made with
## without(condition, "method") are the same for every method.
seed_of <- function(what, depends_on = list(), dataset = NULL) {
  values <- Filter(Negate(is.na), as.list(depends_on))
  values <- vapply(values, format, "", digits = 15, scientific = FALSE)
  name <- paste(c(what, paste(names(values), values, sep = "="), dataset), collapse = "; ")
  abs(digest::digest2int(name, seed = master_seed)) %% .Machine$integer.max
}

without <- function(condition, columns) condition[setdiff(names(condition), columns)]

## Evaluate `code` with this seed, and put R's random state back afterwards, so
## making a dataset never changes what the rest of a study draws
with_seed_of <- function(..., code) {
  withr::with_seed(seed_of(...), code, .rng_kind = "L'Ecuyer-CMRG")
}
