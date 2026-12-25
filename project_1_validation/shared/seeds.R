## =====================================================================
##  Randomness: every random number follows from the master seed and a name that says
##  what it is, such as "example-r1" for a dataset (docs/validation_tests.md,
##  "Randomness"). The same name gives the same numbers in any order, on any
##  machine.
## =====================================================================

## `master_seed` comes from the scheduler: run_plans(seed = ). Another one runs
## everything with fresh random numbers.

## Evaluate `code` with the random stream of one name, and restore the
## caller's random state afterwards, so making a dataset never changes what
## the rest of a study draws (withr::with_seed() does both). The seed is a
## hash of the name, so neighbouring names do not get neighbouring seeds.
with_stream_of <- function(dataset_id, code) {
  withr::with_seed(
    digest::digest2int(dataset_id, seed = master_seed), code,
    .rng_kind = "L'Ecuyer-CMRG"
  )
}

## A seed for Stan and bridge sampling, from a name (a dataset's ID and a
## label): the same hash as with_stream_of(), as a positive whole number.
seed_of <- function(...) {
  abs(digest::digest2int(paste(...), seed = master_seed)) %% .Machine$integer.max
}

## The methods as the names of seeds have them. The first four are flatcor's priors.
names_in_seeds <- c(
  independent_partial_r = "independent flat partial r", joint_partial_r = "joint flat partial r",
  flat_r = "flat R", flat_r_squared = "flat R-squared",
  `JZS default` = "JZS default", `Zellner-Siow` = "Zellner-Siow"
)
flatcor_priors <- names(names_in_seeds)[1:4]
