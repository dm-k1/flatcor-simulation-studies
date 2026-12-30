## =====================================================================
##  The methods that are compared. Each makes a model of the data, and the
##  studies' analyses take what they need from it. A study gives one of these
##  lists to simulation(), as `methods`. A method's settings are here, so
##  changing or adding one does not touch the others.
##    flatcor's four priors   fitted with Stan. `...` goes to fit_flatcor(), in
##                            stan.R
##    JZS and Zellner-Siow      the BayesFactor package, without Stan
## =====================================================================

flatcor_models <- list(
  independent_partial_r = function(formula, data, ...) {
    fit_flatcor(formula, data, prior = "independent_partial_r", ...)
  },
  joint_partial_r = function(formula, data, ...) {
    fit_flatcor(formula, data, prior = "joint_partial_r", ...)
  },
  flat_r = function(formula, data, ...) {
    fit_flatcor(formula, data, prior = "flat_r", ...)
  },
  flat_r_squared = function(formula, data, ...) {
    fit_flatcor(formula, data, prior = "flat_r_squared", ...)
  }
)

default_models <- list(
  `JZS default` = function(formula, data, ...) {
    default_model(formula, data, scale = sqrt(2) / 4)
  },
  `Zellner-Siow` = function(formula, data, ...) {
    default_model(formula, data, scale = 1)
  }
)

all_models <- c(flatcor_models, default_models)

## BayesFactor compares every model with the one without predictors, and cannot
## make that one itself: it is NULL here
default_model <- function(formula, data, scale) {
  if (length(attr(terms(formula), "term.labels")) > 0) {
    BayesFactor::lmBF(formula, data, rscaleCont = scale, progress = FALSE)
  }
}
