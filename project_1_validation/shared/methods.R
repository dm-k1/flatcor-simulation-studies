## =====================================================================
##  The methods that are compared: flatcor's four priors, and the defaults of the
##  BayesFactor package, with the scale (`rscale`) that each stands for.
##  The column `methods` of a plan names one of these lists
## =====================================================================

flatcor_priors <- c("independent_partial_r", "joint_partial_r", "flat_r", "flat_r_squared")
default_scales <- c(`JZS default` = sqrt(2) / 4, `Zellner-Siow` = 1)
priors_and_defaults <- c(flatcor_priors, names(default_scales))
