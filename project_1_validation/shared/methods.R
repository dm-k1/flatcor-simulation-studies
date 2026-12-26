## =====================================================================
##  The methods that are compared: flatcor's four priors, and the defaults of the
##  BayesFactor package, with the scale (`rscale`) that each stands for
## =====================================================================

flatcor_priors <- c("independent_partial_r", "joint_partial_r", "flat_r", "flat_r_squared")
default_scales <- c(`JZS default` = sqrt(2) / 4, `Zellner-Siow` = 1)
