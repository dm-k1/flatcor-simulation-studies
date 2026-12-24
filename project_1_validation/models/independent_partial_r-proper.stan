// generated with brms 2.24.1
functions {
  
  vector to_b(vector partial_f, vector residual_sd, real sigma) {
    return sigma * partial_f ./ residual_sd;
  }
  
  real needs_flatcor_stanvars_independent() { return 1; }
  vector from_each(vector independent_partial_r) {
    return independent_partial_r ./ sqrt(1 - square(independent_partial_r));
  }
}
data {
  int<lower=1> N;  // total number of observations
  vector[N] Y;  // response variable
  int<lower=1> K;  // number of population-level effects
  matrix[N, K] X;  // population-level design matrix
  int<lower=1> Kc;  // number of population-level effects after centering
  int prior_only;  // should the likelihood be ignored?
}
transformed data {
  matrix[N, Kc] Xc;  // centered version of X without an intercept
  vector[Kc] means_X;  // column means of X before centering
  for (i in 2:K) {
    means_X[i - 1] = mean(X[, i]);
    Xc[, i - 1] = X[, i] - means_X[i - 1];
  }
  
  // An error on the next line? A model without predictors needs no stanvars
  matrix[Kc, Kc] root = sqrt(N) * inverse(qr_thin_R(Xc));
  vector[Kc] residual_sd;
  for (j in 1:Kc) residual_sd[j] = 1 / norm2(root[j]);
}
parameters {
  real Intercept;  // temporary intercept for centered predictors
  real<lower=0> sigma;  // dispersion parameter
  
  vector<lower=-1, upper=1>[Kc] independent_partial_r;
}
transformed parameters {
  vector[Kc] b;  // regression coefficients
  // prior contributions to the log posterior
  real lprior = 0;
  b = to_b(needs_flatcor_stanvars_independent() * from_each(independent_partial_r),     residual_sd, sigma);
  lprior += normal_lpdf(Intercept | 0, 10);
  lprior += lognormal_lpdf(sigma | 0, 1);
  
  // An error on the next line? Then brm() also needs prior = flatcor_prior(...)
  b = 1 * b;
}
model {
  
  target += -Kc * log2();  // density 1/2 for each
  // likelihood including constants
  if (!prior_only) {
    target += normal_id_glm_lpdf(Y | Xc, Intercept, b, sigma);
  }
  // priors including constants
  target += lprior;
}
generated quantities {
  // actual population-level intercept
  real b_Intercept = Intercept - dot_product(means_X, b);
  
  vector[Kc] partial_f = b .* residual_sd / sigma;
  vector[Kc] partial_r = partial_f ./ sqrt(1 + square(partial_f));
}
