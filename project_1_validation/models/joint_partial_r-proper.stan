// generated with brms 2.24.1
functions {
  
  vector to_b(vector partial_f, vector residual_sd, real sigma) {
    return sigma * partial_f ./ residual_sd;
  }
  
  real needs_flatcor_stanvars_r_squared() { return 1; }
  vector from_total(real shape, real R_raw, vector direction, matrix root, vector residual_sd) {
    int K = rows(residual_sd);
    real R = (R_raw < 0 ? -1 : 1) * pow(abs(R_raw), 1 / (2 * shape));
    vector[K] unit_direction = rep_vector(1, K);
    if (K > 1) unit_direction = inv(norm2(direction)) * direction;
    return R / sqrt(1 - square(R)) * residual_sd .* (root * unit_direction);
  }
  real length_density(real r, real rc, array[] real theta, array[] real x_r, array[] int K) {
    return exp((K[1] - 1) * log(r) - 0.5 * square((r - 1) / 0.1));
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
  
  // what makes the density of direction integrate to 1: sphere surface times length
  real log_direction_constant = log2() + Kc / 2.0 * log(pi()) - lgamma(Kc / 2.0)
    + log(integrate_1d(length_density, 0, positive_infinity(), {0.0}, {0.0}, {Kc}, 1e-10));
}
parameters {
  real Intercept;  // temporary intercept for centered predictors
  real<lower=0> sigma;  // dispersion parameter
  
  real<lower=(Kc > 1 ? 0 : -1), upper=1> R_raw;
  vector[Kc] direction;  // only where it points matters; its length is thrown away
}
transformed parameters {
  vector[Kc] b;  // regression coefficients
  // prior contributions to the log posterior
  real lprior = 0;
  b = to_b(needs_flatcor_stanvars_r_squared() * from_total(0.5 * Kc,     R_raw, direction, root, residual_sd), residual_sd, sigma);
  lprior += normal_lpdf(Intercept | 0, 10);
  lprior += lognormal_lpdf(sigma | 0, 1);
  
  // An error on the next line? Then brm() also needs prior = flatcor_prior(...)
  b = 1 * b;
}
model {
  
  if (Kc > 1) target += -0.5 * square((norm2(direction) - 1) / 0.1) - log_direction_constant;
  else target += -log2() + std_normal_lpdf(direction);  // R_raw flat on (-1, 1), direction unused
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
