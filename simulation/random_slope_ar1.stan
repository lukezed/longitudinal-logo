// Random intercept and slope with independent (use_ar = 0) or AR(1) residuals
data {
  int<lower=1> N;
  int<lower=1> T;
  matrix[N, T] y;
  matrix[N, T] x;
  int<lower=0, upper=1> use_ar;
}
parameters {
  real b0;
  real b1;
  real<lower=0> tau0;
  real<lower=0> tau1;
  real<lower=0> sigma;
  real<lower=-0.95, upper=0.95> phi_raw;
  vector[N] z0;
  vector[N] z1;
}
transformed parameters {
  vector[N] u0 = tau0 * z0;
  vector[N] u1 = tau1 * z1;
  real phi = use_ar ? phi_raw : 0.0;
}
model {
  b0 ~ normal(0, 5);
  b1 ~ normal(0, 1);
  tau0 ~ exponential(1);
  tau1 ~ exponential(1);
  sigma ~ exponential(1);
  phi_raw ~ normal(0, 0.5);
  z0 ~ std_normal();
  z1 ~ std_normal();
  if (use_ar == 0) {
    for (i in 1:N) {
      y[i] ~ normal(b0 + u0[i] + (b1 + u1[i]) * x[i], sigma);
    }
  } else {
    real sd_init = sigma / sqrt(1.0 - square(phi));
    for (i in 1:N) {
      row_vector[T] mu = b0 + u0[i] + (b1 + u1[i]) * x[i];
      row_vector[T] e = y[i] - mu;
      e[1] ~ normal(0, sd_init);
      for (t in 2:T) {
        e[t] ~ normal(phi * e[t - 1], sigma);
      }
    }
  }
}
