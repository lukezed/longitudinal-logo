// Growth model with AR(1) residuals; the random effects are integrated out.
// The same waves are observed for all persons, so that they share one covariance matrix.
data {
  int<lower=1> N;
  int<lower=1> T;
  int<lower=1> K;            // fixed effects without the intercept
  int<lower=1> Q;            // random effects with the intercept
  matrix[N, T] y;
  array[K] matrix[N, T] X;   // centered
  matrix[T, Q] Z;
}
parameters {
  real Intercept;
  vector[K] beta;
  vector<lower=0>[Q] tau;
  real<lower=0> sigma;
  real<lower=-1, upper=1> phi;
}
model {
  matrix[T, T] V;
  for (t in 1:T) for (u in 1:T) V[t, u] = square(sigma) / (1 - square(phi)) * pow(phi, abs(t - u));
  for (q in 1:Q) V += square(tau[q]) * Z[, q] * Z[, q]';
  matrix[N, T] r = y - Intercept;
  for (k in 1:K) r -= beta[k] * X[k];
  matrix[T, T] L = cholesky_decompose(V);
  target += -N * sum(log(diagonal(L))) - 0.5 * dot_self(to_vector(mdivide_left_tri_low(L, r')));

  Intercept ~ normal(0, 5);
  beta ~ normal(0, 2);
  tau ~ exponential(1);
  sigma ~ exponential(1);
  phi ~ normal(0, 0.5);
}
