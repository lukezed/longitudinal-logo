# Densities that condition on the random effects, and the true accuracy for later waves.
# (Densities with the random effects integrated out: R/marginal_logo.R.)

# draws x rows matrix of log p(y_it | theta, b_i, the person's other waves in d).
# Without autocorrelation the other waves do not matter; with AR(1) residuals only the
# nearest observed waves before and after t do. d is sorted by person and wave.
conditional_log_lik <- function(fit, d) {
  e <- residual_draws(fit, d)
  sigma <- draws_of(fit, "sigma")
  if (!has_ar_residuals(fit)) return(dnorm(e, 0, sigma, log = TRUE))

  ar <- draws_of(fit, "ar[1]")
  n <- nrow(d)
  same <- d$id[-1] == d$id[-n]
  gap <- ifelse(same, diff(d$time), NA)
  r_before <- outer(ar, c(NA, gap), `^`)
  r_after <- outer(ar, c(gap, NA), `^`)
  r_before[is.na(r_before)] <- r_after[is.na(r_after)] <- 0      # no neighbor
  before <- r_before / (1 - r_before^2)
  after <- r_after / (1 - r_after^2)
  precision <- 1 + r_before * before + r_after * after
  mean <- (before * e[, c(1, 1:(n - 1))] + after * e[, c(2:n, n)]) / precision
  dnorm(e, mean, sigma / sqrt((1 - ar^2) * precision), log = TRUE)
}

# Expected log density of later waves under their true normal distribution, one value per
# row of `future`, computed by Gauss-Hermite quadrature. The true mean depends on the residual at
# the last wave, also for persons whose last wave is missing (cell 18).
future_accuracy <- function(fit, observed, future) {
  mu <- posterior_linpred(fit, newdata = future, incl_autocor = FALSE)
  sigma <- draws_of(fit, "sigma")
  if (has_ar_residuals(fit)) {
    ar <- draws_of(fit, "ar[1]")
    last <- observed[!duplicated(observed$id, fromLast = TRUE), ]
    last <- last[match(future$id, last$id), ]
    decay <- outer(ar, future$time - last$time, `^`)
    mu <- mu + decay * residual_draws(fit, last)
    sigma <- sigma * sqrt((1 - decay^2) / (1 - ar^2))
  }
  out <- 0
  for (k in seq_along(nodes$x)) {
    y <- future$y_mean + sqrt(2) * future$y_sd * nodes$x[k]
    log_density <- dnorm(rep(y, each = nrow(mu)), mu, sigma, log = TRUE)
    out <- out + nodes$weight[k] * apply(matrix(log_density, nrow(mu)), 2, log_mean_exp)
  }
  out
}

# 20 nodes, from the eigenvalues of the Jacobi matrix
nodes <- local({
  k <- 1:19
  J <- matrix(0, 20, 20)
  J[cbind(k, k + 1)] <- J[cbind(k + 1, k)] <- sqrt(k / 2)
  e <- eigen(J)
  list(x = e$values, weight = e$vectors[1, ]^2)
})

residual_draws <- function(fit, d) {
  mu <- posterior_linpred(fit, newdata = d, incl_autocor = FALSE)
  matrix(d$y, nrow(mu), ncol(mu), byrow = TRUE) - mu
}

draws_of <- function(fit, variable) as.matrix(fit, variable = variable)[, 1]

has_ar_residuals <- function(fit) "ar[1]" %in% variables(fit)
