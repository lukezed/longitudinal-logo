# Simulated panels. simulate_panel() returns the training waves 1 to T (y = NA if a wave is
# missing) and the later waves (T + 1; in Study 3 also T + 2). y_mean and y_sd describe the
# true distribution of a later wave given the person's random effects and earlier waves.

simulate_panel <- function(cond, n, seed, seed_missing) {
  set.seed(seed)
  d <- if (cond$study == 3) simulate_growth(cond, n) else simulate_stationary(cond, n)
  train <- d$time <= cond$T
  if (cond$p_missing > 0) {
    set.seed(seed_missing)
    d$y[train] <- ave(d$y[train], d$id[train], FUN = function(y) delete_waves(y, cond$p_missing))
  }
  d <- if (cond$study == 3) add_time_terms(d, cond$T, cond$t0) else add_person_mean(d, cond$T)
  list(train = d[train, ], future = d[!train, ])
}

# Studies 1 and 2. The order of the random draws is fixed, so that conditions with the same
# seed differ only in the parameters.
simulate_stationary <- function(cond, n) {
  n_waves <- cond$T + 1
  noise <- function() matrix(rnorm(n * n_waves), n)
  age <- rnorm(n)
  female <- rbinom(n, 1, 0.5)
  ses <- rnorm(n)
  level <- rnorm(n)
  w <- ar1(noise(), 0.8)
  z1 <- ar1(noise(), cond$phi_z1)
  u0 <- rnorm(n)
  u1 <- 0.45 * (cond$cor_re * u0 + sqrt(1 - cond$cor_re^2) * rnorm(n))
  e <- ar1(noise(), cond$phi)
  # Without measurement error, x1 = level + w has variance 2.
  error <- sqrt(2 * (1 - cond$reliability) / cond$reliability) * rnorm(n * n_waves)

  beta_w <- 0.4
  beta_b <- beta_w + cond$effect
  mu <- 0.2 * age + 0.2 * female + 0.2 * ses + beta_b * level + (beta_w + u1) * w + u0
  per_wave <- function(v) rep(v, each = n_waves)
  d <- data.frame(id = per_wave(1:n), time = rep(1:n_waves, n),
                  age = per_wave(age), female = per_wave(female), ses = per_wave(ses),
                  z1 = by_person(z1), x1 = by_person(level + w) + error)
  cbind(d, outcome(mu, e, cond, sd = 1))
}

# Study 3: logistic growth
simulate_growth <- function(cond, n) {
  n_waves <- cond$T + 2
  x <- rnorm(n)
  b0 <- rnorm(n, 0, 0.8)
  b1 <- rnorm(n, 0, 0.45)
  e <- ar1(matrix(rnorm(n * n_waves), n), cond$phi, sd = 0.7)
  g <- growth(1:n_waves, cond$T, cond$t0)
  mu <- cond$effect * x + b0 + outer(1 + b1, g)
  d <- data.frame(id = rep(1:n, each = n_waves), time = rep(1:n_waves, n), x = rep(x, each = n_waves))
  cbind(d, outcome(mu, e, cond, sd = 0.7))
}

# mu and e are people x waves matrices; sd is the standard deviation of the residuals.
outcome <- function(mu, e, cond, sd) {
  h <- pmax(col(mu) - cond$T, 0)
  data.frame(y = by_person(mu + e),
             y_mean = by_person(mu + cond$phi^h * e[, cond$T]),
             y_sd = by_person(sd * sqrt(1 - cond$phi^(2 * h))))
}

by_person <- function(m) as.vector(t(m))

# Turns standard normal draws (people x waves) into stationary AR(1) series.
ar1 <- function(z, phi, sd = 1) {
  z[, 1] <- sd * z[, 1]
  for (t in 2:ncol(z)) z[, t] <- phi * z[, t - 1] + sd * sqrt(1 - phi^2) * z[, t]
  z
}

delete_waves <- function(y, p) {
  keep <- runif(length(y)) >= p
  if (sum(keep) < 2) keep[sample(length(y), 2)] <- TRUE
  ifelse(keep, y, NA)
}

# Person mean of x1 (x1m) and deviation from it (x1c), from the observed waves up to last_wave
add_person_mean <- function(d, last_wave) {
  used <- d$time <= last_wave & !is.na(d$y)
  d$x1m <- tapply(d$x1[used], d$id[used], mean)[as.character(d$id)] |> as.vector()
  d$x1c <- d$x1 - d$x1m
  d
}

# Time variables of Study 3, centered over the waves 1 to last_wave
add_time_terms <- function(d, last_wave, t0) {
  waves <- 1:last_wave
  center <- function(f) f(d$time) - mean(f(waves))
  d$ts <- (d$time - mean(waves)) / 2
  d$ts2 <- d$ts^2 - mean(((waves - mean(waves)) / 2)^2)
  d$lt <- center(log)
  spline <- splines::ns(waves, df = 3, Boundary.knots = c(1, last_wave))
  d[c("sp1", "sp2", "sp3")] <- sweep(predict(spline, d$time), 2, colMeans(spline))
  d$g <- growth(d$time, last_wave, t0)
  d
}

growth <- function(time, last_wave, t0) {
  g <- function(t) 4 / (1 + exp(-0.9 * (t - t0)))
  g(time) - mean(g(1:last_wave))
}
