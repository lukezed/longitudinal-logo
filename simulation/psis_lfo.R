# Test of PSIS-LFO in panels (Table B1): the fit to all 8 waves is reweighted to approximate
# the fit to the first 7, 6 or 5 waves, and compared with exact refits.
#   conditional: the weights contain the random effects
#   marginal:    the random effects are integrated out first
# Writes data/psis_lfo.csv.
#
#   Rscript simulation/psis_lfo.R

source("R/marginal_logo.R")
library(cmdstanr)

n_waves <- 8
dir.create("results/stan", recursive = TRUE, showWarnings = FALSE)
model <- cmdstan_model("simulation/random_slope_ar1.stan", dir = "results/stan")

simulate <- function(n, phi, seed) {
  set.seed(seed)
  x <- matrix(rnorm(n * n_waves), n)
  u0 <- rnorm(n)
  u1 <- rnorm(n, 0, 0.45)
  e <- matrix(rnorm(n * n_waves), n)
  for (t in 2:n_waves) e[, t] <- phi * e[, t - 1] + sqrt(1 - phi^2) * e[, t]
  list(x = x, y = 0.5 + u0 + (0.4 + u1) * x + e)
}

fit_waves <- function(d, waves, use_ar, seed) {
  fit <- model$sample(
    data = list(N = nrow(d$y), T = length(waves), y = d$y[, waves], x = d$x[, waves], use_ar = use_ar),
    chains = 4, parallel_chains = 4, iter_warmup = 800, iter_sampling = 800, adapt_delta = 0.95,
    seed = seed, refresh = 0, show_messages = FALSE
  )
  unclass(fit$draws(c("b0", "b1", "tau0", "tau1", "sigma", "phi", "u0", "u1"), format = "matrix"))
}

# log p(y_i,1:t | theta): draws x people
marginal_density <- function(draws, d, t) {
  x <- as.vector(t(d$x[, 1:t]))
  log_density(as.vector(t(d$y[, 1:t])), cbind(1, x), cbind(1, x), 1:t, draws[, c("b0", "b1")],
              draws[, c("tau0", "tau1")], NULL, draws[, "sigma"], draws[, "phi"])
}

# log p(y_it | theta, u_i, y_i,t-1): draws x people
conditional_density <- function(draws, d, t) {
  n <- nrow(d$y)
  u0 <- draws[, sprintf("u0[%d]", 1:n)]
  u1 <- draws[, sprintf("u1[%d]", 1:n)]
  b0 <- as.vector(draws[, "b0"])
  b1 <- as.vector(draws[, "b1"])
  residual <- function(t) {
    -sweep(b0 + u0 + sweep(b1 + u1, 2, d$x[, t], `*`), 2, d$y[, t])
  }
  dnorm(residual(t), as.vector(draws[, "phi"]) * residual(t - 1), as.vector(draws[, "sigma"]), log = TRUE)
}

# PSIS estimate of the elpd of the next wave; log_ratio has one value per draw
reweight <- function(log_ratio, log_lik) {
  psis <- suppressWarnings(loo::psis(log_ratio, r_eff = NA))
  log_weights <- as.vector(weights(psis))
  c(k = psis$diagnostics$pareto_k,
    elpd = sum(apply(log_weights + log_lik, 2, function(v) max(v) + log(sum(exp(v - max(v)))))))
}

run_panel <- function(n, use_ar, rep) {
  seed <- 1e5 * (use_ar + 1) + 1000 * rep + n
  d <- simulate(n, if (use_ar) 0.6 else 0, seed)
  full <- fit_waves(d, 1:n_waves, use_ar, seed + 10)
  do.call(rbind, lapply(7:5, function(last) {
    next_wave <- function(draws) marginal_density(draws, d, last + 1) - marginal_density(draws, d, last)
    exact <- mean(sapply(c(100, 200), function(s) {
      sum(apply(next_wave(fit_waves(d, 1:last, use_ar, seed + s + last)), 2, log_mean_exp))
    }))
    removed <- lapply((last + 1):n_waves, function(t) conditional_density(full, d, t))
    conditional <- reweight(-rowSums(sapply(removed, rowSums)), removed[[1]])
    marginal <- reweight(rowSums(marginal_density(full, d, last) - marginal_density(full, d, n_waves)),
                         next_wave(full))
    data.frame(N = n, ar = use_ar, rep = rep, last_wave = last,
               k_conditional = conditional[["k"]], k_marginal = marginal[["k"]],
               error_conditional = conditional[["elpd"]] - exact,
               error_marginal = marginal[["elpd"]] - exact)
  }))
}

if (!interactive() && sys.nframe() == 0) {
  design <- expand.grid(rep = 1:5, n = c(25, 50, 100, 200, 400, 800), use_ar = 0:1)
  out <- do.call(rbind, Map(run_panel, design$n, design$use_ar, design$rep))
  out[5:8] <- round(out[5:8], 3)
  write.csv(out, "data/psis_lfo.csv", row.names = FALSE)
}
