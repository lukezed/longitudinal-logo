# Time and accuracy of marginal_logo() (Table C1), compared with grouped 10-fold
# cross-validation and with exact refits for 12 persons. All fits use one processor core.
# Writes data/benchmark.csv.
#
#   Rscript simulation/benchmark.R          (about 40 hours in total)

source("R/marginal_logo.R")
dir.create("results/stan", recursive = TRUE, showWarnings = FALSE)
options(mc.cores = 1, cmdstanr_write_stan_file_dir = "results/stan")

simulate <- function(n, phi, outliers, seed) {
  n_waves <- 6
  set.seed(seed)
  id <- rep(1:n, each = n_waves)
  x <- rnorm(n * n_waves)
  u <- mvtnorm::rmvnorm(n, sigma = matrix(c(1, 0.225, 0.225, 0.25), 2))
  innovation <- 0.8 * sqrt(1 - phi^2)
  e <- if (phi == 0) rnorm(n * n_waves, 0, 0.8) else unlist(replicate(n, simplify = FALSE, {
    v <- rnorm(1, 0, innovation / sqrt(1 - phi^2))
    for (t in 2:n_waves) v[t] <- phi * v[t - 1] + rnorm(1, 0, innovation)
    v
  }))
  if (outliers) u[1:2, ] <- rbind(c(6.5, 3.5), c(-6.2, -3.2))
  data.frame(id, time = rep(1:n_waves, n), x, y = 0.5 + 0.4 * x + u[id, 1] + u[id, 2] * x + e)
}

seconds <- function(expr) system.time(expr)[["elapsed"]]

run_benchmark <- function(n, ar, outliers, rep) {
  seed <- 3e5 + 1e4 * ar + 100 * n + rep
  d <- simulate(n, if (ar) 0.6 else 0, outliers, seed)
  control <- list(adapt_delta = if (ar) 0.98 else 0.95)
  prior <- c(set_prior("normal(0, 5)", class = "Intercept"), set_prior("normal(0, 1)", class = "b"),
             set_prior("exponential(1)", class = "sd"), set_prior("exponential(1)", class = "sigma"),
             if (ar) set_prior("normal(0, 0.5)", class = "ar"))
  formula <- if (ar) y ~ x + (1 + x | id) + ar(time = time, gr = id, cov = TRUE) else y ~ x + (1 + x | id)
  fit_to <- function(data, seed) {
    brm(formula, data = data, prior = prior, backend = "cmdstanr", chains = 4, iter = 2000,
        control = control, seed = seed, refresh = 0, silent = 2)
  }
  fit_to(d, 1)                                     # compiles the model, not timed
  time_fit <- seconds(fit <- fit_to(d, seed + 1))
  time_logo <- seconds(logo <- marginal_logo(fit, exact_refit = TRUE, control = control, seed = seed + 50))

  # 10 folds of persons, scored as in kfold(joint = "group") and with marginal_log_lik()
  set.seed(seed + 99)
  fold <- sample(rep(1:10, length.out = n))[d$id]
  kfold <- kfold_marginal <- numeric(n)
  time_kfold <- 0
  for (k in 1:10) {
    test <- d[fold == k, ]
    time_kfold <- time_kfold + seconds({
      refit <- fit_to(d[fold != k, ], seed + 200 + k)
      ll <- log_lik(refit, newdata = test, allow_new_levels = TRUE, sample_new_levels = "gaussian")
      for (i in unique(test$id)) kfold[i] <- log_mean_exp(rowSums(ll[, test$id == i]))
    })
    kfold_marginal[unique(test$id)] <- apply(marginal_log_lik(refit, test), 2, log_mean_exp)
  }

  persons <- unique(c(1, 2, round(seq(5, n, length.out = 10))))
  exact <- sapply(persons, function(i) {
    log_mean_exp(marginal_log_lik(fit_to(d[d$id != i, ], seed + 500 + i), d[d$id == i, ]))
  })
  data.frame(N = n, ar = ar, outliers = outliers, rep = rep, time_fit, time_logo, time_kfold,
             refits = length(logo$refitted),
             rmse_logo = sqrt(mean((logo$pointwise[persons, "elpd_loo"] - exact)^2)),
             elpd_kfold = sum(kfold), elpd_kfold_marginal = sum(kfold_marginal))
}

if (!interactive() && sys.nframe() == 0) {
  design <- expand.grid(rep = 1:5, outliers = 0:1, n = c(100, 200, 400), ar = 0:1)
  out <- do.call(rbind, Map(run_benchmark, design$n, design$ar, design$outliers, design$rep))
  out[5:11] <- round(out[5:11], 4)
  write.csv(out, "data/benchmark.csv", row.names = FALSE)
}
