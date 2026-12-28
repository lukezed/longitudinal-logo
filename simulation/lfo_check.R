# Check of LFO in the Study 3 condition with autocorrelated residuals (cell 31), where some of
# the brms fits had divergent transitions: the autoregressive models are refitted with the
# random effects integrated out. Writes the scores to results/lfo_check/ and compares the
# selected models with those based on the brms fits.
#
#   Rscript simulation/lfo_check.R          needs results/simulation/cell31_rep*.rds

source("R/marginal_logo.R")
for (f in c("conditions", "generate_data", "models")) source(file.path("simulation", paste0(f, ".R")))
library(cmdstanr)
dir.create("results/lfo_check", recursive = TRUE, showWarnings = FALSE)
dir.create("results/stan", showWarnings = FALSE)
stan_model <- cmdstan_model("simulation/growth_ar1_marginal.stan", dir = "results/stan")

cond <- conditions[conditions$cell == 31, ]
fixed <- list(b_log_ar = c("x", "lt"), b_quad_ar = c("x", "ts", "ts2"),
              b_spline_ar = c("x", "sp1", "sp2", "sp3"), b_true_ar = c("x", "g"))
random <- list(b_log_ar = "lt", b_quad_ar = c("ts", "ts2"), b_spline_ar = "ts", b_true_ar = "g")

# Scores of wave t + 1 for all persons, from a fit to waves 1 to t
lfo_scores <- function(model, t, train, seed) {
  d <- add_time_terms(train[train$time <= t + 1, ], t, cond$t0)
  past <- d$time <= t
  X <- as.matrix(d[fixed[[model]]])
  X <- sweep(X, 2, colMeans(X[past, ]))
  Z <- cbind(1, as.matrix(d[random[[model]]]))
  people_by_wave <- function(v) matrix(v, cond$N, t, byrow = TRUE)
  fit <- stan_model$sample(
    data = list(N = cond$N, T = t, K = ncol(X), Q = ncol(Z), y = people_by_wave(d$y[past]),
                X = lapply(seq_len(ncol(X)), function(k) people_by_wave(X[past, k])), Z = Z[1:t, ]),
    chains = 4, parallel_chains = 4, iter_warmup = 2000, iter_sampling = 2000,
    adapt_delta = 0.99, max_treedepth = 12, seed = seed, refresh = 0, show_messages = FALSE
  )
  draws <- function(v) unclass(fit$draws(v, format = "matrix"))
  density <- function(rows, waves) {
    log_density(d$y[rows], cbind(1, X)[rows, ], Z[rows, ], waves, draws(c("Intercept", "beta")),
                draws("tau"), NULL, draws("sigma"), draws("phi"))
  }
  list(elpd = apply(density(TRUE, 1:(t + 1)) - density(past, 1:t), 2, log_mean_exp),
       divergent = sum(fit$diagnostic_summary(quiet = TRUE)$num_divergent))
}

for (rep in 1:50) {
  file <- sprintf("results/lfo_check/rep%02d.rds", rep)
  if (file.exists(file)) next
  seeds <- make_seeds(cond, rep)
  train <- simulate_panel(cond, cond$N, seeds$data)$train
  scores <- lapply(setNames(names(fixed), names(fixed)), function(model) {
    lapply(5:7, function(t) lfo_scores(model, t, train, seeds$lfo(match(model, names(fixed)), t) + 1e4))
  })
  saveRDS(list(lfo = sapply(scores, function(s) Reduce(`+`, lapply(s, `[[`, "elpd"))),
               divergent = sum(unlist(lapply(scores, lapply, `[[`, "divergent")))), file)
}

source("simulation/select_model.R")
same <- sapply(1:50, function(rep) {
  brms <- readRDS(sprintf("results/simulation/cell31_rep%02d.rds", rep))$lfo |> apply(c(1, 3), sum)
  check <- brms
  marginal <- readRDS(sprintf("results/lfo_check/rep%02d.rds", rep))
  check[, colnames(marginal$lfo)] <- marginal$lfo
  main <- !grepl("b_true", colnames(brms))
  c(sapply(1:2, function(k) select_model(brms[, main], k) == select_model(check[, main], k)),
    divergent = marginal$divergent)
})
cat("Same model selected (1-SE, 2-SE rule):", rowSums(same[1:2, ]), "of 50; divergent transitions:",
    sum(same["divergent", ]), "\n")
