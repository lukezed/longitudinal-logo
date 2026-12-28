# Simulates data sets, fits the candidate models and computes WAIC, LOO, LOGO, LFO and the true
# predictive accuracy. Writes one file per data set to results/simulation/.
#
#   Rscript simulation/run_simulation.R <cells> <replications>
#   Rscript simulation/run_simulation.R 1:12 1:50
#
# One data set takes between about 10 minutes and several hours on four cores. Existing files
# are skipped, so that a run can be split over machines or continued.

source("R/marginal_logo.R")
for (f in c("conditions", "generate_data", "models", "predictive_density")) {
  source(file.path("simulation", paste0(f, ".R")))
}
# Compiled models are kept and reused.
dir.create("results/stan", recursive = TRUE, showWarnings = FALSE)
dir.create("results/simulation", showWarnings = FALSE)
options(cmdstanr_write_stan_file_dir = "results/stan")

run_data_set <- function(cond, rep) {
  seeds <- make_seeds(cond, rep)
  panel <- simulate_panel(cond, cond$N, seeds$data, seeds$missing)
  new_people <- simulate_panel(cond, 5000, seeds$new_people, seeds$missing_new_people)$train
  observed <- panel$train[!is.na(panel$train$y), ]
  models <- candidate_models(cond)
  results <- lapply(seq_along(models), function(m) {
    evaluate_model(models[m], m, cond, seeds, panel, observed, new_people)
  })
  column <- function(name) do.call(cbind, setNames(lapply(results, `[[`, name), names(models)))
  list(
    condition = cond, rep = rep, person = observed$id,
    # one column per model; one row per observation (WAIC, LOO, 10-fold) or person (LOGO)
    waic = column("waic"), loo = column("loo"), kfold = column("kfold"), logo = column("logo"),
    # people x held-out waves x models
    lfo = if (!is.na(cond$lfo_start)) simplify2array(lapply(setNames(results, names(models)), `[[`, "lfo")),
    # true accuracy: mean per person of one row per task
    accuracy = column("accuracy"),
    diagnostics = do.call(rbind, lapply(results, `[[`, "diagnostics"))
  )
}

evaluate_model <- function(terms, m, cond, seeds, panel, observed, new_people) {
  fit <- fit_model(terms, panel$train, cond, seeds$main(m))
  ll <- conditional_log_lik(fit, observed)
  chain <- rep(1:4, each = nrow(ll) / 4)
  loo <- suppressWarnings(loo::loo(ll, r_eff = loo::relative_eff(exp(ll), chain_id = chain)))
  logo <- marginal_logo(fit, exact_refit = TRUE, seed = seeds$logo(m), iter = 4000, warmup = 2000,
                        control = list(adapt_delta = 0.99, max_treedepth = 12))

  draws <- round(seq(1, ndraws(fit), length.out = 400))
  later <- future_accuracy(fit, observed, panel$future)
  waves_ahead <- panel$future$time - cond$T
  accuracy <- c(
    new_people = mean(apply(marginal_log_lik(fit, new_people, draws), 2, log_mean_exp)),
    next_wave = mean(later[waves_ahead == 1]),
    second_wave = mean(later[waves_ahead == 2])       # NaN in Studies 1 and 2
  )
  out <- list(
    waic = suppressWarnings(loo::waic(ll))$pointwise[, "elpd_waic"],
    loo = loo$pointwise[, "elpd_loo"], logo = logo$pointwise[, "elpd_loo"], accuracy = accuracy,
    diagnostics = data.frame(diagnose(fit, names(terms), "main"),
                             high_k_loo = sum(loo$diagnostics$pareto_k > 0.7),
                             refits_logo = length(logo$refitted))
  )
  if (cond$kfold) out <- add_kfold(out, terms, m, cond, seeds, observed)
  if (!is.na(cond$lfo_start)) out <- add_lfo(out, terms, m, cond, seeds, panel)
  out
}

# 10-fold cross-validation over observations. Adjacent waves of a person are in different folds.
add_kfold <- function(out, terms, m, cond, seeds, observed) {
  set.seed(seeds$folds)
  shift <- sample(rep(0:9, length.out = cond$N))
  fold <- (observed$time - 1 + shift[observed$id]) %% 10 + 1
  out$kfold <- numeric(nrow(observed))
  for (k in 1:10) {
    train <- observed
    train$y[fold == k] <- NA
    fit <- fit_model(terms, train, cond, seeds$kfold(m, k), refit = TRUE)
    ll <- conditional_log_lik(fit, observed)[, fold == k]
    out$kfold[fold == k] <- apply(ll, 2, log_mean_exp)
  }
  out
}

# LFO: fit to waves 1 to t, predict wave t + 1
add_lfo <- function(out, terms, m, cond, seeds, panel) {
  out$lfo <- NULL
  for (t in cond$lfo_start:(cond$T - 1)) {
    d <- panel$train[panel$train$time <= t + 1, ]
    d <- if (cond$study == 3) add_time_terms(d, t, cond$t0) else add_person_mean(d, t)
    fit <- fit_model(terms, d[d$time <= t, ], cond, seeds$lfo(m, t), refit = TRUE)
    ll <- conditional_log_lik(fit, d)[, d$time == t + 1]
    out$lfo <- cbind(out$lfo, apply(ll, 2, log_mean_exp))
    out$diagnostics <- rbind(out$diagnostics, data.frame(
      diagnose(fit, names(terms), paste0("lfo_", t)), high_k_loo = NA, refits_logo = NA))
  }
  out
}

diagnose <- function(fit, model, phase) {
  shared <- grep("^(b_|sd_|cor_|sigma|ar\\[)", variables(fit), value = TRUE)
  data.frame(model = model, phase = phase, max_rhat = max(rhat(fit, pars = shared)),
             divergent = sum(subset(nuts_params(fit), Parameter == "divergent__")$Value))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript simulation/run_simulation.R <cells> <replications>")
cells <- eval(str2lang(args[1]))
stopifnot(cells %in% conditions$cell)
for (rep in eval(str2lang(args[2]))) {
  for (cell in cells) {
    file <- sprintf("results/simulation/cell%02d_rep%02d.rds", cell, rep)
    if (file.exists(file)) next
    result <- run_data_set(conditions[conditions$cell == cell, ], rep)
    saveRDS(result, paste0(file, ".tmp"))
    file.rename(paste0(file, ".tmp"), file)
    message(Sys.time(), "  ", file)
  }
}
