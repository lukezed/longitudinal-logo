# Reads results/simulation/ and writes the tables behind the results of the paper to data/:
#   picks.csv            selected model and its loss, per data set, criterion and rule
#   contrasts.csv        elpd difference between two matched models, per data set and criterion
#   best_candidates.csv  Study 3: the most accurate candidate for each task
#   diagnostics.csv      sampler and PSIS diagnostics per condition and type of fit
# Losses and accuracies are in points of elpd per 100 people, contrasts in points for all N people.

library(parallel)

source("simulation/select_model.R")

summarize_data_set <- function(file) {
  x <- readRDS(file)
  cond <- x$condition
  id <- data.frame(cell = cond$cell, rep = x$rep, N = cond$N, T = cond$T, phi = cond$phi, effect = cond$effect)
  scores <- list(WAIC = x$waic, LOO = x$loo, LOGO = x$logo,
                 LFO = if (!is.null(x$lfo)) apply(x$lfo, c(1, 3), sum))
  scores <- scores[!sapply(scores, is.null)]
  accuracy <- 100 * x$accuracy
  is_true <- grepl("b_true", colnames(accuracy))
  sets <- list(main = colnames(accuracy)[!is_true], with_true = if (any(is_true)) colnames(accuracy))

  grid <- expand.grid(rule = 1:2, criterion = names(scores), set = names(sets)[lengths(sets) > 0],
                      stringsAsFactors = FALSE)
  picks <- do.call(rbind, Map(function(rule, criterion, set) {
    a <- accuracy[, sets[[set]]]
    model <- select_model(scores[[criterion]][, sets[[set]]], rule)
    best <- function(v) names(which.max(v))
    two_waves <- (a["next_wave", ] + a["second_wave", ]) / 2
    cbind(id, set, criterion, rule, model,
          loss_new = max(a["new_people", ]) - a["new_people", model],
          loss_future = max(a["next_wave", ]) - a["next_wave", model],
          loss_future2 = if (cond$study == 3) max(two_waves) - two_waves[[model]] else NA,
          best_new = best(a["new_people", ]), best_future = best(a["next_wave", ]),
          acc_new = max(a["new_people", ]), acc_future = max(a["next_wave", ]))
  }, grid$rule, grid$criterion, grid$set))

  diagnostics <- cbind(id["cell"], x$diagnostics, observations = length(x$person), row.names = NULL)
  if (cond$study == 3) {
    a <- accuracy[, sets$main]
    tasks <- c("next" = "next_wave", after = "second_wave", new = "new_people")
    best <- data.frame(id[c("cell", "rep")], task = names(tasks),
                       model = colnames(a)[apply(a[tasks, ], 1, which.max)])
    return(list(picks = picks, best = best, diagnostics = diagnostics))
  }

  ar <- if (cond$phi > 0) "AR1_" else ""
  pairs <- list(person_effect = paste0(ar, c("b_x1", "raw_x1")), x1_slope = paste0(ar, c("b_x1", "b_ri")),
                z1_slope = paste0(ar, c("b_x1z1", "b_x1")), z1_slope_no_ar = c("b_x1z1", "b_x1"),
                ar_term = c("AR1_b_x1", "b_x1"))
  grid <- expand.grid(criterion = names(scores), contrast = names(pairs), stringsAsFactors = FALSE)
  contrasts <- do.call(rbind, Map(function(criterion, contrast) {
    m <- pairs[[contrast]]
    d <- scores[[criterion]][, m[1]] - scores[[criterion]][, m[2]]
    gain <- accuracy["new_people", m[1]] - accuracy["new_people", m[2]]
    cbind(id, contrast, criterion, diff = sum(d), se = sqrt(length(d)) * sd(d), true_new = gain * cond$N / 100)
  }, grid$criterion, grid$contrast))
  list(picks = picks, contrasts = contrasts, diagnostics = diagnostics)
}

files <- list.files("results/simulation", "^cell[0-9]+_rep[0-9]+[.]rds$", full.names = TRUE)
results <- mclapply(files, summarize_data_set, mc.cores = 4)
bind <- function(name) do.call(rbind, lapply(results, `[[`, name))
stopifnot(length(files) == 1500, nrow(unique(bind("picks")[c("cell", "rep")])) == 1500)

d <- bind("diagnostics")
d$lfo <- d$phase != "main"
d$fits <- 1
d$high_rhat <- d$max_rhat > 1.05
d$with_divergences <- d$divergent > 0
diagnostics <- aggregate(cbind(fits, high_rhat, with_divergences, high_k_loo, observations, refits_logo) ~ cell + lfo,
                         d, sum, na.action = na.pass)

write_table <- function(d, name) {
  double <- sapply(d, is.double)
  d[double] <- lapply(d[double], round, 4)
  write.csv(d, file.path("data", paste0(name, ".csv")), row.names = FALSE)
}
write_table(bind("picks"), "picks")
write_table(bind("contrasts"), "contrasts")
write_table(bind("best"), "best_candidates")
write_table(diagnostics, "diagnostics")
