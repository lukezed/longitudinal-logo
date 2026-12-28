# Checks reported in the text, footnotes and table notes of the paper; reads results/simulation/.

source("simulation/select_model.R")
read <- function(cells) {
  files <- sprintf("results/simulation/cell%02d_rep%02d.rds", rep(cells, each = 50), 1:50)
  lapply(files, readRDS)
}
candidates <- function(x) grep("b_true", colnames(x$loo), value = TRUE, invert = TRUE)
shape <- function(model) sub("_ar$", "", sub("^[bw]_", "", model))

# LOO against 10-fold cross-validation over observations (2-SE rule)
d <- do.call(rbind, lapply(read(c(12, 29:31)), function(x) {
  m <- candidates(x)
  data.frame(cell = x$condition$cell, loo = select_model(x$loo[, m], 2), kfold = select_model(x$kfold[, m], 2))
}))
person_level <- function(model) grepl("^(AR1_)?b_", model)
cat("Same model selected by LOO and 10-fold:", sum(d$loo == d$kfold), "of", nrow(d), "\n")
cat("Person-level predictor only with LOO / only with 10-fold:",
    sum(person_level(d$loo) & !person_level(d$kfold)), "/", sum(!person_level(d$loo) & person_level(d$kfold)), "\n")
growth <- d[d$cell != 12, ]
cat("Study 3, same shape of growth:", sum(shape(growth$loo) == shape(growth$kfold)), "of", nrow(growth), "\n\n")

# Study 3: LFO with longer first training sets (6 or 7 instead of 5 waves)
same_shape <- sapply(29:32, function(cell) {
  rowMeans(sapply(read(cell), function(x) {
    select <- function(waves) shape(select_model(apply(x$lfo[, waves, candidates(x), drop = FALSE], c(1, 3), sum), 2))
    c(from_6 = select(2:3), from_7 = select(3)) == select(1:3)
  }))
})
colnames(same_shape) <- paste0("cell", 29:32)
cat("Data sets (%) in which LFO selects the same shape with a later start:\n")
print(100 * same_shape)

# Study 3: the quadratic model has one random slope more than the other curves. Data sets (of 50)
# in which the quadratic curve is selected if this slope counts as an addition (2-SE rule):
original <- additions
quadratic <- grepl("quad", names(additions))
additions[quadratic] <- additions[quadratic] + 1
selected <- sapply(29:32, function(cell) {
  rowSums(sapply(read(cell), function(x) {
    m <- candidates(x)
    scores <- list(WAIC = x$waic, LOO = x$loo, LOGO = x$logo, LFO = apply(x$lfo, c(1, 3), sum))
    sapply(scores, function(s) shape(select_model(s[, m], 2))) == "quad"
  }))
})
colnames(selected) <- paste0("cell", 29:32)
cat("\nQuadratic curve selected if its second random slope is counted:\n")
print(selected)
additions <- original

# Study 1, large effect, 8 waves, independent residuals: LOO without the model with x1c alone
panels <- read(9)
loss <- sapply(panels, function(x) {
  m <- setdiff(colnames(x$loo), "w_x1")
  100 * (max(x$accuracy["new_people", ]) - x$accuracy["new_people", select_model(x$loo[, m], 2)])
})
cat("\nLoss of LOO without the candidate w_x1:", round(mean(loss), 1), "\n")

# Data sets in which a model fitted to the full panel had a divergence or R-hat > 1.05
files <- list.files("results/simulation", "^cell[0-9]+_rep[0-9]+[.]rds$", full.names = TRUE)
affected <- sapply(files, function(f) {
  d <- subset(readRDS(f)$diagnostics, phase == "main")
  any(d$max_rhat > 1.05 | d$divergent > 0)
})
cat("Data sets with convergence warnings in the full panel:", sum(affected), "\n")
