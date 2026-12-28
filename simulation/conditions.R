# The 30 conditions of the paper, one row each. `cell` is part of the random seeds and of the
# file names; the numbers 20, 21 and 25 to 28 are not used.

conditions <- data.frame(
  cell      = c(1:19, 22:24, 29:36),
  study     = c(rep(1, 18), rep(2, 4), rep(3, 4), rep(2, 4)),
  N         = 200,            # people
  T         = 8,              # waves
  effect    = 0.8,            # person-level effect: Delta in Studies 1 and 2, beta_b in Study 3
  phi       = 0.6,            # autocorrelation of the residuals
  phi_z1    = 0.8,            # autocorrelation of the unrelated predictor z1
  reliability = 1,            # reliability of the predictor x1
  cor_re    = 0,              # correlation of random intercepts and slopes
  p_missing = 0,              # probability that a wave is missing
  sd_prior  = "exponential(1)",
  t0        = NA,             # wave of fastest growth (Study 3)
  lfo_start = NA,             # first training set of LFO, in waves; NA = no LFO
  kfold     = FALSE           # 10-fold cross-validation over observations
)
set <- function(cells, ...) {
  new <- list(...)
  conditions[match(cells, conditions$cell), names(new)] <<- new
}

# Study 1: 3 (effect) x 2 (autocorrelation) x 2 (waves)
set(1:12, effect = rep(c(0, 0.4, 0.8), 4), phi = rep(c(0, 0.6), each = 3, times = 2),
    T = rep(c(4, 8), each = 6))
# Study 1: one feature changed
set(13, phi = 0.3)
set(14, phi_z1 = 0.3)
set(15, reliability = 0.7)
set(16, sd_prior = "normal(0, 0.5)")
set(17, cor_re = 0.4)
set(18, p_missing = 0.2)
# Study 2
set(c(19, 35, 36), N = 400, effect = c(0.8, 0, 0.4))
set(c(23, 33, 34), T = 20, effect = c(0.8, 0, 0.4))
set(22, T = 12)
set(24, T = 20, phi = 0)
# Study 3: growth levels off; continues; levels off, autocorrelated; levels off, no effect
set(29:32, effect = c(1, 1, 1, 0), phi = c(0, 0, 0.5, 0), t0 = c(3.5, 7, 3.5, 3.5), lfo_start = 5)

set(c(3, 4, 6), lfo_start = 3)
set(c(9, 10, 12), lfo_start = 4)
set(c(12, 29:31), kfold = TRUE)
rm(set)

# The data seed does not depend on the effect or on phi: conditions with the same number of
# people and waves share their random draws.
make_seeds <- function(cond, rep) {
  data <- (if (cond$study == 3) 3e8 else 1e8) + rep * 1e5 + cond$T * 2000 + cond$N
  missing <- data + 3e8
  fit <- 1e9 + rep * 1e7 + cond$cell * 1e5
  list(
    data = data, new_people = data + 5e8,
    missing = missing, missing_new_people = missing + 5e4,
    folds = fit + 9e4,
    main = function(model) {
      # AR1_b_x1 did not finish sampling with its planned seed in this one data set.
      fit + model + if (cond$cell == 22 && rep == 8 && model == 10) 1000 else 0
    },
    kfold = function(model, fold) fit + 1e4 + model * 100 + fold,
    lfo = function(model, last_wave) fit + 3e4 + model * 100 + last_wave,
    logo = function(model) fit + 5e4 + model * 1500 + 1
  )
}
