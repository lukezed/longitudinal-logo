# Candidate models. Each entry gives the terms of the formula after "y ~". The order matters:
# the position of a model is part of its random seed.

library(brms)

candidate_models <- function(cond) {
  if (cond$study == 3) {
    m <- c(
      b_lin    = "x + ts + (1 + ts || id)",
      w_log    = "lt + (1 + lt || id)",
      b_log    = "x + lt + (1 + lt || id)",
      w_quad   = "ts + ts2 + (1 + ts + ts2 || id)",
      b_quad   = "x + ts + ts2 + (1 + ts + ts2 || id)",
      w_spline = "sp1 + sp2 + sp3 + (1 + ts || id)",
      b_spline = "x + sp1 + sp2 + sp3 + (1 + ts || id)",
      b_true   = "x + g + (1 + g || id)"
    )
    if (cond$phi == 0) return(m)
    ar <- m[c("b_log", "b_quad", "b_spline", "b_true")]
    return(c(m, setNames(paste(ar, "+", ar_term), paste0(names(ar), "_ar"))))
  }

  m <- c(
    raw_ri = "x1 + (1 | id)",
    b_ri   = "x1c + x1m + (1 | id)",
    w_x1   = "x1c + (1 + x1c || id)",
    raw_x1 = "x1 + (1 + x1c || id)",
    b_x1   = "x1c + x1m + (1 + x1c || id)",
    b_x1z1 = "x1c + x1m + (1 + x1c + z1 || id)"
  )
  if (cond$cor_re > 0) {
    m[] <- sub("||", "|", m, fixed = TRUE)
    m["raw_x1"] <- "x1 + (1 + x1 | id)"
  }
  m[] <- paste("age + female + ses + z1 +", m)
  ar <- m[names(m) != "w_x1"]
  c(m, setNames(paste(ar, "+", ar_term), paste0("AR1_", names(ar))))
}

ar_term <- "ar(time = time, gr = id, cov = TRUE)"

has_ar <- function(terms) grepl("ar(", terms, fixed = TRUE)

# Missing waves: AR models keep the rows and sample the missing outcomes, because brms takes
# the lags from the order of the rows; the other models are fitted to the observed rows.
fit_model <- function(terms, data, cond, seed, refit = FALSE) {
  ar <- has_ar(terms)
  if (!ar) data <- data[!is.na(data$y), ]
  prior <- c(
    set_prior("normal(0, 5)", class = "Intercept"),
    set_prior(if (cond$study == 3) "normal(0, 2)" else "normal(0, 1)", class = "b"),
    set_prior(cond$sd_prior, class = "sd"),
    set_prior("exponential(1)", class = "sigma"),
    if (ar) set_prior("normal(0, 0.5)", class = "ar"),
    if (cond$cor_re > 0 && grepl("(1 + ", terms, fixed = TRUE)) set_prior("lkj(2)", class = "cor")
  )
  fit <- brm(
    as.formula(paste(if (anyNA(data$y)) "y | mi() ~" else "y ~", terms)),
    data = data, prior = prior, backend = "cmdstanr", seed = seed,
    chains = 4, cores = getOption("mc.cores", 4), refresh = 0, silent = 2,
    iter = if (ar || refit) 4000 else 3000,
    control = list(adapt_delta = if (ar || refit) 0.99 else 0.98, max_treedepth = 12)
  )
  stopifnot(nchains(fit) == 4)
  fit
}
