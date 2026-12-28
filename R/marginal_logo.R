# Leave-one-group-out cross-validation (LOGO) for Gaussian multilevel brms models.
#
# The random effects are integrated out exactly: for person i with observed waves t,
#   y_i | theta ~ N(X_i b, Z_i D Z_i' + Sigma_i),
# where Sigma_i is sigma^2 I or, with ar(cov = TRUE), the stationary AR(1) covariance
#   sigma^2 / (1 - ar^2) * ar^|t - u|.
#
# marginal_logo(fit)                      PSIS-LOGO from a single fit
# marginal_logo(fit, exact_refit = TRUE)  refits without each person whose Pareto k > 0.7
# marginal_log_lik(fit, newdata)          draws x persons matrix of log p(y_i | theta)
#
# The result of marginal_logo() is a loo object and works with loo::loo_compare().

suppressPackageStartupMessages(library(brms))

marginal_logo <- function(fit, exact_refit = FALSE, k_threshold = 0.7, ...) {
  ll <- marginal_log_lik(fit)
  chain <- rep(seq_len(nchains(fit)), each = nrow(ll) / nchains(fit))
  scaled <- exp(sweep(ll, 2, apply(ll, 2, max)))      # avoids underflow for long panels
  out <- suppressWarnings(loo::loo(ll, r_eff = loo::relative_eff(scaled, chain_id = chain)))
  # loo_compare() warns if two models were not fitted to the same persons and outcomes.
  spec <- check_model(fit)
  y <- na.omit(data.frame(person = as.vector(fit$data[[spec$person]]), y = fit$data[[spec$response]]))
  attr(out, "yhash") <- as.list(y[order(y$person, y$y), ])
  high <- which(out$diagnostics$pareto_k > k_threshold)

  if (!exact_refit) {
    if (length(high)) {
      warning(length(high), " person(s) with Pareto k > ", k_threshold,
              "; use exact_refit = TRUE.", call. = FALSE)
    }
    return(out)
  }

  # Arguments in `...` go to update(), e.g. iter, control or seed.
  args <- modifyList(list(recompile = FALSE, refresh = 0, silent = 2), list(...))
  person <- as.character(fit$data[[spec$person]])
  for (i in high) {
    held_out <- person == colnames(ll)[i]
    args_i <- args
    if (!is.null(args$seed)) args_i$seed <- args$seed + i
    refit <- do.call(update, c(list(fit, newdata = fit$data[!held_out, ]), args_i))
    elpd <- log_mean_exp(marginal_log_lik(refit, newdata = fit$data[held_out, ]))
    out$pointwise[i, "elpd_loo"] <- elpd
    out$pointwise[i, "p_loo"] <- log_mean_exp(ll[, i]) - elpd
    out$pointwise[i, "looic"] <- -2 * elpd
    out$pointwise[i, "mcse_elpd_loo"] <- NA
    out$diagnostics$pareto_k[i] <- 0
  }
  for (v in rownames(out$estimates)) {
    x <- out$pointwise[, v]
    out$estimates[v, ] <- c(sum(x), sqrt(length(x) * var(x)))
  }
  out$refitted <- colnames(ll)[high]
  out
}

marginal_log_lik <- function(fit, newdata = NULL, draw_ids = NULL) {
  spec <- check_model(fit)
  d <- as.data.frame(if (is.null(newdata)) fit$data else newdata)
  # Sorted, so that loo_compare() pairs the same persons whatever the order of the rows.
  persons <- sort(unique(as.vector(d[[spec$person]])[!is.na(d[[spec$response]])]))
  if (spec$ar) d <- sort_waves(d, spec)
  # brms counts the lags of ar() in rows, including rows with a missing outcome.
  person <- match(d[[spec$person]], persons)
  position <- ave(seq_len(nrow(d)), person, FUN = seq_along)
  observed <- !is.na(d[[spec$response]])
  d <- d[observed, ]
  person <- person[observed]
  position <- position[observed]

  s <- standata(fit, newdata = d, allow_new_levels = TRUE)
  stopifnot(all.equal(as.vector(s$Y), d[[spec$response]]))
  Z <- do.call(cbind, s[paste0("Z_", fit$ranef$id, "_", fit$ranef$cn)])

  if (is.null(draw_ids)) draw_ids <- seq_len(ndraws(fit))
  par <- function(v) as.matrix(fit, variable = v, draw = draw_ids)[, 1]
  b <- fixef(fit, summary = FALSE)[draw_ids, colnames(s$X), drop = FALSE]
  re <- VarCorr(fit, summary = FALSE)[[spec$person]]
  sd <- re$sd[draw_ids, fit$ranef$coef, drop = FALSE]
  cor <- if (is.null(re$cor)) NULL else re$cor[draw_ids, fit$ranef$coef, fit$ranef$coef, drop = FALSE]
  sigma <- par("sigma")
  ar <- if (spec$ar) par("ar[1]") else numeric(length(draw_ids))

  ll <- matrix(NA_real_, length(draw_ids), length(persons),
               dimnames = list(NULL, as.character(persons)))
  # Persons observed at the same waves share Sigma_i and are computed together.
  pattern <- tapply(position, person, paste, collapse = " ")
  for (p in unique(pattern)) {
    who <- which(pattern == p)
    rows <- which(person %in% who)
    rows <- rows[order(person[rows], position[rows])]
    ll[, who] <- log_density(as.vector(s$Y)[rows], s$X[rows, , drop = FALSE], Z[rows, , drop = FALSE],
                             position[rows][seq_len(length(rows) / length(who))],
                             b, sd, cor, sigma, ar)
  }
  ll
}

# log p(y_i | theta) for persons observed at the same waves; rows are sorted by person and wave.
# The T x T determinant and quadratic form are reduced to q x q ones, q = number of random effects.
log_density <- function(y, X, Z, waves, b, sd, cor, sigma, ar) {
  n_waves <- length(waves)
  n <- length(y) / n_waves
  q <- ncol(Z)
  lag <- abs(outer(waves, waves, "-"))
  by_person <- function(v) matrix(v, n_waves, n)
  Z <- lapply(seq_len(q), function(j) by_person(Z[, j]))
  out <- matrix(NA_real_, nrow(b), n)
  for (s in seq_len(nrow(b))) {
    L <- t(chol(sigma[s]^2 / (1 - ar[s]^2) * ar[s]^lag))
    e <- forwardsolve(L, by_person(y - X %*% b[s, ]))
    D <- diag(sd[s, ], q)                                # Cholesky factor of the covariance D
    if (!is.null(cor)) D <- D %*% t(chol(cor[s, , ]))
    W <- lapply(Z, function(z) forwardsolve(L, z))
    U <- lapply(seq_len(q), function(j) Reduce(`+`, Map(`*`, W[j:q], D[j:q, j])))

    # Cholesky decomposition of I + U'U and forward substitution, for all persons at once
    C <- matrix(list(), q, q)
    log_det <- 2 * sum(log(diag(L)))
    quad <- colSums(e^2)
    v <- list()
    for (j in seq_len(q)) {
      for (k in seq_len(j)) {
        a <- colSums(U[[j]] * U[[k]]) + (j == k)
        for (m in seq_len(k - 1)) a <- a - C[[j, m]] * C[[k, m]]
        C[[j, k]] <- if (j == k) sqrt(a) else a / C[[k, k]]
      }
      a <- colSums(U[[j]] * e)
      for (m in seq_len(j - 1)) a <- a - C[[j, m]] * v[[m]]
      v[[j]] <- a / C[[j, j]]
      log_det <- log_det + 2 * log(C[[j, j]])
      quad <- quad - v[[j]]^2
    }
    out[s, ] <- -0.5 * (n_waves * log(2 * pi) + log_det + quad)
  }
  out
}

# Stops for every model whose marginal density the functions above do not cover.
check_model <- function(fit) {
  refuse <- function(bad, what) {
    if (isTRUE(bad)) stop("marginal_logo() does not support ", what, ".", call. = FALSE)
  }
  f <- brmsterms(fit$formula)
  refuse(inherits(f, "mvbrmsterms"), "multivariate models")
  refuse(family(fit)$family != "gaussian" || family(fit)$link != "identity",
         "families other than gaussian(identity)")
  mu <- f$dpars$mu
  refuse(length(fit$formula$pforms) > 0 || is.null(mu), "non-linear models or predictors of sigma")
  refuse(!is.name(f$respform[[2]]), "transformed responses; transform the data instead")
  refuse(length(setdiff(names(f$adforms), "mi")) > 0 ||
           !is.null(f$adforms$mi) && deparse1(f$adforms$mi) != "~resp_mi()",
         "response terms other than mi()")
  for (term in c("sm", "gp", "sp", "cs", "offset")) {
    refuse(!is.null(mu[[term]]), "smooths, Gaussian processes, special terms or offsets")
  }
  refuse(identical(attr(fit$prior, "sample_prior"), "only"), "fits with sample_prior = \"only\"")
  refuse(is.null(fit$ranef) || nrow(fit$ranef) == 0, "models without random effects")
  refuse(length(unique(fit$ranef$group)) != 1 || any(fit$ranef$gtype == "mm"),
         "more than one grouping factor")
  refuse(!is.null(fit$ranef$cov) && any(nzchar(fit$ranef$cov)), "covariances between persons")
  for (g in mu$re$gcall) {
    refuse(any(nzchar(g$cov)) || any(nzchar(g$by)) || g$dist != "gaussian", "gr() options")
  }

  spec <- list(response = as.character(f$respform[[2]]), person = unique(fit$ranef$group),
               ar = !is.null(mu$ac))
  if (spec$ar) {
    ac <- as.list(attr(terms(mu$ac), "variables"))[-1]
    a <- eval(ac[[1]])
    refuse(length(ac) > 1 || !identical(as.character(ac[[1]][[1]]), "ar") || a$p != 1 || !a$cov,
           "autocorrelation other than ar(p = 1, cov = TRUE)")
    refuse(a$gr != spec$person, "ar() with a grouping factor other than that of the random effects")
    refuse(a$time == "NA", "ar() without a time variable")
    spec$time <- a$time
  }
  spec
}

sort_waves <- function(d, spec) {
  d <- d[order(d[[spec$person]], d[[spec$time]]), ]
  steps <- tapply(as.numeric(d[[spec$time]]), as.character(d[[spec$person]]), diff)
  if (length(unique(round(unlist(steps), 8))) > 1) {
    warning("The waves are not equally spaced. ar() treats successive rows of a person as adjacent waves; ",
            "add a row with a missing outcome for each missing wave and fit y | mi().", call. = FALSE)
  }
  d
}

log_mean_exp <- function(x) max(x) + log(mean(exp(x - max(x))))
