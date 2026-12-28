# Compares marginal_log_lik() with the multivariate normal density computed person by person,
# checks the comparison of two models and that unsupported models are rejected, and compares the
# conditional density used for WAIC and LOO with the inverse of the covariance matrix.
# Takes about one minute.
#
#   Rscript tests/test_marginal_logo.R

source("R/marginal_logo.R")
set.seed(1)
n <- 30
d <- data.frame(id = rep(1:n, each = 5), time = 1:5, x = rnorm(5 * n), g = rep(0:1, each = 5))
d$y <- rnorm(n)[d$id] + rnorm(n, 0.3, 0.4)[d$id] * d$x + rnorm(5 * n)
d$y[sample(5 * n, 20)] <- NA   # missing waves

fit <- brm(y | mi() ~ x + (1 + x | id) + ar(time, id, cov = TRUE), data = d, backend = "cmdstanr",
           chains = 1, iter = 400, seed = 1, refresh = 0)
draws <- as.data.frame(fit)
expected <- sapply(1:n, function(i) {
  p <- d[d$id == i & !is.na(d$y), ]
  Z <- cbind(1, p$x)
  sapply(1:20, function(s) with(draws[s, ], {
    sds <- c(sd_id__Intercept, sd_id__x)
    D <- outer(sds, sds) * matrix(c(1, cor_id__Intercept__x, cor_id__Intercept__x, 1), 2)
    Sigma <- sigma^2 / (1 - `ar[1]`^2) * `ar[1]`^abs(outer(p$time, p$time, "-"))
    mvtnorm::dmvnorm(p$y, b_Intercept + b_x * p$x, Z %*% D %*% t(Z) + Sigma, log = TRUE)
  }))
})
stopifnot(all.equal(marginal_log_lik(fit, draw_ids = 1:20), expected, check.attributes = FALSE))

# WAIC and LOO: density of a wave given the person's other waves, with a missing wave and negative ar
source("simulation/predictive_density.R")
panel <- data.frame(id = c(1, 1, 1, 2, 2), time = c(1, 2, 4, 1, 2))
e <- c(0.5, -1, 0.3, 2, 0.1)
draw <- c(sigma = 0.8, "ar[1]" = -0.4)
residual_draws <- function(fit, d) t(e)
draws_of <- function(fit, variable) draw[[variable]]
has_ar_residuals <- function(fit) TRUE
expected <- unlist(lapply(split(1:5, panel$id), function(i) {
  P <- solve(0.8^2 / (1 - 0.4^2) * (-0.4)^abs(outer(panel$time[i], panel$time[i], "-")))
  dnorm(e[i], e[i] - (P %*% e[i]) / diag(P), 1 / sqrt(diag(P)), log = TRUE)
}))
stopifnot(all.equal(as.vector(conditional_log_lik(NULL, panel)), unname(expected)))

# The same random effects in one term or in two
d <- na.omit(d)
density <- function(formula) {
  marginal_log_lik(brm(formula, data = d, backend = "cmdstanr", chains = 1, iter = 400, seed = 1, refresh = 0))
}
stopifnot(all.equal(colMeans(density(y ~ x + (1 + x || id))), colMeans(density(y ~ x + (1 | id) + (0 + x | id))),
                    tolerance = 0.05))

# The order of the rows and of factor levels does not matter; different persons give a warning.
logo <- function(data) {
  suppressWarnings(marginal_logo(brm(y ~ x + (1 | id), data = data, backend = "cmdstanr", chains = 2,
                                     iter = 1000, seed = 1, refresh = 0)))
}
relabeled <- transform(d, id = factor(id, levels = n:1))[sample(nrow(d)), ]
a <- logo(transform(d, id = factor(id)))
b <- logo(relabeled)
stopifnot(identical(rownames(a$pointwise), rownames(b$pointwise)),
          loo::loo_compare(a, b)[2, "se_diff"] < 0.5,
          inherits(tryCatch(loo::loo_compare(a, logo(transform(d, id = factor(id + 1)))), warning = identity), "warning"))

rejected <- function(formula, ...) {
  empty <- brm(formula, data = d, empty = TRUE, ...)
  inherits(try(marginal_log_lik(empty), silent = TRUE), "try-error") &&
    grepl("does not support", geterrmessage())
}
stopifnot(
  rejected(y ~ x),
  rejected(y ~ x + (1 | id) + (1 | g)),
  rejected(y ~ x + (1 | mm(id, g))),
  rejected(y ~ x + (1 | gr(id, cov = A)), data2 = list(A = diag(n) |> `dimnames<-`(list(1:n, 1:n)))),
  rejected(y ~ x + (1 | id), cov_ranef = list(id = diag(n) |> `dimnames<-`(list(1:n, 1:n)))),
  rejected(y ~ s(x) + (1 | id)),
  rejected(y ~ 0 + x + (1 | id), prior = prior(normal(0, 1), class = "b"), sample_prior = "only"),
  rejected(y ~ x + offset(x) + (1 | id)),
  rejected(y ~ x + (1 | gr(id, by = g))),
  rejected(y ~ x + (1 | id) + ar(time, id)),
  rejected(y ~ x + (1 | id) + ma(time, id, cov = TRUE)),
  rejected(y | mi(0.1) ~ x + (1 | id)),
  rejected(log(y + 10) ~ x + (1 | id)),
  rejected(bf(y ~ x + (1 | id), sigma ~ x)),
  rejected(g ~ x + (1 | id), family = bernoulli()),
  rejected(y ~ x + (1 | id), family = student()),
  rejected(bf(y ~ a * x, a ~ 1 + (1 | id), nl = TRUE), prior = prior(normal(0, 1), nlpar = "a"))
)
cat("All tests passed.\n")
