# Number of additions to a random-intercept model with independent residuals. In Study 3 only the
# average curve counts (quadratic 1, spline 2), not the random slopes for time.
additions <- c(raw_ri = 0, b_ri = 1, w_x1 = 1, raw_x1 = 1, b_x1 = 2, b_x1z1 = 3)
additions <- c(additions, setNames(additions[-3] + 1, paste0("AR1_", names(additions)[-3])),
               b_lin = 1, w_log = 0, b_log = 1, w_quad = 1, b_quad = 2, w_spline = 2, b_spline = 3,
               b_true = 1, b_log_ar = 2, b_quad_ar = 3, b_spline_ar = 4, b_true_ar = 2)

# The simplest model within k standard errors of the model with the highest score.
# scores: units x models; ties in simplicity go to the higher score.
select_model <- function(scores, k) {
  total <- colSums(scores)
  best <- which.max(total)
  se <- sqrt(nrow(scores)) * apply(scores - scores[, best], 2, sd)
  close <- names(total)[total + k * se >= total[best]]
  simplest <- close[additions[close] == min(additions[close])]
  names(which.max(total[simplest]))
}
