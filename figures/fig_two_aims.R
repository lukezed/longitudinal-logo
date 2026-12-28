# Study 3: accuracy of the selected model against the best candidate, one point per data set (2-SE rule)
source("figures/theme.R")

criteria <- c("LOO", "LOGO", "LFO")
d <- subset(read.csv("data/picks.csv"), cell %in% 29:32 & set == "main" & rule == 2 & criterion %in% criteria)
d$criterion <- factor(d$criterion, criteria)
data_set <- paste(d$cell, d$rep)
# Points are moved slightly along the diagonal so that they overlap less; the loss stays exact.
set.seed(1)
shift <- setNames(runif(200, -1, 1), unique(data_set))[data_set]
minus <- function(x) sub("-", "\u2212", x)

panel <- function(best, loss, label, breaks, spread) {
  d$x <- best + spread * shift
  d$y <- d$x - loss
  d$label <- label
  range <- range(d$x, d$y)
  ggplot(d, aes(x, y, color = criterion)) +
    geom_abline(linetype = "42", color = "grey35", linewidth = 0.3) +
    geom_point(shape = 16, size = 1.1, alpha = 0.5, stroke = 0) +
    facet_grid(label ~ criterion, switch = "y") +
    criterion_scales +
    scale_x_continuous(limits = range, breaks = breaks, labels = minus) +
    scale_y_continuous(limits = range, breaks = breaks, labels = function(b) formatC(minus(b), width = 6)) +
    labs(x = NULL, y = NULL) +
    theme_figure() +
    theme(aspect.ratio = 1, legend.position = "none", strip.placement = "outside", plot.margin = margin(2, 4, 2, 2))
}
forecast <- panel(d$acc_future, d$loss_future, "Aim: forecast\nthe next wave", c(-150, -130, -110), 2)
new_people <- panel(d$acc_new, d$loss_new, "Aim: predict\nnew people", c(-1150, -1050, -950), 12) +
  labs(x = "Accuracy of the best candidate") +
  theme(strip.background.x = element_blank(), strip.text.x = element_blank())

p <- patchwork::wrap_plots(forecast, new_people, ncol = 1)
p <- cowplot::ggdraw(cowplot::plot_grid(NULL, p, rel_widths = c(0.035, 1))) +
  cowplot::draw_label("Accuracy of the selected model", x = 0.015, y = 0.53, angle = 90, size = 8.3, fontfamily = plot_font)
save_figure(p, "fig_two_aims", 6.5, 4.6)
