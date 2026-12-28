# Study 2: evidence for a large person-level effect by number of waves (200 people)
source("figures/theme.R")

d <- subset(read.csv("data/contrasts.csv"), contrast == "person_effect" & effect == 0.8 &
              cell %in% c(3, 9, 24, 6, 12, 22, 23) & criterion %in% c("LOO", "LOGO"))
d$gain <- 100 * d$diff / d$N
d$true <- 100 * d$true_new / d$N
rows <- c("Gain in elpd\nper 100 people", "Favored by more\nthan 2 SE (%)", "Favored by more\nthan 1 SE (%)")

average <- function(y, row, series = d$criterion) {
  aggregate(list(y = y), list(T = d$T, phi = d$phi, series = series), mean) |> transform(row = row)
}
lines <- rbind(average(d$gain, rows[1]), average(d$true, rows[1], rep("True gain", nrow(d))),
               average(100 * (d$diff > 2 * d$se), rows[2]), average(100 * (d$diff > d$se), rows[3]))
band <- aggregate(list(y = d$gain), list(T = d$T, phi = d$phi, series = d$criterion), quantile, c(0.1, 0.9))
band <- data.frame(band[1:3], low = band$y[, 1], high = band$y[, 2], row = rows[1])
label <- function(x) {
  x$row <- factor(x$row, rows)
  x$phi <- factor(x$phi, c(0, 0.6), c("Independent residuals", "Autocorrelated residuals"))
  x$series <- factor(x$series, c("LOGO", "LOO", "True gain"))
  x
}

p <- ggplot(label(lines), aes(T, y, color = series, linetype = series, shape = series)) +
  geom_ribbon(data = label(band), aes(T, ymin = low, ymax = high, fill = series), inherit.aes = FALSE,
              alpha = 0.2, show.legend = FALSE) +
  geom_line(linewidth = 0.4) +
  geom_point(aes(size = series), na.rm = TRUE) +
  facet_grid(row ~ phi, scales = "free_y", switch = "y") +
  scale_fill_manual(values = criterion_color) +
  scale_color_manual(values = c(criterion_color, `True gain` = "black")) +
  scale_linetype_manual(values = c(LOGO = "solid", LOO = "solid", `True gain` = "42")) +
  scale_shape_manual(values = c(LOGO = 16, LOO = 18, `True gain` = NA)) +
  scale_size_manual(values = c(LOGO = 1.5, LOO = 2.1, `True gain` = 1.5)) +
  scale_x_continuous(breaks = c(4, 8, 12, 20), expand = expansion(mult = 0.09)) +
  expand_limits(y = 0) +
  labs(x = "Number of waves", y = NULL) +
  theme_figure() +
  theme(strip.placement = "outside", panel.spacing.x = unit(16, "pt"), panel.spacing.y = unit(12, "pt"),
        plot.margin = margin(4, 50, 4, 74), legend.position.inside = c(0.01, 0.005),
        legend.justification = c(0, 0), legend.key.width = unit(24, "pt"))
save_figure(p, "fig_person_effect", 6.5, 5.2)
