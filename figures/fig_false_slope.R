# Studies 1 and 2: how often a random slope for z1, which has no effect, is favored
# (200 people, phi = 0.6, large person-level effect)
source("figures/theme.R")

d <- subset(read.csv("data/contrasts.csv"), contrast %in% c("z1_slope_no_ar", "z1_slope") &
              criterion %in% c("LOO", "LOGO") & cell %in% c(6, 12, 22, 23))
g <- aggregate(list(y = 100 * (d$diff > 2 * d$se)), d[c("T", "contrast", "criterion")], mean)
g$panel <- factor(g$contrast, c("z1_slope_no_ar", "z1_slope"), c("Autocorrelation ignored", "Autocorrelation modeled"))

p <- ggplot(g, aes(T, y, color = criterion)) +
  geom_line(linewidth = 0.4, position = position_dodge(1.3)) +
  geom_point(aes(fill = criterion, shape = criterion), size = 1.4, stroke = 0.25, position = position_dodge(1.3)) +
  facet_wrap(~panel) +
  criterion_scales +
  scale_x_continuous(breaks = c(4, 8, 12, 20)) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(x = "Number of waves", y = "False slope favored by\nmore than 2 SE (%)") +
  theme_figure() +
  theme(legend.key.width = unit(24, "pt"), legend.position.inside = c(0.985, 0.95), legend.justification = c(1, 1))
save_figure(p, "fig_false_slope", 6.5, 2.6)
