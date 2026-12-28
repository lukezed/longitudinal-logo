# Studies 1 and 2: how often the person-level effect is favored, by its true size (phi = 0.6).
# Bars: 95% credible intervals of the percentages (50 data sets, uniform prior)
source("figures/theme.R")

d <- subset(read.csv("data/contrasts.csv"), contrast == "person_effect" & criterion %in% c("LOO", "LOGO") &
              cell %in% c(10:12, 35, 36, 19, 33, 34, 23))
rows <- c("Favored by more\nthan 2 SE (%)", "Favored by more\nthan 1 SE (%)")
favored <- function(k, row) {
  aggregate(list(count = d$diff > k * d$se), d[c("N", "T", "effect", "criterion")], sum) |> transform(row = row)
}
g <- rbind(favored(2, rows[1]), favored(1, rows[2]))
g$row <- factor(g$row, rows)
g$low <- 100 * qbeta(0.025, g$count + 1, 51 - g$count)
g$high <- 100 * qbeta(0.975, g$count + 1, 51 - g$count)
g$panel <- factor(sprintf("%d people, %d waves", g$N, g$T),
                  c("200 people, 8 waves", "400 people, 8 waves", "200 people, 20 waves"))

dodge <- position_dodge(0.15)
p <- ggplot(g, aes(effect, 2 * count, color = criterion)) +
  geom_line(linewidth = 0.4, alpha = 0.45, position = dodge) +
  geom_errorbar(aes(ymin = low, ymax = high), width = 0.09, linewidth = 0.35, position = dodge, show.legend = FALSE) +
  geom_point(aes(fill = criterion, shape = criterion), size = 1.4, stroke = 0.25, position = dodge) +
  facet_grid(row ~ panel, switch = "y") +
  criterion_scales +
  scale_x_continuous(breaks = c(0, 0.4, 0.8), labels = c("None", "Moderate", "Large"), expand = expansion(0.16)) +
  labs(x = "True person-level effect", y = NULL) +
  theme_figure() +
  theme(strip.placement = "outside", legend.key.width = unit(24, "pt"),
        legend.position.inside = c(0.005, 0.99), legend.justification = c(0, 1))
save_figure(p, "fig_detection", 6.5, 4.1)
