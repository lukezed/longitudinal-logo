# What LOO, LFO and LOGO hold out (schematic)
source("figures/theme.R")

panels <- c(LOO = "LOO: one observation", LFO = "LFO: the next wave", LOGO = "LOGO: one person")
panel <- function(x) factor(panels[x], levels = panels)

grid <- expand.grid(wave = 1:5, person = 1:5, scheme = names(panels), stringsAsFactors = FALSE)
grid$state <- with(grid, ifelse(
  scheme == "LOO" & person == 3 & wave == 3 | scheme == "LFO" & wave == 4 | scheme == "LOGO" & person == 3,
  "held", ifelse(scheme == "LFO" & wave == 5, "unused", "fit")
))
grid$panel <- panel(grid$scheme)
arrows <- data.frame(panel = panel("LFO"), x = 0.8, xend = 3.38, person = 1:5, row.names = NULL)
frames <- data.frame(panel = panel(c("LOO", "LFO", "LOGO")), xmin = c(2.5, 3.5, 0.5), xmax = c(3.5, 4.5, 5.5),
                     ymin = c(2.5, 0.5, 2.5), ymax = c(3.5, 5.5, 3.5))

p <- ggplot(grid, aes(wave, person)) +
  geom_tile(aes(fill = state), width = 0.8, height = 0.8, color = "grey55", linewidth = 0.25) +
  geom_segment(data = arrows, aes(x = x, xend = xend, yend = person), color = "black", linewidth = 0.4,
               arrow = arrow(length = unit(3.6, "pt"), type = "closed")) +
  geom_rect(data = frames, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
            fill = NA, color = "black", linewidth = 0.3, linetype = "42") +
  geom_text(data = subset(grid, state == "held"), label = "?", color = "white", size = 3.1, family = plot_font) +
  facet_wrap(~panel, nrow = 1) +
  scale_fill_manual(values = c(fit = "white", held = "#CC2936", unused = "grey85"),
                    labels = c(fit = "Used for fitting", held = "Held out and predicted", unused = "Not used")) +
  scale_x_continuous(breaks = c(1, 5), labels = c("Earlier", "Later"), expand = expansion(add = 0.25)) +
  scale_y_reverse(breaks = NULL, expand = expansion(add = 0.25)) +
  coord_equal() +
  labs(x = "Wave", y = "Person") +
  theme_figure() +
  theme(axis.ticks = element_blank(), legend.position = "bottom", legend.key.size = unit(0.65, "lines"),
        legend.key.height = NULL, legend.key.spacing.x = unit(10, "pt"), legend.box.spacing = unit(2, "pt"))
save_figure(p, "fig_holdout_grid", 6.5, 2.85)
