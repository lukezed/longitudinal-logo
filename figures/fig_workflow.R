# From the research question to the criterion (schematic; the trajectories are drawn, not data)
source("figures/theme.R")

questions <- c("Do people who sleep less\nfeel more stressed?", "How well will these pupils\nread next year?",
               "How stressed was a person\non a day without a report?")
question <- function(x) factor(questions[x], questions)
labels <- data.frame(q = question(1:3), criterion = c("LOGO", "LFO", "LOO"), note = c("Recommended default", "", ""),
                     task = c("Predict new people", "Predict the next waves", "Predict a missed wave"))

# Five people over six waves, in units of the panel
y <- rbind(c(0, 3, -1, 4, 2, 4), c(1, -1, 3, 1, 4, 3), c(0, 3, -1, 2, 4, 1), c(-2, 2, 1, 4, 2, 4), c(1, -1, 3, 0, 4, 2)) +
  c(90, 79.5, 69, 58.5, 48)
x <- seq(14, 86, length.out = 6)
part <- function(panel, people, waves) {
  do.call(rbind, lapply(people, function(i) {
    data.frame(q = question(panel), criterion = labels$criterion[panel], x = x[waves], y = y[i, waves],
               line = paste(panel, i, waves[1]))
  }))
}
observed <- rbind(part(1, 1:4, 1:6), part(2, 1:5, 1:4), part(3, c(1, 3:5), 1:6), part(3, 2, 1:2), part(3, 2, 4:6))
predicted <- rbind(part(1, 5, 1:6), part(2, 1:5, 5:6), part(3, 2, 3))
connection <- rbind(part(1, 5, 1:6), part(2, 1:5, 4:6), part(3, 2, 2:4))

p <- ggplot(mapping = aes(x, y)) +
  geom_line(data = observed, aes(group = line), color = "grey70", linewidth = 0.5) +
  geom_point(data = observed, color = "grey70", size = 1.3) +
  geom_line(data = connection, aes(group = line, color = criterion), linewidth = 0.6, linetype = "22") +
  geom_point(data = predicted, aes(color = criterion), fill = "white", shape = 21, size = 2.1, stroke = 0.8) +
  annotate("segment", x = 14, xend = 86, y = 39, yend = 39, color = "grey45", linewidth = 0.35,
           arrow = arrow(length = unit(4, "pt"), type = "closed")) +
  annotate("text", x = 50, y = 35, label = "waves", family = plot_font, size = 2.8, color = "grey35") +
  geom_text(data = labels, aes(50, 26, label = task), family = plot_font, size = 2.95, color = "grey15") +
  geom_text(data = labels, aes(50, 15.5, label = criterion), family = plot_font, size = 3.6, fontface = "bold") +
  geom_text(data = labels, aes(50, 6.5, label = note), family = plot_font, size = 2.8, color = "grey35") +
  facet_wrap(~q) +
  scale_color_manual(values = criterion_color) +
  coord_cartesian(xlim = c(0, 100), ylim = c(1, 98), expand = FALSE) +
  theme_figure() +
  theme(axis.text = element_blank(), axis.title = element_blank(), axis.title.x = element_blank(),
        axis.ticks = element_blank(), legend.position = "none",
        strip.text = element_text(lineheight = 1.05, margin = margin(6, 2, 6, 2)))
save_figure(p, "fig_workflow", 6.5, 3.4)
