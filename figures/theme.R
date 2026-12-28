# Shared style of all figures. Run the scripts from the root of the repository.

library(ggplot2)

plot_font <- if (Sys.info()[["sysname"]] == "Darwin") "Menlo" else "mono"
criterion_color <- c(LOGO = "#3F7F9F", LOO = "#CC2936", LFO = "#D98A1A")
criterion_scales <- list(
  scale_color_manual(values = criterion_color),
  scale_fill_manual(values = criterion_color),
  scale_shape_manual(values = c(LOGO = 21, LOO = 23, LFO = 22))
)

theme_figure <- function() {
  bayesplot::theme_default(base_size = 10, base_family = plot_font) + theme(
    text = element_text(family = plot_font, color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    panel.border = element_rect(color = "grey55", fill = NA, linewidth = 0.35),
    panel.grid = element_blank(),
    panel.spacing = unit(9, "pt"),
    axis.line = element_blank(),
    axis.ticks = element_line(color = "grey55", linewidth = 0.3),
    axis.text = element_text(size = 8.3, color = "black"),
    axis.title = element_text(size = 8.3, color = "black"),
    axis.title.x = element_text(size = 8.3, margin = margin(t = 5)),
    strip.background = element_rect(fill = "#F0F0F0", color = "grey55", linewidth = 0.35),
    strip.text = element_text(family = plot_font, size = 8.3, color = "grey15", lineheight = 0.85,
                              margin = margin(3.5, 4, 3.5, 4)),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 8.3, color = "black"),
    legend.margin = margin(2, 4, 2, 4),
    legend.key.height = unit(12, "pt"),
    legend.position = "inside",
    plot.margin = margin(5, 6, 5, 5)
  )
}

save_figure <- function(plot, name, width, height) {
  ggsave(file.path("figures", paste0(name, ".pdf")), plot, width = width, height = height,
         device = grDevices::cairo_pdf)
}
