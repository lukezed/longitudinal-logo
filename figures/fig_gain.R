# Studies 1 and 2: estimated against true gain of three terms, one point per data set and criterion
source("figures/theme.R")

terms <- c(person_effect = "Person-level effect", x1_slope = "Random slope", ar_term = "Autoregressive term")
d <- subset(read.csv("data/contrasts.csv"), contrast %in% names(terms) & criterion %in% c("LOO", "LOGO"))
d$estimated <- 100 * d$diff / d$N
d$true <- 100 * d$true_new / d$N
d$term <- factor(terms[d$contrast], terms)
set.seed(1)
d <- d[sample(nrow(d)), ]   # mixed order, so that neither criterion hides the other

p <- ggplot(d, aes(true, estimated, color = criterion, fill = criterion, shape = criterion)) +
  geom_abline(color = "grey35", linetype = "42", linewidth = 0.35) +
  geom_point(shape = 16, size = 0.9, alpha = 0.35, stroke = 0) +
  geom_blank(aes(estimated, true)) +   # same range on both axes
  facet_wrap(~term, scales = "free") +
  criterion_scales +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 1.8))) +
  labs(x = "True gain per 100 people", y = "Estimated gain per 100 people") +
  theme_figure() +
  theme(aspect.ratio = 1, legend.position.inside = c(0.005, 0.99), legend.justification = c(0, 1))
save_figure(p, "fig_gain", 6.5, 2.5)
