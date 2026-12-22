# Redraw the projected wind displays from their archived bin probabilities.
library(ggplot2)
library(scales)

projected <- read.csv('application/vues_projetees.csv')
stopifnot(nrow(projected) == 2 * 4 * 24^2,
          all(table(projected$model, projected$view) == 24^2),
          all(is.finite(projected$difference)))
view_levels <- c('cos(X), cos(response)', 'cos(X), sin(response)',
                 'sin(X), cos(response)', 'sin(X), sin(response)')
projected$view <- factor(projected$view, levels = view_levels,
                         labels = c('cos(X),\ncos(response)', 'cos(X),\nsin(response)',
                                    'sin(X),\ncos(response)', 'sin(X),\nsin(response)'))
projected$model <- factor(projected$model, levels = c('Original model', 'Persistence model'))
limit <- max(abs(projected$difference))

figure <- ggplot(projected, aes(x, y, fill = difference)) +
  geom_raster() +
  facet_grid(view ~ model, switch = 'y', axes = 'margins') +
  scale_fill_gradient2(
    low = '#13579A', mid = 'white', high = '#AE1827',
    midpoint = 0, limits = c(-limit, limit),
    transform = pseudo_log_trans(sigma = 0.0002),
    breaks = c(-0.1, -0.01, -0.001, 0, 0.001, 0.01, 0.1),
    labels = c('-0.1', '-0.01', '-0.001', '0', '0.001', '0.01', '0.1'),
    name = 'Probability difference',
    guide = guide_colourbar(barwidth = unit(4.1, 'in'), barheight = unit(0.16, 'in'))
  ) +
  coord_equal(xlim = c(-1, 1), ylim = c(-1, 1), expand = FALSE) +
  scale_x_continuous(breaks = c(-1, 0, 1)) +
  scale_y_continuous(breaks = c(-1, 0, 1)) +
  labs(x = 'Projected predictor', y = 'Projected response') +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = 'grey65', fill = NA, linewidth = 0.35),
        panel.spacing.x = unit(0.28, 'in'),
        panel.spacing.y = unit(0.19, 'in'),
        strip.placement = 'outside',
        strip.text = element_text(size = 11, colour = 'black'),
        strip.text.y.left = element_text(angle = 0, hjust = 1),
        axis.text = element_text(size = 11, colour = 'black'),
        axis.title = element_text(size = 12, colour = 'black'),
        axis.ticks = element_line(colour = 'grey35', linewidth = 0.3),
        legend.position = 'bottom',
        legend.direction = 'horizontal',
        legend.title.position = 'top',
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 10),
        plot.margin = margin(4, 6, 4, 6))

ggsave('application/vues_projetees.pdf', figure, width = 5.95, height = 7.8,
       units = 'in', device = cairo_pdf)
