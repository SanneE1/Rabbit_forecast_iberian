# Function to test basic dispersal function and get some rough estimates for parameters that makes sense based on some literature
# planning on doing more extensive parameter selection with the full rabbit model in pascal


library(dplyr)
library(ggplot2)
library(patchwork)

#--------------------------------------
# Starting values for parameters 
#--------------------------------------
# 
# dens_opt = 3
# lambda = 0.1
# sigma = 2.5

disp_prob <- function(dist, dens, dens_opt = 5, lambda = 0.01, sigma = 1) {
  
  exp(-lambda * (dens - dens_opt)^2) / ((1 + dist)^sigma)
  
}

#--------------------------------------
# Calibration ranges (see analysis/calibration_setup.R)
#--------------------------------------
# dens_opt (D): 0 - 15
# lambda   (l): 0.01 - 0.4
# sigma    (s): 4 - 8
#
# Each plot varies one parameter across its calibration range and keeps the
# others at a shared reference value. The reference value is always one of the
# plotted lines, so the reference curve is the same set of parameters in every plot.

ref_dens_opt <- 8
ref_lambda   <- 0.2
ref_sigma    <- 6

sigma_vals    <- c(4, ref_sigma, 8)
dens_opt_vals <- c(0, ref_dens_opt, 15)
lambda_vals   <- c(0.01, 0.1, ref_lambda, 0.4)

# Colour scale: the reference value is always black, so the shared line has
# the same colour in every plot; the other values get distinct colours.
ref_colour   <- "black"
other_colors <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7")

scale_colour_ref <- function(vals, ref, name) {
  others <- vals[vals != ref]
  cols <- c(setNames(ref_colour, ref),
            setNames(other_colors[seq_along(others)], others))
  scale_colour_manual(name = name, values = cols, breaks = as.character(vals))
}

plot_theme <- theme_minimal(base_size = 11)

# Distance probability (density at the optimum, so only sigma matters)
sigma_cell <- expand.grid(dist = c(0:3), dens = ref_dens_opt, sigma = sigma_vals) %>%
  mutate(disp_1 = disp_prob(dist, dens, dens_opt = ref_dens_opt,
                            lambda = ref_lambda, sigma = sigma)) %>%
  group_by(sigma) %>%
  mutate(disp_1_s = disp_1 / sum(disp_1, na.rm = T)) %>%
  ggplot(.) +
  geom_line(aes(x = dist, y = disp_1_s, colour = as.factor(sigma))) +
  plot_theme +
  ylab("Probability of\nmoving to a cell") + xlab("Distance (in cells)") +
  scale_colour_ref(sigma_vals, ref_sigma, expression(sigma))

# Accounting for more cells with more distance
sigma_dist <- expand.grid(x = c(-3:3), y = c(-3:3), sigma = sigma_vals) %>% 
  rowwise() %>%
  mutate(dist = max(c(abs(x), abs(y))),
         dens = ref_dens_opt) %>%
  ungroup() %>%
  mutate(disp_1 = disp_prob(dist, dens, dens_opt = ref_dens_opt,
                            lambda = ref_lambda, sigma = sigma)) %>% 
  group_by(sigma) %>% 
  mutate(disp_1_s = disp_1 / sum(disp_1, na.rm = T)) %>%
  ggplot(., aes(x = dist, y = disp_1_s, group = as.factor(sigma), colour = as.factor(sigma))) +
  stat_summary(fun = sum, geom = "line") +
  plot_theme +
  ylab("Probability of moving\nto a distance") + xlab("Distance (in cells)") + 
  scale_colour_ref(sigma_vals, ref_sigma, expression(sigma))

distance_plot <- sigma_cell + sigma_dist + plot_layout(guides = "collect")
distance_plot

# dispersal at same distance with different densities: varying dens_opt
dens_opt_plot <- expand.grid(dist = 1, dens = c(0:25), dens_opt = dens_opt_vals) %>%
  mutate(disp_1 = disp_prob(dist, dens, dens_opt = dens_opt,
                            lambda = ref_lambda, sigma = ref_sigma)) %>%
  group_by(dens_opt) %>%
  mutate(disp_1_s = disp_1 / sum(disp_1, na.rm = T)) %>%
  ggplot(.) +
  geom_line(aes(x = dens, y = disp_1_s, colour = as.factor(dens_opt))) +
  plot_theme +
  ylab("Probability of\nmoving to cell") + xlab("Rabbit density in cell") +
  scale_colour_ref(dens_opt_vals, ref_dens_opt, "Dens_opt")

# dispersal at same distance with different densities: varying lambda
lambda_plot <- expand.grid(dist = 1, dens = c(0:25), lambda = lambda_vals) %>%
  mutate(disp_1 = disp_prob(dist, dens, dens_opt = ref_dens_opt,
                            lambda = lambda, sigma = ref_sigma)) %>%
  group_by(lambda) %>%
  mutate(disp_1_s = disp_1 / sum(disp_1, na.rm = T)) %>%
  ggplot(.) +
  geom_line(aes(x = dens, y = disp_1_s, colour = as.factor(lambda))) +
  plot_theme +
  ylab("Probability of\nmoving to cell") + xlab("Rabbit density in cell") +
  scale_colour_ref(lambda_vals, ref_lambda, expression(lambda))

density_plot <- dens_opt_plot + lambda_plot
density_plot

#--------------------------------------
# Save (17 cm = A4 width minus ~2 cm margins on each side)
#--------------------------------------
ggsave("results/dispersal_distance_sigma.png", distance_plot,
       width = 17, height = 7, units = "cm", dpi = 300, bg = "white")
ggsave("results/dispersal_density_densopt_lambda.png", density_plot,
       width = 17, height = 7, units = "cm", dpi = 300, bg = "white")
