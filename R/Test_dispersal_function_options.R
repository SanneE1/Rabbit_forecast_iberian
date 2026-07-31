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

# Distance probability
(expand.grid(dist = c(0:3), dens = 5, sigma = c(2,4,6)) %>%
  mutate(disp_1 = disp_prob(dist, dens,sigma = sigma)) %>%
  mutate(disp_1_s = disp_1 / sum(disp_1, na.rm = T)) %>%
  ggplot(.) +
  geom_line(aes(x = dist, y = disp_1_s, colour = as.factor(sigma))) +
  theme_minimal(base_size = 16) +
  ylab("probability of \nmoving to a cell") + xlab("Distance (in cells)") +
  scale_colour_discrete(name = "Sigma")) +
# Accounting for more cells with more distance
(expand.grid(x = c(-3:3), y = c(-3:3), sigma = c(2,4,6)) %>% 
  rowwise() %>%
  mutate(dist = max(c(abs(x), abs(y))),
         dens = 5) %>%
  mutate(disp_1 = disp_prob(dist, dens, sigma = sigma )) %>% 
  group_by(sigma) %>% 
  mutate(disp_1_s = disp_1 / sum(disp_1, na.rm = T)) %>%
  ggplot(., aes(x = dist, y = disp_1_s, group = as.factor(sigma), colour = as.factor(sigma))) +
  stat_summary(fun = sum, geom = "line") +
  theme_minimal(base_size = 16) +
  ylab("Probability of moving \nto a distance") + xlab("Distance (in cells)") + 
  scale_colour_discrete(name = "Sigma")) +
  plot_layout(guides = "collect")

# dispersal at same distance with different densities
expand.grid(dist = 1, dens = c(0:20), dens_opt = c(0, 5, 10)) %>%
  mutate(disp_1 = disp_prob(dist, dens, dens_opt = dens_opt)) %>%
  group_by(dens_opt) %>%
  mutate(disp_1_s = disp_1 / sum(disp_1, na.rm = T)) %>%
  ggplot(.) +
  geom_line(aes(x = dens, y = disp_1_s, colour = as.factor(dens_opt))) +
  theme_minimal(base_size = 16) +
  ylab("probability of \nmoving to cell") + xlab("Rabbit density in cell") +
  scale_colour_discrete(name = "Dens_opt")

# dispersal at same distance with different densities
expand.grid(dist = 1, dens = c(0:20), lambda = c(0.01, 0.05, 0.1, 0.4)) %>%
  mutate(disp_1 = disp_prob(dist, dens, lambda = lambda)) %>%
  group_by(lambda) %>%
  mutate(disp_1_s = disp_1 / sum(disp_1, na.rm = T)) %>%
  ggplot(.) +
  geom_line(aes(x = dens, y = disp_1_s, colour = as.factor(lambda))) +
  theme_minimal(base_size = 16) +
  ylab("probability of \nmoving to cell") + xlab("Rabbit abundance in cell") +
  scale_colour_discrete(name = "Lambda")



  