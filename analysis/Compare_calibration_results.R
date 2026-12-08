library(dplyr)
library(stringr)
library(ggplot2)

# Actually compare results
filesD <- list.files("results/calibration/", pattern = "donana", full.names = T)
filesIL <- list.files("results/calibration/", pattern = "IL", full.names = T)


dfD <- lapply(filesD, function(x) read.csv(x, row.names = "X")) %>% bind_rows() 
dfIL <- lapply(filesIL, function(x) read.csv(x, row.names = "X")) %>% bind_rows() 

min_yearD = min(dfD$year)
min_yearIL = min(dfIL$year)

seD <- dfD %>%
  filter(complete.cases(.)) %>%
  group_by(year, month, DensOpt, lambda, sigma) %>%
  summarise(sum_se = sum((obs_KAI_scale - sim_KAI_scale)^2)) %>%
  ungroup() %>% group_by(DensOpt, lambda, sigma) %>% 
  summarise(se_D = sum(sum_se)) %>%
  arrange(se_D)

seIL <- dfIL %>%
  filter(complete.cases(.)) %>%
  group_by(year, month, DensOpt, lambda, sigma) %>%
  summarise(sum_se = sum((KAI_scale - sim_scale)^2)) %>%
  ungroup() %>% group_by(DensOpt, lambda, sigma) %>% 
  summarise(se_IL = sum(sum_se)) %>%
  arrange(se_IL)

Dhits <- dfD %>%
  group_by(DensOpt, lambda, sigma, transect, obs_KAI, year) %>%
  summarise(mean = mean(sim_KAI, na.rm = T),
            sd = sd(sim_KAI, na.rm = T),
            se = sd/sqrt(n()),
            L95 = mean - (1.96 * se),
            U95 = mean + (1.96 * se)) %>%
  mutate(hit = ifelse((obs_KAI > L95) & (obs_KAI < U95), 1, 0 )) %>%
  group_by(DensOpt, lambda, sigma) %>%
  summarise(hits = sum(hit, na.rm = T),
            shots = n())

ILhits <- dfIL %>%
  group_by(DensOpt, lambda, sigma, Id, KAI_calc) %>%
  summarise(mean = mean(sim_KAI, na.rm = T),
            sd = sd(sim_KAI, na.rm = T),
            se = sd/sqrt(n()),
            L95 = mean - (1.96 * se),
            U95 = mean + (1.96 * se)) %>%
  mutate(hit = ifelse((KAI_calc > L95) & (KAI_calc < U95), 1, 0 )) %>%
  group_by(DensOpt, lambda, sigma) %>%
  summarise(hits = sum(hit, na.rm = T),
            shots = n())

Dcor <- dfD %>%
  group_by(DensOpt, lambda, sigma) %>%
  summarise(cor_pearson = cor(obs_KAI, sim_KAI, use = "complete.obs"),
            cor_spearman = cor(obs_KAI, sim_KAI, method = "spearman", use = "complete.obs"))

ILcor <- dfIL %>%
  group_by(DensOpt, lambda, sigma) %>%
  summarise(cor_pearson = cor(KAI_calc, sim_KAI, use = "complete.obs"),
            cor_spearman = cor(KAI_calc, sim_KAI, method = "spearman", use = "complete.obs"))


Dranked <- left_join(seD, Dcor) %>%
  left_join(., Dhits) %>%
  arrange(desc(cor_spearman))

ILranked <- left_join(seIL, ILcor) %>%
  left_join(., ILhits) %>%
  arrange(desc(cor_spearman))


# write selected calibration combinations
df <- rbind(Dranked[c(1:15), c(1:3)],
            ILranked[c(1:15), c(1:3)]) 

write.table(df, file.path("results" , "calibration_param_values.txt"), sep = " ", row.names = F, col.names = F, quote = F)

write.table(Dranked, file.path("results", "calibration_distances_Donana.txt"), sep = " ", row.names = F, col.names = F, quote = F)
write.table(ILranked, file.path("results", "calibration_distances_IL.txt"), sep = " ", row.names = F, col.names = F, quote = F)



calD <- lapply(list.files("results/calibration/", pattern = "donana", full.names = T, recursive = T), read.csv) %>%
  bind_rows() %>%
  dplyr::select(-X) %>%
  mutate(date = as.Date(paste("15", sprintf("%02d", month) , year, sep = "/"), format = "%d/%m/%Y")) 

calIL <- lapply(list.files("results/calibration/", pattern = "IL", full.names = T, recursive = T), read.csv) %>%
  bind_rows() %>%
  dplyr::select(-X) %>%
  mutate(date = as.Date(paste("15", sprintf("%02d", month) , year, sep = "/"), format = "%d/%m/%Y"),
         diff = (sim_KAI - KAI_calc) )

cal_combos <- read.table("results/calibration_param_values.txt")[,c(1:3)]
colnames(cal_combos) <- colnames(calD)[c(8:10)]
cal_combos <- cal_combos %>% mutate(across(c(lambda, sigma), ~ round(., 3)))
cal_combos$type <- "IL"  
cal_combos$type[1:15] <- "D"

calD <- left_join(calD%>% mutate(across(c(lambda, sigma), ~ round(., 3))), 
                  cal_combos)
calIL <- left_join(calIL%>% mutate(across(c(lambda, sigma), ~ round(., 3))), 
                   cal_combos)

calD$type[which(is.na(calD$type))] <- "Not"
calD$type <- factor(calD$type, levels = c("IL", "D", "Not"))

Dplot <- ggplot(calD %>% group_by(type, date, transect, obs_KAI) %>%
                  summarise(mean = mean(sim_KAI, na.rm = T),
                            lower = mean - (1.96*sd(sim_KAI, na.rm = T)),
                            upper = mean + (1.96*sd(sim_KAI, na.rm = T)))) +
  geom_ribbon(aes(x = date, ymin = lower, ymax = upper, 
                  fill = type), alpha = 0.5) +
  geom_line(aes(x = date, y = mean, group = type, colour = type))  +
  geom_line(aes(x = date, y = obs_KAI * 20, linetype = "Observed"), colour = "black") +
  facet_wrap(vars(transect), scales = "free") +
  scale_y_continuous(name = "Simulated KAI",
                     sec.axis = sec_axis( ~./20 , name = "Observed KAI")) +
  scale_colour_manual(name = "Parameters selected\nbased on",
                      limits = c("D", "IL", "Not"),
                      labels = c("Doñana", "IberLince", "Not selected"),
                      values = c("orange","purple","grey50")) +
  scale_fill_manual(name = "Parameters selected\nbased on",
                    limits = c("D", "IL", "Not"),
                    labels = c("Doñana", "IberLince", "Not selected"),
                    values = c("orange","purple","grey50")) +
  scale_linetype_manual(name = "",          # empty string removes the title
                        values = c("Observed" = 1),
                        labels = c("Observed" = "Observed data")) +
  guides(linetype = guide_legend(
    override.aes = list(colour = "black")
  )) + xlab("Year") + ggtitle("Simulated vs observed KAI from the Doñana transects")

ggsave("results/calibration_D_comparison_plot.png", Dplot,
       dpi = 300, width = 7, height = 4)



df <- calIL %>% group_by(Id, year, KAI_calc, type) %>%
  summarise(mean = mean(sim_KAI, na.rm = T),
            lower = mean - (1.96*sd(sim_KAI, na.rm = T)),
            upper = mean + (1.96*sd(sim_KAI, na.rm = T)))
df$type[which(is.na(df$type))] <- "Not"
df$type <- factor(df$type, levels = c("IL", "D", "Not"))

ILplot <- ggplot(df) + 
  geom_linerange(aes(x = KAI_calc, ymin = upper, ymax = lower, group = type, colour = type), alpha = 0.3) +
  geom_point(aes(x = KAI_calc, y = mean, group = type, colour = type), alpha = 0.3) +
  geom_smooth(aes(x = KAI_calc, y = mean, group = type, colour = type, linetype = type),
              method = "lm") +
  scale_colour_manual(name = "Parameters selected\nbased on",
                      limits = c("D", "IL", "Not"),
                      labels = c("Doñana", "IberLince", "Not selected"),
                      values = c("orange","purple","grey50")) +
  scale_linetype_manual(limits = c("D", "IL", "Not"), 
                        values = c(2,1,1),
                        guide = "none") +
  coord_cartesian(ylim = c(0,200)) +
  xlab("Simulated KAI") + ylab("Observed KAI") +
  ggtitle("Simulated vs observed KAI from the IberLince project")

ggsave("results/calibration_IL_comparison_plot.png", ILplot,
       dpi = 300, width = 5.5, height = 4)

