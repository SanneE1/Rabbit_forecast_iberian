library(tidyverse)
library(lme4)

# Actually compare results
# filesD <- list.files("results/calibration_2018/", pattern = "donana", full.names = T)
# filesIL <- list.files("results/calibration_2018/", pattern = "IL", full.names = T)

filesD <- list.files("results/calibration_2004/", pattern = "donana", full.names = T)
filesIL <- list.files("results/calibration_2004/", pattern = "IL", full.names = T)

# filesD <- list.files("results/calibration_CORINE/", pattern = "donana", full.names = T)
# filesIL <- list.files("results/calibration_CORINE/", pattern = "IL", full.names = T)

dfD <- lapply(filesD, function(x) read.csv(x, row.names = "X")) %>% bind_rows()
dfIL <- lapply(filesIL, function(x) read.csv(x, row.names = "X")) %>% bind_rows()

min_yearD = min(dfD$year)
min_yearIL = min(dfIL$year)

seD <- dfD %>%
  filter(complete.cases(.)) %>%
  group_by(year, month, KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>%
  summarise(sum_se = sum((obs_KAI_scale - sim_KAI_scale)^2)) %>%
  ungroup() %>% group_by( KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>% 
  summarise(se_D = sum(sum_se)) %>%
  arrange(se_D)

seIL <- dfIL %>%
  filter(complete.cases(.)) %>%
  group_by(year, month,  KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>%
  summarise(sum_se = sum((KAI_scale - sim_scale)^2)) %>%
  ungroup() %>% group_by( KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>% 
  summarise(se_IL = sum(sum_se)) %>%
  arrange(se_IL)

Dhits <- dfD %>%
  group_by(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma, transect, obs_KAI, year) %>%
  summarise(mean = mean(sim_KAI, na.rm = T),
            sd = sd(sim_KAI, na.rm = T),
            se = sd/sqrt(n()),
            L95 = mean - (1.96 * se),
            U95 = mean + (1.96 * se)) %>%
  mutate(hit = ifelse((obs_KAI > L95) & (obs_KAI < U95), 1, 0 )) %>%
  group_by(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>%
  summarise(hits = sum(hit, na.rm = T),
            shots = n())

ILhits <- dfIL %>%
  group_by(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma, Id, KAI_calc) %>%
  summarise(mean = mean(sim_KAI, na.rm = T),
            sd = sd(sim_KAI, na.rm = T),
            se = sd/sqrt(n()),
            L95 = mean - (1.96 * se),
            U95 = mean + (1.96 * se)) %>%
  mutate(hit = ifelse((KAI_calc > L95) & (KAI_calc < U95), 1, 0 )) %>%
  group_by(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>%
  summarise(hits = sum(hit, na.rm = T),
            shots = n())

Dcor <- dfD %>%
  group_by(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>%
  summarise(cor_pearson = cor(obs_KAI, sim_KAI, use = "complete.obs"),
            cor_spearman = cor(obs_KAI, sim_KAI, method = "spearman", use = "complete.obs"))

ILcor <- dfIL %>%
  group_by(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>%
  summarise(cor_pearson = cor(KAI_calc, sim_KAI, use = "complete.obs"),
            cor_spearman = cor(KAI_calc, sim_KAI, method = "spearman", use = "complete.obs"))


Dranked <- left_join(seD, Dcor) %>%
  left_join(., Dhits) %>%
  arrange(desc(cor_spearman))

ILranked <- left_join(seIL, ILcor) %>%
  left_join(., ILhits) %>%
  arrange(desc(cor_spearman))



# write selected calibration combinations
df <- rbind(Dranked[c(1:15), c(1:8)],
            ILranked[c(1:15), c(1:8)]) %>%
  mutate(output_dir = paste(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma, sep = "_"))

write.table(df, "results/calibration_param_values_2018.txt", sep = " ", row.names = F, col.names = F, quote = F)
# write.table(df, "results/calibration_param_values_2004.txt", sep = " ", row.names = F, col.names = F, quote = F)
# write.table(df, "results/calibration_param_values.txt", sep = " ", row.names = F, col.names = F, quote = F)

write.table(Dranked, "results/calibration_distances_donana_2018.txt", sep = " ", row.names = F, col.names = F, quote = F)
# write.table(Dranked, "results/calibration_distances_donana_2004.txt", sep = " ", row.names = F, col.names = T, quote = F)

write.table(ILranked, "results/calibration_distances_IL_2018.txt", sep = " ", row.names = F, col.names = F, quote = F)
# write.table(ILranked, "results/calibration_distances_IL_2004.txt", sep = " ", row.names = F, col.names = T, quote = F)


# create result table for manuscript:
s <- full_join(seD, seIL) %>%
  mutate(se_D = round(se_D, 3),
         se_IL = round(se_IL, 3))

write.table(head(s %>% arrange(wmse_D), n = 15), "clipboard", sep = "\t", row.names = F, col.names = F)
write.table(head(s %>% arrange(wmse_IL), n = 15), "clipboard", sep = "\t", row.names = F, col.names = F)





