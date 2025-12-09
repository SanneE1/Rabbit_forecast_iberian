library(tidyverse)
library(lme4)

# Actually compare results
filesD <- list.files("results/calibration/", pattern = "donana", full.names = T)
filesIL <- list.files("results/calibration/", pattern = "IL", full.names = T)

dfD <- lapply(filesD, function(x) read.csv(x, row.names = "X")) %>% bind_rows()

dfIL <- lapply(filesIL, function(x) {
  a <- str_split(x, pattern = "_")
  b <- read.csv(x, row.names = "X")
  b$KTrees = as.numeric(a[[1]][3])
  b$KShrubs = as.numeric(a[[1]][4])
  b$Kgrass = as.numeric(a[[1]][5])
  b$KCrops = as.numeric(a[[1]][6])
  b$KIrrCrops = as.numeric(a[[1]][7])
  
  b$DensOpt = as.numeric(a[[1]][8])
  b$lambda = as.numeric(a[[1]][9])
  b$sigma = as.numeric(gsub(".csv", replacement = "", x = a[[1]][10]))
  
  return(b)
}) %>% bind_rows()


min_yearD = min(dfD$year)
min_yearIL = min(dfIL$year)


mseD <- dfD %>%
  filter(complete.cases(.)) %>%
  group_by(year, month, KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>%
  summarise(sum_se = sum((obs_KAI_scale - sim_KAI_scale)^2)) %>%
  mutate(weight = 1 / (1 + exp(0.4 * ((year-min_yearD) - 15)))) %>%
  rowwise() %>%
  mutate(wse = sum_se * weight) %>%
  ungroup() %>% group_by( KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>% 
  summarise(wmse_D = sum(wse)/sum(weight)) %>%
  arrange(wmse_D)


mseIL <- dfIL %>%
  filter(complete.cases(.)) %>%
  group_by(year, month,  KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>%
  summarise(sum_se = sum((KAI_scale - sim_scale)^2)) %>%
  mutate(weight = 1 / (1 + exp(0.4 * ((year-min_yearIL) - 15)))) %>%
  rowwise() %>%
  mutate(wse = sum_se * weight) %>%
  ungroup() %>% group_by( KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>% 
  summarise(wmse_IL = sum(wse)/sum(weight)) %>%
  arrange(wmse_IL)


head(mseD)
head(mseIL)

# write selected calibration combinations
df <- rbind(mseD[c(1:15), c(1:8)],
            mseIL[c(1:15), c(1:8)]) %>%
  mutate(output_dir = paste(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma, sep = "_"))

write.table(df, "results/calibration_param_values.txt", sep = " ", row.names = F, col.names = F, quote = F)


# create result table for manuscript:
s <- full_join(mseD, mseIL) %>%
  mutate(wmse_D = round(wmse_D, 3),
         wmse_IL = round(wmse_IL, 3))

write.table(head(s %>% arrange(wmse_D), n = 15), "clipboard", sep = "\t", row.names = F, col.names = F)
write.table(head(s %>% arrange(wmse_IL), n = 15), "clipboard", sep = "\t", row.names = F, col.names = F)





