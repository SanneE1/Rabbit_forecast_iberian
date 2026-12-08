# Sample ranges and get a distribution of values for the dispersal 


D <- c(0, 7)
l <- c(0.01,0.1)
s <- c(4,8)

lhs_samples <- lhs::maximinLHS(100, 3)

params <- data.frame(
  D = round(0 + lhs_samples[,1] * 7),
  l = round(0.01 + lhs_samples[,2] * (0.1 -0.01), 3),
  s = round(4 + lhs_samples[,3] * (8-4), 3)
)


write.table(params, file = "parameters_combinations_calibration_disp_only.txt",
            col.names = F, row.names = F, quote = F, eol = "\n")
