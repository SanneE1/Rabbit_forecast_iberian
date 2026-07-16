# Sample ranges and get a distribution of values for the dispersal 


D <- c(0, 15)
l <- c(0.1,0.6)
s <- c(1,8)

lhs_samples <- lhs::maximinLHS(100, 3)

params <- data.frame(
  D = round(0 + lhs_samples[,1] * 15),
  l = round(0.1 + lhs_samples[,2] * (0.6-0.1), 3),
  s = round(1 + lhs_samples[,3] * (8-1), 3)
)


write.table(params, file = "parameters_combinations_calibration_disp_only.txt",
            col.names = F, row.names = F, quote = F, eol = "\n")
