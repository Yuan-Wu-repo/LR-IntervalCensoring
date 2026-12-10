setwd("~/LR_IC")

sizes <- c(50, 100, 200, 500)

table.files <- paste0("Table1_n", sizes, ".csv")
censor.files <- paste0("Censoring_n", sizes, ".csv")

Table1.all <- do.call(rbind, lapply(table.files, read.csv))
Censoring.all <- do.call(rbind, lapply(censor.files, read.csv))

write.csv(Table1.all, "Table1_all_sizes.csv", row.names = FALSE)
write.csv(Censoring.all, "Censoring_all_sizes.csv", row.names = FALSE)

cat("\nCombined files saved:\n")
cat("  Table1_all_sizes.csv\n")
cat("  Censoring_all_sizes.csv\n")
