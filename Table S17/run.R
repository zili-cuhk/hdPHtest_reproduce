## Table S17 of the paper: log hazard ratios by period of follow-up
## Recomputes the numbers of the table from the public data in data/ (see README.md).
##   Rscript run.R          (about 1 minute)
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "applications.R"))

save_csv(periods(), "t1_data_mds_period.csv")
compare_csv("t1_data_mds_period.csv", by = c("covariate", "model", "period"))
finish()
