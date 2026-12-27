## Table S19 of the paper: sensitivity analyses of the two cohorts
## Recomputes the numbers of the table from the public data in data/ (see README.md).
##   Rscript run.R          (about 1 minute)
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "applications.R"))

save_csv(rbind(sensitivity("mds"), sensitivity("aml")), "t1_data_sens.csv")
compare_csv("t1_data_sens.csv", by = c("cohort", "analysis"))
finish()
