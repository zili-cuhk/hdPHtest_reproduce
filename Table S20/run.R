## Table S20 of the paper: acute myeloid leukaemia, covariates identified by at least one procedure
## Recomputes the numbers of the table from the public data in data/ (see README.md).
##   Rscript run.R          (about 1 minute)
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "applications.R"))

save_csv(analyse_cohort("aml"), "t1_data_aml.csv")
save_csv(full_wald_cohorts("aml"), "t1_data_fullwald.csv")
compare_csv("t1_data_aml.csv", by = "covariate"); compare_csv("t1_data_fullwald.csv", by = c("cohort", "covariate"))
finish()
