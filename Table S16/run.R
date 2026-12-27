## Table S16 of the paper: myelodysplastic syndromes, covariates identified by at least one procedure
## Recomputes the numbers of the table from the public data in data/ (see README.md).
##   Rscript run.R          (about 1 minute)
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "applications.R"))

save_csv(analyse_cohort("mds"), "t1_data_mds.csv")
save_csv(full_wald_cohorts("mds"), "t1_data_fullwald.csv")
compare_csv("t1_data_mds.csv", by = "covariate"); compare_csv("t1_data_fullwald.csv", by = c("cohort", "covariate"))
finish()
