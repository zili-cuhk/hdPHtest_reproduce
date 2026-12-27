## Figure 2 of the paper: myelodysplastic syndromes
## Recomputes the numbers of the figure from the public data in data/ (see README.md).
##   Rscript run.R          (about 1 minute)
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "applications.R"))

save_csv(analyse_cohort("mds"), "t1_data_mds.csv")                       # panel (a)
save_csv(periods(), "t1_data_mds_period.csv")                             # panels (b) to (e)
compare_csv("t1_data_mds.csv", by = "covariate"); compare_csv("t1_data_mds_period.csv", by = c("covariate", "model", "period"))
finish()
