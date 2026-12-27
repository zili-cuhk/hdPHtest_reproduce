## Table S14 of the paper: covariate-dependent censoring and many violations
## Recomputes the numbers of the table from simulated data; see code/R/common.R for the arguments.
##   Rscript run.R cores=4            all data sets (about 30 minutes)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "simulations.R"))

x <- simulate(further_set, FURTHER$R, sprintf("%s, n = %d", ifelse(FURTHER$mode == "cens", FURTHER$scen, "24 non-PH covariates"), FURTHER$n))
save_replicates(x)
save_csv(means(x, FURTHER[c("mode", "scen", "n")]), "t1_further.csv")
compare_replicates(x)
if (is.infinite(SETS)) compare_csv("t1_further.csv", by = c("scen", "n"))
finish()
