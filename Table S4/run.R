## Table S4 of the paper: identification with p = 1000
## Recomputes the numbers of the table from simulated data; see code/R/common.R for the arguments.
##   Rscript run.R cores=4            all data sets (about 35 hours, most of it for the cross-validated lasso of PostLasso-GT)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "simulations.R"))

cfgs <- 29:36
methods <- c("ID", "DS", "Marg", "PL_cv")
x <- simulate(function(k, r) main_set(DES[cfgs[k], ], r, methods), DES$R[cfgs], cfg_label(DES[cfgs, ]))
save_replicates(x)
save_csv(main_summary(x, cfgs), "t1_summary.csv")
compare_replicates(x)
if (is.infinite(SETS)) compare_csv("t1_summary.csv", by = "cfg", ignore = "cens_rate")
finish()
