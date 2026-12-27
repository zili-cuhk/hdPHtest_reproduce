## Table 2 of the paper: identification, p = 200, lighter censoring, scenarios S0, S1, S5 and S6
## Recomputes the numbers of the table from simulated data; see code/R/common.R for the arguments.
##   Rscript run.R cores=4            all data sets (about 2 hours)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "simulations.R"))

cfgs <- c(1, 2, 6, 7, 8, 9, 13, 14)
methods <- c("ID", "DS", "Marg", "PL_cv", "FullGT")
x <- simulate(function(k, r) main_set(DES[cfgs[k], ], r, methods), DES$R[cfgs], cfg_label(DES[cfgs, ]))

## DL-Wald (first 200 data sets) takes 6 to 60 minutes per data set and is therefore not recomputed here; its selections are taken from the stored results.
## The table "DL-Wald and the decorrelated procedures" of the supplement (folder Table S7) contains the program for them.
s <- read.csv(file.path(OLD, "replicates.csv.gz")); i <- match(paste(x$setting, x$rep), paste(s$setting, s$rep)); v <- grep("^DLWm_BH_", names(s), value = TRUE); x[v] <- s[i, v]

save_replicates(x)
save_csv(main_summary(x, cfgs), "t1_summary.csv")
compare_replicates(x)
if (is.infinite(SETS)) compare_csv("t1_summary.csv", by = "cfg", ignore = "cens_rate")
finish()
