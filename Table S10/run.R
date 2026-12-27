## Table S10 of the paper: check of Step 4b on 500 new data sets of each setting with p = 200
## Recomputes the numbers of the table from simulated data; see code/R/common.R for the arguments.
##   Rscript run.R cores=4            all data sets (about 20 minutes)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "simulations.R"))

x <- simulate(new_set, rep(500, 28), cfg_label(DES[1:28, ]))
save_replicates(x)
save_csv(means(x, DES[1:28, c("cfg", "scen", "n", "p", "cens")]), "t1_id_new.csv")
compare_replicates(x)
if (is.infinite(SETS)) compare_csv("t1_id_new.csv", by = "cfg")
finish()
