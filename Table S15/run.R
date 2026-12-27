## Table S15 of the paper: marginal and joint tests under joint PH
## Recomputes the numbers of the table from simulated data; see code/R/common.R for the arguments.
##   Rscript run.R cores=4            all data sets (about 1 minute)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "simulations.R"))

n <- c(1000, 2000)
x <- simulate(function(k, r) marg_set(n[k], r), c(200, 200), paste("n =", n))
save_replicates(x)
save_csv(means(x, data.frame(n = n)), "t1_supp_marg.csv")
compare_replicates(x)
if (is.infinite(SETS)) compare_csv("t1_supp_marg.csv", by = "n")
finish()
