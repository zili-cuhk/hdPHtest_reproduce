## Table S11 of the paper: designs with strong correlation
## Recomputes the numbers of the table from simulated data; see code/R/common.R for the arguments.
##   Rscript run.R cores=4            all data sets (about 10 minutes)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "simulations.R"))

info <- data.frame(design = vapply(STRONG, `[[`, "", "name")[STRONG_SET$design], n = STRONG_SET$n)
x <- simulate(strong_set, rep(200, nrow(info)), sprintf("%s, n = %d", info$design, info$n))
save_replicates(x)
save_csv(means(x, info), "t1_id_strong.csv")
compare_replicates(x)
if (is.infinite(SETS)) compare_csv("t1_id_strong.csv", by = c("design", "n"))
finish()
