## Table S12 of the paper: further designs that were not used for the choice of the tuning parameters
## Recomputes the numbers of the table from simulated data; see code/R/common.R for the arguments.
##   Rscript run.R cores=4            all data sets (about 10 minutes)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "simulations.R"))

info <- data.frame(design = vapply(OTHER, `[[`, "", "name")[OTHER_SET$design], OTHER_SET[c("rho", "n")])
x <- simulate(other_set, rep(200, nrow(info)), sprintf("%s, rho = %.1f, n = %d", info$design, info$rho, info$n))
save_replicates(x)
save_csv(means(x, info), "t1_id_other.csv")
compare_replicates(x)
if (is.infinite(SETS)) compare_csv("t1_id_other.csv", by = c("design", "rho", "n"))
finish()
