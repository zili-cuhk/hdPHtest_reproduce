## Table S13 of the paper: sensitivity to lambda
## Recomputes the numbers of the table from simulated data; see code/R/common.R for the arguments.
##   Rscript run.R cores=4            all data sets (about 40 minutes)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "simulations.R"))

x <- simulate(lambda_set, LAMBDA_R, cfg_label(DES[1:14, ]))
save_replicates(x)
out <- do.call(rbind, lapply(1:14, function(k) do.call(rbind, lapply(c(LAMBDA_FAC, 0), function(f) { a <- x[x$setting == k, paste(f, c("gate", "Liu_FDR", "Liu_power"), sep = "|")]; a <- a[!is.na(a[, 1]), , drop = FALSE]
  if (nrow(a)) data.frame(DES[k, c("cfg", "scen", "n", "p")], fac = f, R = nrow(a), t(setNames(colMeans(a), c("gate", "Liu_FDR", "Liu_power"))), se_Liu = se(a[, 2]), row.names = NULL) }))))
save_csv(out, "t1_id_lambda.csv")
compare_replicates(x)
if (is.infinite(SETS)) compare_csv("t1_id_lambda.csv", by = c("cfg", "fac"))
finish()
