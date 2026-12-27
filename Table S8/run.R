## Table S8 of the paper: second moments of the statistics of the PH covariates
## Recomputes the numbers of the table from simulated data; see code/R/common.R for the arguments.
##   Rscript run.R cores=4            all data sets (6 to 60 minutes per data set, in all about 1000 hours, so a computing cluster is needed; settings=1,8 selects configurations)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "simulations.R"))

set <- if (is.null(ARG$settings)) 1:14 else as.integer(strsplit(ARG$settings, ",")[[1]])
x <- simulate(function(k, r) dlw_set(set[k], r), rep(200, length(set)), cfg_label(DES[set, ]), name = paste(c("set", set), collapse = "_")); x$setting <- set[x$setting]
save_replicates(x)
save_csv(dlw_tables(x)$calib, "t1_dlw_calib.csv")
compare_replicates(x[!grepl("^sec_", names(x))], tol = 0.05)               # the solver of CLIME has a tolerance of about 0.01 for the statistics
finish()
