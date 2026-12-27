## Table S9 of the paper: choice of the tuning parameters of Step 4b
## Recomputes the numbers of the table from simulated data; see code/R/common.R for the arguments.
##   Rscript run.R cores=4            all data sets (about 20 minutes)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "simulations.R"))

x <- simulate(grid_set, rep(200, 7), cfg_label(DES[1:7, ]))
save_replicates(x)
v <- do.call(rbind, strsplit(grep("FDR$", names(x), value = TRUE), "|", fixed = TRUE))
out <- do.call(rbind, lapply(1:7, function(k) { a <- x[x$setting == k, ]; m <- function(w) colMeans(a[paste(v[, 1], v[, 2], w, sep = "|")])
  data.frame(factor = as.numeric(v[, 2]), estimate = v[, 1], scen = DES$scen[k], FDR = unname(m("FDR")), power = unname(m("power")), R = nrow(a)) }))
save_csv(out, "t1_id_grid.csv")
compare_replicates(x)
if (is.infinite(SETS)) compare_csv("t1_id_grid.csv", by = c("estimate", "factor", "scen"))
finish()
