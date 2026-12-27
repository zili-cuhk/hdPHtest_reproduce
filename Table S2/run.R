## Table S2 of the paper: calibration of the decorrelated statistics under S0 and S6
## Recomputes the numbers of the table from simulated data; see code/R/common.R for the arguments.
##   Rscript run.R cores=4            all data sets (about 3 hours)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "simulations.R"))

cfgs <- which(DES$scen %in% c("S0", "S6"))
x <- simulate(function(k, r) main_set(DES[cfgs[k], ], r, c("calib", "ID")), DES$R[cfgs], cfg_label(DES[cfgs, ]))
save_replicates(x)
save_csv(main_summary(x, cfgs), "t1_summary.csv")
info <- DES[cfgs, c("cfg", "scen", "n", "p", "cens")]; m <- means(x, info); nominal <- 2 * pnorm(-sqrt(2 * log(m$p)))
save_csv(m[c("cfg", "scen", "n", "p", "cens", "R", "m2", "p196", "pt")], "t1_calib.csv")
save_csv(data.frame(m[c("cfg", "scen", "n", "p", "cens", "R")], m2 = m$id_m2, tail_ratio = m$id_pt / nominal), "t1_id_calib.csv")

## last three columns, first 200 (p = 200) or 40 (p = 1000) data sets of S0: second moment with and without the refit, and the plug-in estimate of tr(Sigma^2) relative to the U-statistic
s0 <- which(DES$scen == "S0")
y <- simulate(function(k, r) { cfg <- DES[s0[k], ]; D <- main_data(cfg, r); lam <- t1_lambda(cfg$n, cfg$p); s <- fs_data(D$X, D$Y, D$d); th <- fs_lasso(s, lam); o <- fs_stats(s, fs_refit(s, th), lam / 2, keep = TRUE)
  p <- s$p; dX <- s$X[s$ev + 1L, ] - o$info$xbar; dZ <- cbind(dX, s$g * dX); R <- sweep(dZ[, p + 1:p] - dZ %*% o$W, 2, sqrt(o$sig2), "/"); G <- sum(crossprod(R)^2)
  c(m2_refit = mean(o$z^2), m2_norefit = mean(fs_stats(s, th, lam / 2)^2), ratio_mean = G / (G - sum(rowSums(R^2)^2))) }, ifelse(DES$p[s0] == 200, 200, 40), paste("refit:", cfg_label(DES[s0, ])), name = "refit")
save_csv(means(y, DES[s0, c("cfg", "scen", "n", "p", "cens")]), "t1_supp_calib.csv")
compare_replicates(x)
if (is.infinite(SETS)) for (f in c("t1_summary.csv", "t1_calib.csv", "t1_id_calib.csv", "t1_supp_calib.csv")) compare_csv(f, by = "cfg", ignore = "cens_rate")
finish()
