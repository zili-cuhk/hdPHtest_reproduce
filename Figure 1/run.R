## Figure 1 of the paper: PH projections of the crossing covariates for nine crossing times (panel (b)); about one minute.  Panel (a) is a formula, computed in make.py.
##   Rscript run.R
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
suppressPackageStartupMessages(library(survival)); for (f in c("design_t1", "gen_data_t1")) source(file.path(CODE, "R", paste0(f, ".R")))

## one data set with 20 000 subjects for each crossing time kappa * t_c (kappa = 0.57: scenario S5; kappa = 1: scenario S1), lighter censoring, the same seed for every kappa
out <- do.call(rbind, lapply(c(0.5, 0.57, 0.6, 0.7, 0.8, 1, 1.5, 2, 2.5), function(k) {
  sc <- t1_scenario("S5", 200); sc$kappa <- k; set.seed(777); D <- t1_generate(20000, sc, 0.25, xdigits = NULL)
  b <- coef(coxph(Surv(D$Y, D$d) ~ D$X, ties = "breslow")); cat(sprintf("kappa = %.2f: beta*_10 = %.3f, beta*_15 = %.3f\n", k, b[10], b[15]))
  data.frame(kappa = k, nbig = 20000, cens = 1 - mean(D$d), b10 = b[10], b15 = b[15])
}))
save_csv(out, "t1_fig1_proj.csv")
compare_csv("t1_fig1_proj.csv")
finish()
