## Table 4 of the paper: results for the three cohorts
## Recomputes the numbers of the table from the public data in data/ (see README.md).
##   Rscript run.R                         (about 1 hour, most of it for DL-Wald and METABRIC)
##   Rscript run.R skip=dlwald,metabric     (about 3 minutes; the skipped parts are taken from the stored results)
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "applications.R"))

part <- function(name, file, f) if (skip(name)) { file.copy(file.path(OLD, file), file.path(NEW, file), overwrite = TRUE); cat(file, ": stored results\n") } else { save_csv(f(), file); compare_csv(file) }
for (co in c("mds", "aml")) { f <- sprintf("t1_data_%s.csv", co); save_csv(analyse_cohort(co), f); compare_csv(f, by = "covariate") }
save_csv(rbind(sensitivity_row("mds", "main analysis", cohort("mds")), sensitivity_row("aml", "main analysis", cohort("aml"))), "t1_data_sens.csv"); compare_csv("t1_data_sens.csv", by = c("cohort", "analysis"))
save_csv(full_wald_cohorts(c("mds", "aml")), "t1_data_fullwald.csv"); compare_csv("t1_data_fullwald.csv", by = c("cohort", "covariate"))
part("metabric", "t1_data_metabric.csv", metabric_all)
part("dlwald", "t1_data_dlwald.csv", function() do.call(rbind, lapply(c("mds", "aml"), function(co) { A <- cohort(co); X <- scale(A$X); set.seed(4); fold <- sample(rep(1:10, length.out = nrow(X))); o <- dl_wald(X, break_ties(A$Y), A$d, fold, 1e-4)
  sel <- function(z) bh_select(2 * pnorm(-abs(z)), Q); data.frame(cohort = co, covariate = colnames(X), z_first_se = o$z1, z_second_se = o$z2, identified_first_se = sel(o$z1), identified_second_se = sel(o$z2)) })))
finish()
