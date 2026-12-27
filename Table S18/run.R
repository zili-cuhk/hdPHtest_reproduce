## Table S18 of the paper: simulated data sets with the covariates of the two cohorts
## Recomputes the numbers of the table from the public data in data/ (see README.md).
##   Rscript run.R cores=4            all data sets (about 1 hour)
##   Rscript run.R cores=4 sets=5     the first five data sets of every setting, compared with the stored results
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "applications.R"))

S <- lapply(names(COHORT_SIM), cohort_sim_setup)
x <- simulate(function(k, r) cohort_sim_set(S[[k]], COHORT_SIM[[k]][r]), lengths(COHORT_SIM), names(COHORT_SIM))
save_replicates(x)
fdr <- function(n, false) mean(false / pmax(n, 1)); out <- fw <- NULL
for (k in seq_along(COHORT_SIM)) { a <- x[x$setting == k, ]; tv <- names(COHORT_SIM)[k] == "mds_tv"; pw <- function(v) if (tv) mean(a[[v]] - a[[paste0(v, "_false")]]) / 3 else NA; w <- a[!is.na(a$fw), ]
  out <- rbind(out, data.frame(scenario = names(COHORT_SIM)[k], R = nrow(a), size_max = mean(a$pmax <= .05), size_sum = mean(a$psum <= .05), any_liu = mean(a$liu_false > 0), any_bh = mean(a$bh_false > 0), any_marg = mean(a$marg_false > 0), any_full = mean(a$full_false > 0), n_marg = mean(a$marg), n_liu = mean(a$liu),
    fdr_marg = fdr(a$marg, a$marg_false), fdr_liu = fdr(a$liu, a$liu_false), fdr_bh = fdr(a$bh, a$bh_false), fdr_full = fdr(a$full, a$full_false), n_full = mean(a$full), pow_liu = pw("liu"), pow_full = pw("full"), pow_bh = pw("bh")))
  fw <- rbind(fw, data.frame(scenario = names(COHORT_SIM)[k], R = nrow(w), any_false = mean(w$fw_false > 0), n_bh = mean(w$fw), fdr = fdr(w$fw, w$fw_false), power = if (tv) mean(w$fw - w$fw_false) / 3 else NA, lr = mean(w$lr_p <= .05))) }
save_csv(out, "t1_data_calib.csv", na = ""); save_csv(fw, "t1_data_fullwald_sim.csv", na = "")
compare_replicates(x)
if (is.infinite(SETS)) { compare_csv("t1_data_calib.csv", by = "scenario"); compare_csv("t1_data_fullwald_sim.csv", by = "scenario") }
finish()
