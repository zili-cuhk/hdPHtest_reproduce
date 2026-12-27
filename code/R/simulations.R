## The simulation experiments.  Every function *_set(k, r) analyses data set r of setting k; the seeds are those of the paper, so that every data set can be reproduced exactly.
suppressPackageStartupMessages({ library(survival); library(Matrix) })
for (f in c("hdph_functions", "design_t1", "gen_data_t1", "comparators", "fast_steps")) source(file.path(CODE, "R", paste0(f, ".R")))
load_c("fast_steps")
DES <- t1_design(); NP <- 200
BH <- function(z) which(bh_select(2 * pnorm(-abs(z)), 0.1))
LIU <- function(z) which(liu_select(z, 0.1))
fdp <- function(s, tr) if (length(s)) mean(!s %in% tr) else 0                 # false discovery proportion
pow <- function(s, tr) if (length(tr)) mean(tr %in% s) else NA                # proportion of the non-PH covariates that are selected
counts <- function(s, sc, lab) setNames(c(length(s), sum(s %in% sc$truth), if (length(sc$prog)) sum(s %in% sc$prog) else NA, if (length(sc$cross)) sum(s %in% sc$cross) else NA), paste(lab, c("nsel", "tp", "prog", "cross"), sep = "_"))
main_data <- function(cfg, r, seed = cfg$seed_gen) { set.seed(seed + r); t1_unpack(t1_pack(t1_generate(cfg$n, t1_scenario(cfg$scen, cfg$p), cfg$mu))) }
cfg_label <- function(d) sprintf("%s, n = %d, p = %d, %s censoring", d$scen, d$n, d$p, ifelse(d$cens == "low", "lighter", "heavier"))

## ---- main simulation (Sections 6.3 to 6.6): methods is a subset of "ID" (Step 4b), "DS", "Marg", "PL_fix", "PL_cv", "FullGT"; the global tests are always computed
main_set <- function(cfg, r, methods) {
  sc <- t1_scenario(cfg$scen, cfg$p); D <- main_data(cfg, r); lam <- t1_lambda(cfg$n, cfg$p); set.seed(cfg$seed_an + r); X <- D$X; Y <- D$Y; d <- D$d; has <- function(m) m %in% methods
  dc <- fs_dc_ph_tests(X, Y, d, lam, B = 500); o <- c(events = sum(d), p_max = dc$p_max, p_sum = dc$p_sum); null <- setdiff(seq_len(cfg$p), sc$truth)
  if (has("calib")) o <- c(o, m2 = mean(dc$z[null]^2), p196 = mean(abs(dc$z[null]) > 1.96), pt = mean(abs(dc$z[null]) > sqrt(2 * log(cfg$p))))
  if (has("ID")) { z <- fs_id_ph_stats(X, Y, d, lam); o <- c(o, counts(BH(z), sc, "DC_BH"), counts(LIU(z), sc, "DC_Liu"), if (has("calib")) c(id_m2 = mean(z[null]^2), id_pt = mean(abs(z[null]) > sqrt(2 * log(cfg$p))))) }
  if (has("DS") || has("PL_cv")) h1 <- sample.int(cfg$n)[seq_len(cfg$n %/% 2)]                      # drawn also for PL_cv, so that the folds are those of the paper
  if (has("DS")) o <- c(o, counts(which(mirror_select(fs_ds_mirror(X, Y, d, lam, h1)$M, 0.1)), sc, "DC_DS"))
  if (has("Marg")) o <- c(o, counts(which(bh_select(marginal_gt_all(X, Y, d)$p, 0.1)), sc, "Marg"))
  if (has("PL_fix")) o <- c(o, counts(which(postlasso_fixed(X, Y, d, lam, 0.1)$sel), sc, "PL_fix"))
  if (has("PL_cv")) o <- c(o, counts(which(postlasso_cv(X, Y, d, 0.1)$sel), sc, "PL_cv"))
  if (has("FullGT") && cfg$p == 200) o <- c(o, counts(BH(qnorm(pmax(fullgt_test(X, Y, d)$p, 1e-300) / 2)), sc, "FullGT"))
  o
}
## rejection rates, FDR and power of each configuration, in the format of t1_summary.csv
main_summary <- function(x, cfgs) do.call(rbind, lapply(seq_along(cfgs), function(k) {
  a <- x[x$setting == k, ]; cfg <- DES[cfgs[k], ]; sc <- t1_scenario(cfg$scen, cfg$p); nt <- length(sc$truth); gate <- a$p_max <= 0.05
  out <- data.frame(cfg = cfg$cfg, scen = cfg$scen, n = cfg$n, p = cfg$p, cens = cfg$cens, R = nrow(a), cens_rate = mean(1 - a$events / cfg$n), rej_max = mean(gate), rej_sum = mean(a$p_sum <= 0.05))
  for (m in c("DC_BH", "DC_Liu", "DC_DS", "Marg", "PL_fix", "PL_cv", "FullGT", "DLWm_BH")) for (g in if (startsWith(m, "DC")) c(FALSE, TRUE) else FALSE) {
    v <- function(s) if (is.null(a[[paste(m, s, sep = "_")]])) rep(NA, nrow(a)) else a[[paste(m, s, sep = "_")]]; f <- if (g) gate else 1; ns <- v("nsel") * f; tp <- v("tp") * f; i <- if (m == "DLWm_BH") !is.na(ns) else TRUE; av <- function(u) mean(u[i]); lab <- paste0(m, if (g) "g")
    out[[paste0(lab, "_FDR")]] <- av((ns - tp) / pmax(ns, 1)); out[[paste0(lab, "_Pany")]] <- av(ns > 0); out[[paste0(lab, "_power")]] <- if (nt) av(tp / nt) else NA
    out[[paste0(lab, "_prog")]] <- if (length(sc$prog)) av(v("prog") * f) / 2 else NA; out[[paste0(lab, "_cross")]] <- if (length(sc$cross)) av(v("cross") * f) / 2 else NA
  }
  out }))

## ---- statistics of Step 3 (z0), p-value of the max test, statistics of Step 4b (z)
both <- function(s, lam) {
  o <- fs_stats(s, fs_refit(s, fs_lasso(s, lam)), lam / 2, keep = TRUE); p <- s$p; dX <- s$X[s$ev + 1L, ] - o$info$xbar; dZ <- cbind(dX, s$g * dX); R <- sweep(dZ[, p + 1:p] - dZ %*% o$W, 2, sqrt(o$sig2), "/")
  pm <- mean(apply(abs(matrix(rnorm(500 * s$D), 500, s$D) %*% R) / sqrt(s$n), 1, max) >= max(abs(o$z))); G2 <- (sum(crossprod(R)^2) - sum(rowSums(R^2)^2)) / s$n^2
  list(z0 = o$z, pmax = pm, psum = pnorm((sum(o$z^2) - p) / sqrt(2 * G2), lower.tail = FALSE), z = fs_stats(s, fs_lasso(s, 0.7 * lam), 3 * lam))
}
## FDP and power of DC-Liu with the statistics of Step 3 (old) and Step 4b (new), and of DC-BH with those of Step 4b, with (BH) and without the preliminary max test (BHn)
evaluate <- function(b, tr) { g <- b$pmax <= 0.05; f <- function(s, gate = TRUE) { if (gate && !g) s <- integer(0); c(fdp(s, tr), pow(s, tr)) }
  o <- c(gate = g * 1, f(LIU(b$z0)), f(LIU(b$z)), f(BH(b$z)), f(BH(b$z), FALSE)); names(o)[-1] <- paste(rep(c("old", "new", "BH", "BHn"), each = 2), c("FDR", "power"), sep = "_"); o }
se <- function(x) sd(x) / sqrt(length(x))
## averages over the data sets of each setting, with the Monte Carlo standard error of the FDR of DC-Liu and of BH without the preliminary max test
means <- function(x, info) do.call(rbind, lapply(seq_len(nrow(info)), function(k) {
  a <- x[x$setting == k, ]; if (!nrow(a)) return(NULL); v <- setdiff(names(a), c("setting", "rep"))
  o <- data.frame(info[k, , drop = FALSE], R = nrow(a), t(colMeans(a[v])), row.names = NULL, check.names = FALSE)
  if ("new_FDR" %in% v) o$new_se <- se(a$new_FDR); if ("BHn_FDR" %in% v) o$BHn_se <- se(a$BHn_FDR); o }))

vec <- function(i, x) { o <- numeric(200); o[i] <- x; o }; PM6 <- rep(c(.6, -.6), 3)
censored <- function(X, E, C, beta, g1, g2 = NULL, kappa = 0.57) { T <- t1_event_times(X, E, beta, g1, g2, kappa); list(X = X, Y = pmin(T, C), d = as.numeric(T <= C)) }

## ---- 500 new data sets of every configuration with p = 200
new_set <- function(k, r) { cfg <- DES[k, ]; D <- main_data(cfg, r, 700000000 + 100000 * k); s <- fs_data(D$X, D$Y, D$d); set.seed(800000000 + 100000 * k + r); evaluate(both(s, t1_lambda(cfg$n, 200)), t1_scenario(cfg$scen, 200)$truth) }

## ---- designs with strong correlation
blocks <- function(n, b, rho, p = 200) { U <- matrix(rnorm(n * p / b), n)[, rep(seq_len(p / b), each = b)]; sqrt(rho) * U + sqrt(1 - rho) * matrix(rnorm(n * p), n) }
STRONG <- list(list(name = "blocks of 10, 0.7, one per block", X = function(n) blocks(n, 10, .7), beta = vec(c(1, 2, 11, 12, 21, 31), PM6), g = vec(c(1, 11, 41, 51), .5)),
               list(name = "blocks of 10, 0.9, one per block", X = function(n) blocks(n, 10, .9), beta = vec(c(1, 2, 11, 12, 21, 31), PM6), g = vec(c(1, 11, 41, 51), .5)),
               list(name = "blocks of 10, 0.7, two per block", X = function(n) blocks(n, 10, .7), beta = vec(c(1, 2, 11, 12, 21, 31), PM6), g = vec(c(1, 2, 41, 42), .5)),
               list(name = "blocks of 20, 0.5, two per block", X = function(n) blocks(n, 20, .5), beta = vec(c(1, 2, 21, 22, 41, 61), PM6), g = vec(c(1, 2, 81, 82), .5)),
               list(name = "AR(1), 0.9", X = function(n) t1_ar1_design(n, 200, .9), beta = vec(1:6, PM6), g = vec(c(1, 5, 10, 15), .5)))
STRONG_SET <- expand.grid(n = c(400, 800), design = seq_along(STRONG))
strong_set <- function(k, r) { j <- STRONG_SET$design[k]; n <- STRONG_SET$n[k]; o <- STRONG[[j]]; set.seed(900000000 + 1e6 * j + 1000 * n + r)
  X <- round(o$X(n), 3); E <- rexp(n); C <- pmin(rexp(n, .25), 3); D <- censored(X, E, C, o$beta, o$g); evaluate(both(fs_data(D$X, D$Y, D$d), t1_lambda(n, 200)), which(o$g != 0)) }

## ---- further designs that were not used for the choice of the tuning parameters
OTHER <- list(list(name = "stronger effects", g = vec(c(1, 5, 10, 15), 1)), list(name = "twelve non-PH covariates", g = vec(c(1, 5, 10, 15, 40, 45, 50, 55, 100, 105, 110, 115), .5)),
              list(name = "adjacent non-PH covariates", g = vec(c(10, 11, 50, 51), c(.5, -.5, .5, .5))), list(name = "weaker effects", g = vec(c(1, 5, 10, 15), .3)))
OTHER_SET <- expand.grid(n = c(400, 800), rho = c(.5, .8), design = seq_along(OTHER))[, 3:1]
other_set <- function(k, r) { o <- OTHER[[OTHER_SET$design[k]]]; n <- OTHER_SET$n[k]; set.seed(950000000 + 100000 * k + r); X <- round(t1_ar1_design(n, 200, OTHER_SET$rho[k]), 3); E <- rexp(n); C <- pmin(rexp(n, .25), 3)
  D <- censored(X, E, C, vec(1:6, PM6), o$g); s <- fs_data(D$X, D$Y, D$d); set.seed(960000000 + 100000 * k + r); evaluate(both(s, t1_lambda(n, 200)), which(o$g != 0)) }

## ---- choice of the tuning parameters of Step 4b: five estimates of theta and five nodewise tuning parameters
FACTOR <- c(0.5, 1, 2, 3, 4)
grid_set <- function(k, r) { cfg <- DES[k, ]; tr <- t1_scenario(cfg$scen, 200)$truth; D <- main_data(cfg, r); lam <- t1_lambda(cfg$n, 200); set.seed(cfg$seed_an + r); g <- fs_dc_ph_tests(D$X, D$Y, D$d, lam, B = 500)$p_max <= 0.05
  s <- fs_data(D$X, D$Y, D$d); set.seed(cfg$seed_an + 50000 + r); fold <- sample(rep(1:10, length.out = cfg$n)); l1 <- fs_lasso(s, lam)
  E <- list(refit = fs_refit(s, l1), lasso1 = l1, lasso07 = fs_lasso(s, 0.7 * lam), lasso05 = fs_lasso(s, 0.5 * lam), cv = fs_cv(s, fold)$beta)
  unlist(lapply(names(E), function(e) unlist(lapply(FACTOR, function(f) { l <- if (g) LIU(fs_stats(s, E[[e]], f * lam)) else integer(0); setNames(c(fdp(l, tr), pow(l, tr)), paste(e, f, c("FDR", "power"), sep = "|")) })))) }

## ---- sensitivity to lambda: fac multiplies all tuning parameters; fac = 0 is 1.5 times the cross-validated value (only the first RCV data sets)
LAMBDA_FAC <- c(0.7, 0.85, 1, 1.2, 1.4); LAMBDA_R <- c(1000, rep(300, 5), 1000, 500, rep(200, 5), 500); LAMBDA_RCV <- c(200, rep(100, 5), 200, rep(10, 7))
lambda_set <- function(k, r) { cfg <- DES[k, ]; tr <- t1_scenario(cfg$scen, 200)$truth; lam <- t1_lambda(cfg$n, 200); D <- main_data(cfg, r, 970000000 + 100000 * k); s <- fs_data(D$X, D$Y, D$d)
  one <- function(l) { set.seed(980000000 + 100000 * k + r); b <- evaluate(both(s, l), tr); b[c("gate", "new_FDR", "new_power")] }; nm <- c("gate", "Liu_FDR", "Liu_power")
  f <- if (cfg$n == 400) LAMBDA_FAC else LAMBDA_FAC[c(1, 3, 5)]; o <- setNames(rep(NA_real_, 18), paste(rep(c(LAMBDA_FAC, 0), each = 3), nm, sep = "|")); for (x in f) o[paste(x, nm, sep = "|")] <- one(x * lam)
  if (r <= LAMBDA_RCV[k]) { set.seed(990000000 + 100000 * k + r); cv <- fs_cv(s, sample(rep(1:10, length.out = cfg$n)), ratio = 0.02)$pen; o[paste(0, nm, sep = "|")] <- one(1.5 * cv) }
  o }

## ---- covariate-dependent censoring (cens) and 24 non-PH covariates (many)
FURTHER <- rbind(data.frame(mode = "cens", scen = c("S0", "S1", "S5", "S6"), n = 400, R = c(1000, 500, 500, 1000)), data.frame(mode = "many", scen = "24", n = c(800, 1600, 3200), R = 200))
further_set <- function(k, r) { n <- FURTHER$n[k]; set.seed(920000000 + 1000000 * k + r)
  if (FURTHER$mode[k] == "cens") { o <- t1_scenario(FURTHER$scen[k], 200); X <- round(t1_ar1_design(n, 200, .5), 3); E <- rexp(n); C <- pmin(rexp(n) / (.25 * exp(.5 * X[, 1] + .5 * X[, 10])), 3); D <- censored(X, E, C, o$beta, o$gamma1, o$gamma2, o$kappa); tr <- o$truth; g <- log } else {
    tr <- seq(8, 192, by = 8); X <- round(t1_ar1_design(n, 200, .5), 3); E <- rexp(n); C <- pmin(rexp(n, .25), 3); D <- censored(X, E, C, vec(1:6, PM6), vec(tr, rep(c(.4, -.4), 12))); g <- function(t) pmin(pmax(log(t / log(2)^(1 / 1.5)), -1.5), 1.5) }
  s <- fs_data(D$X, D$Y, D$d, g); set.seed(930000000 + 1000000 * k + r); b <- both(s, t1_lambda(n, 200)); e <- evaluate(b, tr)
  c(gate = e[["gate"]], sum = (b$psum <= .05) * 1, Liu_FDR = e[["new_FDR"]], Liu_power = e[["new_power"]], BH_FDR = e[["BH_FDR"]], BH_power = e[["BH_power"]], Liu0_FDR = e[["old_FDR"]], Liu0_power = e[["old_power"]]) }

## ---- marginal and decorrelated tests of each covariate under joint PH (p = 50 independent covariates, ten of them prognostic)
marg_set <- function(n, r, p = 50) { set.seed(700000000 + 10000 * n + r); sc <- list(rho = 0, beta = c(rep(c(0.7, -0.7), 5), numeric(p - 10)), gamma1 = numeric(p), gamma2 = numeric(p), kappa = 0.57, shape = "log"); D <- t1_generate(n, sc, mu = 0.25)
  a <- marginal_gt_all(D$X, D$Y, D$d)$p < 0.05; b <- fs_dc_ph_tests(D$X, D$Y, D$d, t1_lambda(n, p), B = 0)$pval < 0.05; i <- 1:10; c(events = sum(D$d), marg_prog = mean(a[i]), marg_non = mean(a[-i]), dc_prog = mean(b[i]), dc_non = mean(b[-i])) }

## ---- DL-Wald: debiased lasso of Yu, Bradic and Samworth (2021); fold: folds of the cross-validated lasso; first and second standard error of the article
dl_wald <- function(X, Y, d, fold, ratio = if (nrow(X) <= 2 * ncol(X)) 0.01 else 1e-4) {
  suppressPackageStartupMessages(library(flare)); n <- nrow(X); p <- ncol(X); j <- p + seq_len(p); cv <- fs_cv(fs_data(X, Y, d), fold, ratio = ratio); m <- cox_tv_setup(X, Y, d, log); pc <- dlw_pieces(m, cv$beta)
  est <- sugm(pc$R * sqrt((m$D - 1) / n), method = "clime", verbose = FALSE); sel <- sugm.select(est, criterion = "cv", fold = 10, loss = "tracel2", verbose = FALSE); Th <- as.matrix(sel$opt.icov); w <- dlw_debias(m, cv$beta, Th, pc)
  list(z1 = ifelse(is.finite(w$z), w$z, 0), z2 = w$b[j] / sqrt(pmax(diag(Th)[j], 1 / diag(pc$V)[j]) / n), index = cv$index, nnz = sum(cv$beta != 0))
}
## DL-Wald and the decorrelated procedures on the same data set (first 200 data sets of the configurations with p = 200 and the lighter censoring)
dlw_set <- function(k, r) {
  cfg <- DES[k, ]; sc <- t1_scenario(cfg$scen, 200); D <- main_data(cfg, r); lam <- t1_lambda(cfg$n, 200); tr <- sc$truth; null <- setdiff(1:200, tr); near <- if (length(tr)) setdiff(c(tr - 1, tr + 1), c(0, 201, tr)) else integer(0); far <- setdiff(null, near)
  set.seed(cfg$seed_an + r); t0 <- proc.time()[["elapsed"]]; dc <- fs_dc_ph_tests(D$X, D$Y, D$d, lam, B = 500); t1 <- proc.time()[["elapsed"]]; z <- fs_id_ph_stats(D$X, D$Y, D$d, lam); g <- dc$p_max <= 0.05
  set.seed(cfg$seed_an + 50000 + r); t2 <- proc.time()[["elapsed"]]; w <- dl_wald(D$X, D$Y, D$d, sample(rep(1:10, length.out = cfg$n))); t3 <- proc.time()[["elapsed"]]
  dlw_evaluate(list(DLm_BH = BH(w$z2), DLh_BH = BH(w$z1), DC_BH = if (g) BH(z) else integer(0), DC_Liu = if (g) LIU(z) else integer(0), DC0_BH = if (g) BH(dc$z) else integer(0)), list(DLh = w$z1, DC0 = dc$z, DC = z), tr, null, near, far, t3 - t2, t1 - t0) }
dlw_evaluate <- function(s, z, tr, null, near, far, sec_DLW, sec_DC) { o <- c(sec_DLW = sec_DLW, sec_DC = sec_DC); sq <- function(x, i) if (length(near)) mean(x[i]^2, na.rm = TRUE) else NA
  for (v in names(s)) { o[paste0(v, "_FDR")] <- fdp(s[[v]], tr); o[paste0(v, "_power")] <- pow(s[[v]], tr) }
  for (v in names(z)) { f <- setdiff(s[[paste0(v, "_BH")]], tr); o[paste(v, c("m2", "m2_near", "m2_far", "nfalse", "nnear"), sep = "_")] <- c(mean(z[[v]][null]^2, na.rm = TRUE), sq(z[[v]], near), sq(z[[v]], far), length(f), sum(f %in% near)) }
  o }
dlw_tables <- function(x) { S <- split(x, x$setting); k <- as.integer(names(S))
  tab <- do.call(rbind, lapply(S, function(a) { v <- grep("_(FDR|power)$", names(a), value = TRUE); data.frame(cfg = a$setting[1], DES[a$setting[1], c("scen", "n")], R = nrow(a), t(colMeans(a[v])), DLh_BH_se = se(a$DLh_BH_FDR), DLm_BH_se = se(a$DLm_BH_FDR), DC_BH_se = se(a$DC_BH_FDR), DC_Liu_se = se(a$DC_Liu_FDR), min_DL = median(a$sec_DLW) / 60, sec_DC = median(a$sec_DC), row.names = NULL) }))
  cal <- do.call(rbind, lapply(S, function(a) do.call(rbind, lapply(c("DLh", "DC", "DC0"), function(v) { w <- function(s) a[[paste(v, s, sep = "_")]]; data.frame(cfg = a$setting[1], DES[a$setting[1], c("scen", "n")], proc = v, m2 = mean(w("m2")), m2_near = mean(w("m2_near")), m2_far = mean(w("m2_far")), nfalse = sum(w("nfalse")), share_near1 = if (is.na(w("m2_near")[1])) NA else sum(w("nnear")) / sum(w("nfalse")), row.names = NULL) }))))
  list(table = tab, calib = cal) }
