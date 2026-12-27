## The three cohorts (Section 7 of the paper).  Data (all public) are expected in the folder data/ next to code/, see README.md.
source(file.path(CODE, "R", "simulations.R"))
for (f in c("prep_mds", "prep_aml", "prep_metabric", "plasmode")) source(file.path(CODE, "application", paste0(f, ".R")))
data_dir <- function(env, sub) { d <- Sys.getenv(env, file.path(CODE, "..", "data", sub)); if (!dir.exists(d)) stop("data folder not found: ", d, "  (see README.md for the sources; the folder can also be given with the environment variable ", env, ")", call. = FALSE); d }
MIN_CARRIERS <- 30; Q <- 0.1                                                      # smallest number of carriers of a binary covariate; target FDR
cohort <- function(co, min_n = MIN_CARRIERS, products = TRUE) if (co == "mds") mds_data(data_dir("DATA_MDS", "mds_iwg_2022"), min_n, products) else aml_data(data_dir("DATA_AML", "AML-multistage"), min_n, products)
break_ties <- function(Y, seed = 20261222) { set.seed(seed); Y + runif(length(Y), 0, 1e-6) }
km_left <- function(Y, d) { s <- survfit(Surv(Y, d) ~ 1); st <- stepfun(s$time, c(1, s$surv)); function(t) 1 - st(t - 1e-9) }      # 1 - S(t-), the default of cox.zph
time_function <- function(g, Y, d) switch(g, log = log, identity = function(t) t, rank = function(t) rank(t), KM = km_left(Y, d))
max_cor <- function(X) { R <- abs(cor(X)); diag(R) <- 0; apply(R, 2, max) }
fs_fit <- function(s, S, start = numeric(2 * s$p)) { pen <- rep(-1, 2 * s$p); pen[S] <- 0; .Call("fs_lasso", s$X, s$g, s$rk, s$ev, pen, start, 1e-10) }      # maximum of the partial likelihood on the support S
gated <- function(sel, p_max) sel & p_max <= 0.05

## all procedures except those with 2p coefficients (columns of t1_data_mds.csv and t1_data_aml.csv)
analyse_cohort <- function(co) {
  A <- cohort(co); X <- scale(A$X); nm <- colnames(X); n <- nrow(X); p <- ncol(X); d <- A$d; Y <- break_ties(A$Y); lam <- t1_lambda(n, p)
  set.seed(1); dc <- fs_dc_ph_tests(X, Y, d, lam, B = 1000); zi <- fs_id_ph_stats(X, Y, d, lam); pid <- 2 * pnorm(-abs(zi))
  cat(sprintf("%s: n = %d, deaths %d, p = %d; max test p = %.3f, sum test p = %.2g\n", co, n, sum(d), p, dc$p_max, dc$p_sum))
  set.seed(2); ds <- fs_ds_mirror(X, Y, d, lam); mg <- marginal_gt_all(X, Y, d); set.seed(3); pl <- postlasso_cv(X, Y, d, cap = p)
  full_p <- cox.zph(coxph(Surv(Y, d) ~ X), transform = log, terms = FALSE)$table[seq_len(p), "p"]
  o <- order(-Y); Xs <- X[o, ]; ev <- which(d[o] > 0)                              # sign of the score of the interaction in the univariate models
  U <- vapply(seq_len(p), function(j) { w <- exp(Xs[, j] * mg$beta[j]); xb <- (cumsum(w * Xs[, j]) / cumsum(w))[ev]; sum(log(Y[o][ev]) * (Xs[ev, j] - xb)) }, 0)
  se <- 1 / sqrt(n * dc$sig2); carriers <- ifelse(A$group == "clinical, continuous", NA, colSums(A$X > .999))
  data.frame(covariate = nm, group = A$group, carriers = carriers, z = dc$z, p = dc$pval, gamma1 = dc$z * se, se = se, beta = dc$theta[1:p], marg_beta = mg$beta, marg_z = sign(U) * sqrt(mg$stat), marg_p = mg$p,
             post_in = seq_len(p) %in% pl$S, post_p = pl$p, full_p = full_p, liu = liu_select(zi, Q), bh = bh_select(pid, Q), ds = mirror_select(ds$M, Q), marg = bh_select(mg$p, Q), post = pl$sel, full = bh_select(full_p, Q), z_id = zi, p_id = pid)
}
## unpenalized Cox model with all 2p coefficients: Wald statistics of the interactions and likelihood ratio test of all interactions
full_wald <- function(X, Y, d) {
  s <- fs_data(X, Y, d); p <- s$p; th <- fs_fit(s, seq_len(2 * p)); se <- sqrt(diag(solve(fs_info(s, th)$H)) / s$n)[p + seq_len(p)]
  m <- cox_tv_setup(X, Y, d); lr <- 2 * (cox_tv_ll(m, th) - cox_tv_ll(m, fs_fit(s, seq_len(p)))); list(wald = th[p + seq_len(p)] / se, gamma = th[p + seq_len(p)], se = se, lr_p = pchisq(lr, p, lower.tail = FALSE))
}
full_wald_cohorts <- function(cos) do.call(rbind, lapply(cos, function(co) { A <- cohort(co); X <- scale(A$X); w <- full_wald(X, break_ties(A$Y), A$d); data.frame(cohort = co, covariate = colnames(X), wald = w$wald, gamma = w$gamma, se = w$se, full_wald = bh_select(2 * pnorm(-abs(w$wald)), Q), lr_p = w$lr_p) }))

## one row of the table of sensitivity analyses
sensitivity_row <- function(co, label, A, keep = rep(TRUE, length(A$Y)), fac = 1, g = "log") {
  X <- A$X[keep, ]; d <- A$d[keep]; k <- A$group == "clinical, continuous" | colSums(X) >= MIN_CARRIERS; X <- scale(X[, k]); n <- nrow(X); p <- ncol(X); nm <- colnames(X); Y <- break_ties(A$Y[keep]); gf <- time_function(g, Y, d); lam <- fac * t1_lambda(n, p)
  set.seed(1); r <- fs_dc_ph_tests(X, Y, d, lam, B = 1000, gfun = gf); zi <- fs_id_ph_stats(X, Y, d, lam, gfun = gf)
  cat(sprintf("%s, %s: p-values %.3f and %.2g\n", co, label, r$p_max, r$p_sum)); data.frame(cohort = co, analysis = label, n = n, D = sum(d), p = p, p_max = r$p_max, p_sum = r$p_sum, liu = paste(nm[liu_select(zi, Q)], collapse = "; "))
}
sensitivity <- function(co) { A <- cohort(co); f <- function(...) sensitivity_row(co, ...); late <- A$Y > 30 / 365.25
  R <- rbind(f("main analysis", A), f("lambda x 0.66", A, fac = .66), f("lambda x 1.5", A, fac = 1.5), f("g = 1 - KM", A, g = "KM"), f("g = rank", A, g = "rank"), f("g = identity", A, g = "identity"), f("without the first 30 days", A, late), f("without gene-gene products", cohort(co, products = FALSE)))
  rbind(R, if (co == "mds") rbind(f("without CMML and MDS/MPN", A, A$X[, "CMML_or_MPN"] < .5), f("complete cases (ANC, karyotype)", A, A$X[, "karyotype_text_missing"] < .5)) else rbind(f("without t(15;17)", A, A$X[, "t_15_17"] < .5), f("complete cases", A, A$complete))) }

## log hazard ratios by period of follow-up in the myelodysplastic syndromes cohort, from Cox models with the single covariate (marginal) and with all covariates (joint)
periods <- function() {
  A <- cohort("mds"); X <- scale(A$X); nm <- colnames(X); D <- as.data.frame(X); names(D) <- make.names(nm); D$Y <- break_ties(A$Y); D$d <- A$d; L <- survSplit(Surv(Y, d) ~ ., data = D, cut = c(0.5, 1.5, 3), episode = "per", start = "t0")
  do.call(rbind, lapply(c("Age", "logPlatelets", "RUNX1:U2AF1", "BM_blasts", "Hb", "complex", "TP53_multi", "ASXL1", "RUNX1", "SF3B1", "logANC"), function(v) {
    x <- make.names(v); for (P in 1:4) L[[paste0("z", P)]] <- L[[x]] * (L$per == P)
    f <- list(marginal = coxph(Surv(t0, Y, d) ~ z1 + z2 + z3 + z4, data = L), joint = coxph(as.formula(paste("Surv(t0, Y, d) ~ z1 + z2 + z3 + z4 +", paste(setdiff(make.names(nm), x), collapse = "+"))), data = L))
    do.call(rbind, lapply(names(f), function(m) data.frame(covariate = v, model = m, period = 1:4, est = unname(coef(f[[m]])[1:4]), se = unname(sqrt(diag(vcov(f[[m]])))[1:4])))) }))
}

## simulated outcomes for the covariates of the cohorts: mds_ph, aml_ph (every covariate has proportional hazards), mds_tv (three time-varying effects)
COHORT_SIM <- list(mds_ph = c(1:150, 1001:1350), aml_ph = c(1:300, 1001:1200), mds_tv = 5001:5200); TV <- c("Age", "logPlatelets", "RUNX1:U2AF1")
cohort_sim_setup <- function(sc) { A <- cohort(substr(sc, 1, 3)); X <- scale(A$X); s <- plasmode_setup(X, A$Y, A$d); list(X = X, lam = t1_lambda(nrow(X), ncol(X)), s = s, w = if (sc == "mds_tv") tv_setup(X, break_ties(A$Y), A$d, TV, s), tv = colnames(X) %in% TV & sc == "mds_tv") }
cohort_sim_set <- function(o, seed) {
  set.seed(seed); z <- if (is.null(o$w)) plasmode_draw(o$s) else tv_draw(o$w); X <- o$X; Y <- z$Y; d <- z$d; p <- ncol(X); f <- fs_dc_ph_tests(X, Y, d, o$lam, B = 500); zi <- fs_id_ph_stats(X, Y, d, o$lam); n2 <- function(s, k) setNames(c(sum(s), sum(s & !o$tv)), c(k, paste0(k, "_false")))
  w <- tryCatch(full_wald(X, Y, d), error = function(e) NULL)
  c(pmax = f$p_max, psum = f$p_sum, n2(gated(liu_select(zi, Q), f$p_max), "liu"), n2(gated(bh_select(2 * pnorm(-abs(zi)), Q), f$p_max), "bh"), n2(bh_select(marginal_gt_all(X, Y, d)$p, Q), "marg"),
    n2(bh_select(cox.zph(coxph(Surv(Y, d) ~ X), transform = log, terms = FALSE)$table[seq_len(p), "p"], Q), "full"), if (is.null(w)) c(fw = NA, fw_false = NA, lr_p = NA) else c(n2(bh_select(2 * pnorm(-abs(w$wald)), Q), "fw"), lr_p = w$lr_p))
}

## METABRIC with the given numbers of genes (columns of t1_data_metabric_genes.csv)
metabric_dir <- function() { d <- data_dir("DATA_METABRIC", "brca_metabric"); if (!file.exists(file.path(d, "expr_top4000.csv"))) stop("first run:  python3 code/application/extract_expression.py ", d, " ", d, call. = FALSE); d }
metabric_fit <- function(genes) { D <- metabric_data(metabric_dir(), genes); n <- nrow(D$X); p <- ncol(D$X); set.seed(20261215); Y <- D$Y + runif(n, 0, 1e-6); lam <- t1_lambda(n, p); r <- fs_dc_ph_tests(D$X, Y, D$d, lam, B = 1000); list(X = D$X, Y = Y, d = D$d, lam = lam, dc = r, z_id = fs_id_ph_stats(D$X, Y, D$d, lam)) }
metabric_row <- function(g) { f <- metabric_fit(g); nm <- colnames(f$X); j <- match("ER", nm); k <- order(-abs(f$dc$z))[1:4]; se <- 1 / sqrt(nrow(f$X) * f$dc$sig2[j]); cat(g, "genes: p-values", f$dc$p_max, signif(f$dc$p_sum, 2), "\n")
  data.frame(genes = g, p = ncol(f$X), n = nrow(f$X), D = sum(f$d), Tmax = f$dc$Tmax, p_max = f$dc$p_max, p_sum = f$dc$p_sum, er_z = f$dc$z[j], er_gamma = f$dc$z[j] * se, er_se = se, er_z_id = f$z_id[j], top = paste(sprintf("%s %.2f", nm[k], f$dc$z[k]), collapse = "; ")) }
metabric_all <- function() { f <- metabric_fit(1000); X <- f$X; Y <- f$Y; d <- f$d; n <- nrow(X); p <- ncol(X); g <- function(s) sum(gated(s, f$dc$p_max)); mg <- marginal_gt_all(X, Y, d); set.seed(20261217); pl <- postlasso_cv(X, Y, d, cap = p); set.seed(20261216); ds <- fs_ds_mirror(X, Y, d, f$lam)
  data.frame(n = n, D = sum(d), p = p, p_max = f$dc$p_max, p_sum = f$dc$p_sum, liu = g(liu_select(f$z_id, Q)), bh = g(bh_select(2 * pnorm(-abs(f$z_id)), Q)), ds = g(mirror_select(ds$M, Q)), marg = sum(bh_select(mg$p, Q)), post_in = length(pl$S), post = sum(pl$sel)) }
