## ===========================================================================
## Simultaneous inference on the proportional-hazards (PH) assumption
## in a high-dimensional Cox model -- methods.
##
## Working model:  lambda(t | X) = lambda0(t) exp{ X'beta + gtil(t) X'gamma },
##   gtil(t) = (g(t) - mean_k g(t_k)) / sd_k g(t_k)  (centred and scaled at the event times),
##   g(t) = log t.  H0j: gamma_j = 0, i.e. covariate j has proportional hazards.
##
## These are the functions of the method written in R.  The simulations use the compiled version (src/fast_steps.c, fast_steps.R), which solves the same problems;
## the results agree to about 1e-5.
## Packages: Matrix (sparse products in the nodewise step), survival and glmnet
## (comparators).
## ===========================================================================

sd_pop <- function(x) sqrt(mean((x - mean(x))^2))      # divisor n

## ----- Cox model with the time interactions X_j gtil(t) ------------------------
cox_tv_setup <- function(X, Y, d, gfun = log, center = TRUE, scale = TRUE) {
  X <- as.matrix(X); storage.mode(X) <- "double"
  ev <- which(d > 0); ev <- ev[order(Y[ev])]
  tk <- Y[ev]; D <- length(ev)
  g <- gfun(tk)
  gbar <- if (center) mean(g) else 0
  gsd  <- if (scale) sd_pop(g) else 1
  risk <- outer(tk, Y, "<=")                            # D x n, risk[k, i] = 1(Y_i >= t_k)
  list(X = X, n = nrow(X), p = ncol(X), ev = ev, tk = tk, D = D,
       out = which(!risk),                              # positions outside the risk sets
       evpos = cbind(seq_len(D), ev),                   # position of the failing subject
       g = (g - gbar) / gsd, gbar = gbar, gsd = gsd)
}

## linear predictor eta[k, i] = x_i'beta + g_k x_i'gamma on the risk sets, -Inf elsewhere
cox_tv_eta <- function(m, theta) {
  p <- m$p
  a <- drop(m$X %*% theta[1:p]); b <- drop(m$X %*% theta[p + (1:p)])
  eta <- outer(m$g, b) + rep(a, each = m$D)
  eta[m$out] <- -Inf
  eta
}
rowmax <- function(A) A[cbind(seq_len(nrow(A)), max.col(A, ties.method = "first"))]

## log partial likelihood (not divided by n)
cox_tv_ll <- function(m, theta) {
  eta <- cox_tv_eta(m, theta); mx <- rowmax(eta)
  sum(eta[m$evpos] - mx - log(rowSums(exp(eta - mx))))
}

## log partial likelihood, score, risk-set probabilities Pi (D x n), weighted means of X
## (D x p) and Schoenfeld residuals of X (D x p)
cox_tv_eval <- function(m, theta) {
  eta <- cox_tv_eta(m, theta); mx <- rowmax(eta)
  w <- exp(eta - mx); S0 <- rowSums(w); Pi <- w / S0
  xbar <- Pi %*% m$X
  ll <- sum(eta[m$evpos] - mx - log(S0))
  dX <- m$X[m$ev, , drop = FALSE] - xbar
  list(ll = ll, grad = c(colSums(dX), colSums(m$g * dX)), Pi = Pi, xbar = xbar, dX = dX)
}

## FISTA with backtracking for  -ll/n + lam * sum(pen * |theta|)  ;
## pen = 1e6 keeps a coordinate at zero.
cox_tv_lasso <- function(m, lam, theta0 = NULL, pen = NULL, maxit = 3000, tol = 1e-7) {
  d <- 2 * m$p; n <- m$n
  th <- if (is.null(theta0)) numeric(d) else theta0
  pm <- if (is.null(pen)) rep(1, d) else pen
  y <- th; tk <- 1; L <- 1; iters <- maxit; conv <- FALSE
  for (it in seq_len(maxit)) {
    e <- cox_tv_eval(m, y); fy <- -e$ll / n; gy <- -e$grad / n
    repeat {
      z <- y - gy / L
      z <- sign(z) * pmax(abs(z) - lam * pm / L, 0)
      if (-cox_tv_ll(m, z) / n <= fy + sum(gy * (z - y)) + 0.5 * L * sum((z - y)^2) + 1e-12) break
      L <- 2 * L
    }
    tk1 <- (1 + sqrt(1 + 4 * tk * tk)) / 2
    y <- z + ((tk - 1) / tk1) * (z - th)
    if (max(abs(z - th)) < tol) { th <- z; iters <- it; conv <- TRUE; break }
    th <- z; tk <- tk1; L <- 0.9 * L
  }
  attr(th, "iters") <- iters; attr(th, "converged") <- conv
  th
}

## (1/n) x negative Hessian of the log partial likelihood (block structure Z_ik = (X_i, g_k X_i))
cox_tv_information <- function(m, theta, e = NULL) {
  if (is.null(e)) e <- cox_tv_eval(m, theta)
  X <- m$X; g <- m$g; Pi <- e$Pi; xb <- e$xbar
  c0 <- colSums(Pi); c1 <- colSums(g * Pi); c2 <- colSums(g^2 * Pi)
  Hbb <- crossprod(X, c0 * X) - crossprod(xb)
  Hbg <- crossprod(X, c1 * X) - crossprod(xb, g * xb)
  Hgg <- crossprod(X, c2 * X) - crossprod(xb, g^2 * xb)
  H <- rbind(cbind(Hbb, Hbg), cbind(t(Hbg), Hgg)) / m$n
  (H + t(H)) / 2
}

## A %*% S for a dense A and a matrix S with few nonzero entries (exact; uses Matrix)
dense_times_sparse <- function(A, S, max_density = 0.25) {
  nz <- which(S != 0)
  if (length(nz) == 0) return(matrix(0, nrow(A), ncol(S)))
  if (length(nz) > max_density * length(S)) return(A %*% S)
  r <- nrow(S)
  Sp <- Matrix::sparseMatrix(i = (nz - 1L) %% r + 1L, j = (nz - 1L) %/% r + 1L, x = S[nz], dims = dim(S))
  as.matrix(A %*% Sp)
}

## nodewise decorrelation for all gamma_j at once (masked FISTA):
##   w_j = argmin_w 0.5 w'Hw - w'H[, p+j] + lam ||w||_1  subject to w[p+j] = 0,
##   sigma2_j = H[p+j, p+j] - w_j'H[, p+j].
## restart = FALSE: plain FISTA.
## restart = TRUE (default): the same iterations with the gradient-based adaptive restart of
##   O'Donoghue and Candes (2015), column by column.  Same minimizer, about five times fewer
##   iterations.
## sparse = TRUE computes H %*% Y with a sparse Y (same arithmetic, much faster for large p).
nodewise_gamma <- function(H, p, lam, tol = 1e-8, sparse = TRUE, restart = TRUE,
                           maxit = if (restart) 5000 else 2000) {
  d <- 2 * p; dg <- cbind(p + (1:p), 1:p)
  mask <- matrix(1, d, p); mask[dg] <- 0
  B <- H[, (p + 1):d, drop = FALSE] * mask
  L <- max(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
  W <- matrix(0, d, p); Yv <- W; iters <- maxit; conv <- FALSE
  t <- if (restart) rep(1, p) else 1
  for (it in seq_len(maxit)) {
    HY <- if (sparse) dense_times_sparse(H, Yv) else H %*% Yv
    Z <- Yv - (HY - B) / L
    Z <- sign(Z) * pmax(abs(Z) - lam / L, 0) * mask
    if (restart) {
      if (max(abs(Z - W)) < tol) { W <- Z; iters <- it; conv <- TRUE; break }
      rs <- colSums((Yv - Z) * (Z - W)) > 0          # momentum points uphill: restart this column
      t1 <- (1 + sqrt(1 + 4 * t * t)) / 2
      mom <- ifelse(rs, 0, (t - 1) / t1)
      Yv <- Z + rep(mom, each = d) * (Z - W)
      t <- ifelse(rs, 1, t1); W <- Z
    } else {
      t1 <- (1 + sqrt(1 + 4 * t * t)) / 2
      Yv <- Z + ((t - 1) / t1) * (Z - W)
      if (max(abs(Z - W)) < tol) { W <- Z; iters <- it; conv <- TRUE; break }
      W <- Z; t <- t1
    }
  }
  list(W = W, sig2 = diag(H)[(p + 1):d] - colSums(W * B), iters = iters, converged = conv, L = L)
}

## The proposed procedure (Steps 1-4 of the paper):
##   lasso -> refit on the support -> information -> nodewise decorrelation -> decorrelated
##   scores z_j; max test (Gaussian multiplier bootstrap on the event-level decorrelated
##   Schoenfeld residuals) and studentized sum test (U-statistic estimate of tr(Sigma^2)).
## Xi: optional B x D matrix of multiplier draws.
dc_ph_tests <- function(X, Y, d, lam, lam_w = lam / 2, B = 500, Xi = NULL, refit = TRUE,
                        center = TRUE, scale = TRUE, gfun = log, sparse = TRUE, restart = TRUE,
                        return_all = FALSE) {
  m <- cox_tv_setup(X, Y, d, gfun, center, scale); n <- m$n; p <- m$p
  th <- cox_tv_lasso(m, lam); it1 <- attr(th, "iters"); cv1 <- attr(th, "converged")
  if (refit) {
    S <- which(th != 0); pm <- rep(1e6, 2 * p); pm[S] <- 0
    th <- cox_tv_lasso(m, lam, theta0 = as.numeric(th), pen = pm)
  }
  it2 <- attr(th, "iters"); cv2 <- attr(th, "converged"); th <- as.numeric(th)
  ef <- cox_tv_eval(m, th)
  H  <- cox_tv_information(m, th, ef)
  nw <- nodewise_gamma(H, p, lam_w, sparse = sparse, restart = restart)
  W <- nw$W; sig2 <- pmax(nw$sig2, 1e-8)
  z <- numeric(p)
  for (j in 1:p) {
    if (th[p + j] != 0) { thj <- th; thj[p + j] <- 0; gj <- cox_tv_eval(m, thj)$grad } else gj <- ef$grad
    U <- gj / n
    z[j] <- sqrt(n) * (U[p + j] - sum(W[, j] * U)) / sqrt(sig2[j])
  }
  out <- list(z = z, pval = 2 * pnorm(-abs(z)), theta = th, sig2 = sig2, events = m$D,
              iters = c(lasso = it1, refit = it2, nodewise = nw$iters),
              converged = c(lasso = cv1, refit = cv2, nodewise = nw$converged))
  if (B > 0 || !is.null(Xi)) {
    Mw <- -W; Mw[cbind(p + (1:p), 1:p)] <- Mw[cbind(p + (1:p), 1:p)] + 1    # 2p x p
    R <- dense_times_sparse(cbind(ef$dX, m$g * ef$dX), Mw)                    # D x p
    R <- sweep(R, 2, sqrt(sig2), "/")
    if (is.null(Xi)) Xi <- matrix(rnorm(B * m$D), B, m$D)
    Zb <- (Xi %*% R) / sqrt(n)
    out$Tmax <- max(abs(z)); out$Tmax_boot <- apply(abs(Zb), 1, max)
    out$p_max <- mean(out$Tmax_boot >= out$Tmax)
    out$Q <- sum(z^2)
    G <- crossprod(R); rk2 <- rowSums(R^2)
    out$tr2_U <- (sum(G^2) - sum(rk2^2)) / n^2
    out$tr2_plugin <- sum(G^2) / n^2
    out$TQ <- (out$Q - p) / sqrt(2 * max(out$tr2_U, 1e-12))
    out$p_sum <- pnorm(out$TQ, lower.tail = FALSE)
  }
  if (return_all) out <- c(out, list(H = H, W = W, model = m))
  out
}

## ----- selection rules ----------------------------------------------------------
bh_select <- function(pv, q) p.adjust(pv, "BH") <= q

## Liu (2013): truncated threshold for (asymptotically) N(0,1) statistics
liu_select <- function(z, q) {
  p <- length(z); a <- abs(z)
  bp <- sqrt(2 * log(p) - 2 * log(log(p)))
  for (t in c(sort(a[a <= bp]), bp)) {            # the ratio decreases between two observed values, so the infimum over [0, b_p] is found at the observed values and at b_p
    if (2 * p * pnorm(t, lower.tail = FALSE) / max(sum(a >= t), 1) <= q) return(a >= t)
  }
  a >= sqrt(2 * log(p))
}

## mirror-statistic rule of Dai et al. (2023); plus = FALSE is their rule (no "+1")
mirror_select <- function(M, q, plus = FALSE) {
  for (t in sort(abs(M[M != 0]))) {
    if ((sum(M < -t) + plus) / max(sum(M > t), 1) <= q) return(M > t)
  }
  rep(FALSE, length(M))
}

## Step 4b: statistics for the identification.  Decorrelated scores as in dc_ph_tests(), from the lasso with 0.7 lam without the refit
## and with the nodewise tuning parameter 3 lam.  The global tests (Step 4a) use dc_ph_tests() with its defaults.
id_ph_stats <- function(X, Y, d, lam, c_lasso = 0.7, c_node = 3, ...)
  dc_ph_tests(X, Y, d, c_lasso * lam, lam_w = c_node * lam, B = 0, refit = FALSE, ...)$z

## data splitting: decorrelated statistics on two halves with lambda * sqrt(2), mirror statistics.
## h1: optional indices of the first half (used by the tests); otherwise a random split.
## The statistics are those of the global tests: with id_ph_stats() the signal that the weaker correction leaves in the neighbours of a non-PH covariate
## has the same sign in both halves, and the FDR of the mirror statistics is far above the target (Section S7.8).
dc_ds_mirror <- function(X, Y, d, lam, h1 = NULL, ...) {
  n <- nrow(X)
  if (is.null(h1)) { idx <- sample.int(n); h1 <- idx[seq_len(n %/% 2)] }
  h2 <- setdiff(seq_len(n), h1)
  o1 <- dc_ph_tests(X[h1, , drop = FALSE], Y[h1], d[h1], lam * sqrt(2), B = 0, ...)
  o2 <- dc_ph_tests(X[h2, , drop = FALSE], Y[h2], d[h2], lam * sqrt(2), B = 0, ...)
  list(M = sign(o1$z * o2$z) * (abs(o1$z) + abs(o2$z)), z1 = o1$z, z2 = o2$z)
}

## ----- comparators ---------------------------------------------------------------
## (i) Marg-GT: univariate Cox model for each covariate and the 1-df score test for adding
##     X_j g(t) (the Grambsch-Therneau-type test of survival::cox.zph); all covariates at once.
marginal_gt_all <- function(X, Y, d, gfun = log, maxit = 30, tol = 1e-10) {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X)
  o <- order(-Y); Xs <- X[o, , drop = FALSE]; ev <- which(d[o] > 0)
  csum <- function(A) { A <- apply(A, 2, cumsum); dim(A) <- c(n, p); A[ev, , drop = FALSE] }
  pieces <- function(b) {
    A <- Xs * rep(b, each = n); A <- A - rep(apply(A, 2, max), each = n); E <- exp(A)
    S0 <- csum(E); S1 <- csum(E * Xs); S2 <- csum(E * Xs * Xs)
    xb <- S1 / S0
    list(xb = xb, V = S2 / S0 - xb^2)
  }
  b <- numeric(p); active <- rep(TRUE, p)
  for (it in seq_len(maxit)) {             # Newton for each covariate; stops covariate-wise
    s <- pieces(b)
    st <- colSums(Xs[ev, , drop = FALSE] - s$xb) / colSums(s$V)
    b[active] <- b[active] + st[active]
    active <- active & abs(st) >= tol
    if (!any(active)) break
  }
  s <- pieces(b); g <- gfun(Y[o][ev])
  Ug <- colSums(g * (Xs[ev, , drop = FALSE] - s$xb))
  Veff <- colSums(g^2 * s$V) - colSums(g * s$V)^2 / colSums(s$V)
  stat <- Ug^2 / Veff
  list(stat = stat, p = pchisq(stat, 1, lower.tail = FALSE), beta = b)
}

## (ii) multivariable Cox fit (Newton, Breslow) and per-covariate 1-df score tests for X_j g(t)
cox_gt_multi <- function(X, Y, d, gfun = log, maxit = 60, tol = 1e-9) {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X)
  o <- order(-Y); Xs <- X[o, , drop = FALSE]; ev <- which(d[o] > 0)
  jj <- rep(1:p, times = p); ll <- rep(1:p, each = p)          # column (j,l) <-> j + p(l-1)
  XX <- Xs[, jj, drop = FALSE] * Xs[, ll, drop = FALSE]        # n x p^2
  pieces <- function(beta) {
    eta <- drop(Xs %*% beta); w <- exp(eta - max(eta))
    S0 <- cumsum(w)[ev]
    S1 <- matrix(apply(w * Xs, 2, cumsum), n, p)[ev, , drop = FALSE]
    S2 <- matrix(apply(w * XX, 2, cumsum), n, p * p)[ev, , drop = FALSE]
    xb <- S1 / S0
    list(xb = xb, S2 = S2 / S0)
  }
  info <- function(pc, wk) {                                     # sum_k wk V_k
    matrix(colSums(wk * pc$S2), p, p) - crossprod(pc$xb, wk * pc$xb)
  }
  beta <- numeric(p)
  for (it in seq_len(maxit)) {
    pc <- pieces(beta)
    U <- colSums(Xs[ev, , drop = FALSE] - pc$xb)
    st <- solve(info(pc, rep(1, length(ev))) + 1e-8 * diag(p), U); beta <- beta + st
    if (max(abs(st)) < tol) break
  }
  pc <- pieces(beta); g <- gfun(Y[o][ev])
  Ug <- colSums(g * (Xs[ev, , drop = FALSE] - pc$xb))
  Ibb <- info(pc, rep(1, length(ev))); Ibg <- info(pc, g); Igg <- info(pc, g^2)
  Veff <- Igg - t(Ibg) %*% solve(Ibb, Ibg)
  stat <- Ug^2 / diag(Veff)
  list(stat = stat, p = pchisq(stat, 1, lower.tail = FALSE), beta = beta)
}

## (iii) PostLasso (fixed lambda): PH lasso with the lambda of Step 1, refit + score
##       tests (ii) for the selected covariates, BH among them.  The PH lasso is the FISTA of
##       cox_tv_lasso with gamma forced to zero; with gamma = 0 the
##       iterates do not involve the time interactions, so the PH partial likelihood is
##       evaluated directly (same iterates, much cheaper).
cox_ph_setup <- function(X, Y, d) {
  o <- order(-Y); list(Xs = as.matrix(X)[o, , drop = FALSE], ev = which(d[o] > 0), n = nrow(X), p = ncol(X))
}
cox_ph_eval <- function(s, b, grad = TRUE) {
  eta <- drop(s$Xs %*% b); mx <- max(eta); w <- exp(eta - mx); S0 <- cumsum(w)
  ll <- sum(eta[s$ev] - log(S0[s$ev]) - mx)
  if (!grad) return(ll)
  S1 <- matrix(apply(w * s$Xs, 2, cumsum), s$n, s$p)[s$ev, , drop = FALSE]
  list(ll = ll, grad = colSums(s$Xs[s$ev, , drop = FALSE] - S1 / S0[s$ev]))
}
cox_ph_lasso <- function(X, Y, d, lam, maxit = 3000, tol = 1e-7) {
  s <- cox_ph_setup(X, Y, d); n <- s$n
  th <- numeric(s$p); y <- th; tk <- 1; L <- 1
  for (it in seq_len(maxit)) {
    e <- cox_ph_eval(s, y); fy <- -e$ll / n; gy <- -e$grad / n
    repeat {
      z <- y - gy / L
      z <- sign(z) * pmax(abs(z) - lam / L, 0)
      if (-cox_ph_eval(s, z, FALSE) / n <= fy + sum(gy * (z - y)) + 0.5 * L * sum((z - y)^2) + 1e-12) break
      L <- 2 * L
    }
    tk1 <- (1 + sqrt(1 + 4 * tk * tk)) / 2
    y <- z + ((tk - 1) / tk1) * (z - th)
    if (max(abs(z - th)) < tol) { th <- z; break }
    th <- z; tk <- tk1; L <- 0.9 * L
  }
  th
}
lasso_ph_support <- function(X, Y, d, lam, cap = Inf) {
  b <- cox_ph_lasso(X, Y, d, lam); S <- which(b != 0)
  if (length(S) > cap) S <- S[order(-abs(b[S]))[1:cap]]
  sort(S)
}
postlasso_fixed <- function(X, Y, d, lam, q = 0.1, cap = Inf) {
  p <- ncol(X); S <- lasso_ph_support(X, Y, d, lam, cap); pv <- rep(NA_real_, p); sel <- rep(FALSE, p)
  if (length(S)) {
    pv[S] <- cox_gt_multi(X[, S, drop = FALSE], Y, d)$p
    sel[S[bh_select(pv[S], q)]] <- TRUE
  }
  list(S = S, p = pv, sel = sel)
}

## (iv) PostLasso-CV with its own standard tuning: glmnet PH lasso with lambda.min of
##      cv.glmnet (10 folds, partial-likelihood deviance), coxph refit,
##      survival::cox.zph (g(t) = log t) for the selected covariates, BH among them.
## cap: at most this many of the selected covariates are kept (those with the largest coefficients).
postlasso_refit <- function(X, Y, d, S, q = 0.1) {          # coxph refit of the covariates S, cox.zph, BH; p: p-values, sel: discoveries
  if (!length(S)) return(list(p = numeric(0), sel = integer(0), ok = TRUE))
  p <- tryCatch({
    df <- data.frame(Y = Y, d = d, X[, S, drop = FALSE])
    fit <- survival::coxph(survival::Surv(Y, d) ~ ., data = df, x = TRUE)
    tab <- survival::cox.zph(fit, transform = function(t) log(t), terms = FALSE)$table
    tab[rownames(tab) != "GLOBAL", "p"]
  }, error = function(e) NULL)
  if (is.null(p)) return(list(p = rep(NA_real_, length(S)), sel = integer(0), ok = FALSE))
  list(p = p, sel = S[bh_select(p, q)], ok = TRUE)
}
postlasso_cv <- function(X, Y, d, q = 0.1, cap = Inf, nfolds = 10) {
  p <- ncol(X); pv <- rep(NA_real_, p); sel <- rep(FALSE, p)
  cv <- tryCatch(glmnet::cv.glmnet(X, survival::Surv(Y, d), family = "cox", nfolds = nfolds),
                 error = function(e) NULL)
  if (is.null(cv)) return(list(S = integer(0), p = pv, sel = sel, lambda = NA_real_, ok = FALSE))
  b <- as.numeric(as.matrix(stats::coef(cv, s = "lambda.min"))); S <- which(b != 0)
  if (length(S) > cap) S <- S[order(-abs(b[S]))[1:cap]]
  S <- sort(S); r <- postlasso_refit(X, Y, d, S, q); pv[S] <- r$p; sel[r$sel] <- TRUE
  list(S = S, p = pv, sel = sel, lambda = cv$lambda.min, ok = r$ok)
}
