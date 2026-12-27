## R interface of src/fast_steps.c (compiled version of the steps).
## fs_dc_ph_tests() and fs_id_ph_stats() give the results of dc_ph_tests() and id_ph_stats() of hdph_functions.R.
fs_data <- function(X, Y, d, gfun = log) {                               # subjects sorted by time; g centred and scaled over the event times
  o <- order(Y); X <- as.matrix(X)[o, , drop = FALSE]; storage.mode(X) <- "double"; Y <- Y[o]; d <- d[o]; ev <- which(d > 0); tk <- Y[ev]; g <- as.double(gfun(tk)); g <- (g - mean(g)) / sqrt(mean((g - mean(g))^2))
  list(X = X, g = g, rk = as.integer(findInterval(tk, Y, left.open = TRUE)), ev = as.integer(ev - 1L), n = nrow(X), p = ncol(X), D = length(ev), order = o)
}
fs_lasso <- function(s, pen, start = numeric(2 * s$p), tol = 1e-8) .Call("fs_lasso", s$X, s$g, s$rk, s$ev, as.double(rep_len(pen, 2 * s$p)), as.double(start), tol)     # minimizes -loglik / n + sum(pen * abs(theta))
fs_refit <- function(s, th) .Call("fs_lasso", s$X, s$g, s$rk, s$ev, ifelse(th != 0, 0, -1), as.double(th), 1e-8)                                                              # no penalty on the support, zero elsewhere
fs_info <- function(s, th) setNames(.Call("fs_info", s$X, s$g, s$rk, s$ev, as.double(th)), c("H", "U", "xbar"))
fs_nodewise <- function(H, lam, W0 = NULL, tol = 1e-8) { o <- .Call("fs_node", H, as.double(lam), W0, tol); list(W = o[[1]], sig2 = pmax(o[[2]], 1e-8)) }
fs_stats <- function(s, th, lam_w, keep = FALSE) {                       # statistics z_j at the estimate th
  h <- fs_info(s, th); w <- fs_nodewise(h$H, lam_w); z <- sqrt(s$n) * .Call("fs_num", s$X, s$g, s$rk, s$ev, as.double(th), list(w$W))[, 1] / sqrt(w$sig2); if (keep) list(z = z, W = w$W, sig2 = w$sig2, info = h) else z
}
fs_id_ph_stats <- function(X, Y, d, lam, c_lasso = 0.7, c_node = 3, gfun = log) { s <- fs_data(X, Y, d, gfun); fs_stats(s, fs_lasso(s, c_lasso * lam), c_node * lam) }
fs_dc_ph_tests <- function(X, Y, d, lam, lam_w = lam / 2, B = 500, gfun = log, refit = TRUE) {
  s <- fs_data(X, Y, d, gfun); n <- s$n; p <- s$p; th <- fs_lasso(s, lam); if (refit) th <- fs_refit(s, th); o <- fs_stats(s, th, lam_w, keep = TRUE); out <- list(z = o$z, pval = 2 * pnorm(-abs(o$z)), theta = th, sig2 = o$sig2, events = s$D)
  if (B > 0) { dX <- s$X[s$ev + 1L, , drop = FALSE] - o$info$xbar; dZ <- cbind(dX, s$g * dX); R <- sweep(dZ[, p + 1:p] - dZ %*% o$W, 2, sqrt(o$sig2), "/"); out$Tmax <- max(abs(o$z)); out$p_max <- mean(apply(abs(matrix(rnorm(B * s$D), B, s$D) %*% R) / sqrt(n), 1, max) >= out$Tmax)
    G <- crossprod(R); out$TQ <- (sum(o$z^2) - p) / sqrt(2 * max((sum(G^2) - sum(rowSums(R^2)^2)) / n^2, 1e-12)); out$p_sum <- pnorm(out$TQ, lower.tail = FALSE) }
  out
}
fs_ds_mirror <- function(X, Y, d, lam, h1 = NULL, gfun = log) {           # as dc_ds_mirror()
  n <- nrow(X); if (is.null(h1)) h1 <- sample.int(n)[seq_len(n %/% 2)]; h2 <- setdiff(seq_len(n), h1); f <- function(h) fs_dc_ph_tests(X[h, , drop = FALSE], Y[h], d[h], lam * sqrt(2), B = 0, gfun = gfun)$z; z1 <- f(h1); z2 <- f(h2)
  list(M = sign(z1 * z2) * (abs(z1) + abs(z2)), z1 = z1, z2 = z2)
}
## lasso with the tuning parameter chosen by cross-validation, in the parametrization of cv.glmnet for the data in counting-process form (as dlw_cv_exact()); fold: 1..K for the subjects in the order of the data
fs_cv <- function(s, fold, ratio = if (s$n <= 2 * s$p) 0.01 else 1e-4, nlambda = 100L, back = 10L, tol = 1e-7) setNames(.Call("fs_cv", s$X, s$g, s$rk, s$ev, as.integer(fold[s$order] - 1L), ratio, as.integer(nlambda), as.integer(back), tol), c("cvm", "index", "beta", "pen"))
