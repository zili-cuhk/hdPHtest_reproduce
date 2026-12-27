## Simulated outcomes for the covariates of a cohort.
## plasmode_setup / plasmode_draw: every covariate has proportional hazards; event times from the Cox model with the cross-validated
## lasso estimate of beta and its Breslow baseline, censoring times from the Kaplan-Meier estimate of the censoring distribution.
plasmode_setup <- function(X, Y, d, seed = 1) {
  set.seed(seed); Y <- Y + runif(length(Y), 0, 1e-6)
  cv <- glmnet::cv.glmnet(X, survival::Surv(Y, d), family = "cox"); b <- as.numeric(as.matrix(stats::coef(cv, s = "lambda.min"))); lp <- drop(X %*% b)
  o <- order(Y); t <- Y[o]; r <- rev(cumsum(rev(exp(lp[o])))); H <- cumsum(d[o] / r)
  G <- cumprod(1 - (1 - d[o]) / rev(seq_along(o)))                                   # survival function of the censoring time
  list(X = X, b = b, lp = lp, t = t, H = H, G = G, ev = d[o] == 1)
}
draw_censoring <- function(s, n) {
  u <- runif(n); tc <- s$t[!s$ev]; Gc <- s$G[!s$ev]; k <- pmin(pmax(findInterval(-u, -Gc) + 1, 1), length(tc)); tc[k]
}
plasmode_draw <- function(s) {
  n <- length(s$lp); e <- rexp(n) / exp(s$lp); te <- s$t[s$ev]; He <- s$H[s$ev]
  k <- findInterval(e, He, left.open = TRUE) + 1                                     # first event time with cumulative hazard >= e
  T <- ifelse(k > length(te), Inf, te[pmin(k, length(te))]); C <- draw_censoring(s, n)
  T <- T + runif(n, 0, 1e-4); C <- C + runif(n, 0, 1e-4)
  list(Y = pmin(T, C), d = as.numeric(T <= C))
}

## Time-varying effects beta_j + gamma_j g(t) for the covariates in tv, constant effects for the other covariates selected by the lasso.
## Y, d: observed data; s: result of plasmode_setup (selected covariates and censoring distribution).
tv_setup <- function(X, Y, d, tv, s) {
  p <- ncol(X); n <- nrow(X); m <- fs_data(X, Y, d); j <- match(tv, colnames(X))
  S <- sort(unique(c(which(s$b != 0), j, p + j))); th <- fs_fit(m, S)
  a <- drop(X %*% th[1:p]); b <- drop(X %*% th[p + 1:p]); o <- order(Y); ev <- which(d[o] == 1); g <- m$g
  dL <- vapply(seq_along(ev), function(k) { i <- o[ev[k]:n]; 1 / sum(exp(a[i] + g[k] * b[i])) }, 0)      # Breslow increments
  H <- t(apply(exp(outer(b, g) + a) * rep(dL, each = n), 1, cumsum))                                    # cumulative hazard of each subject
  list(tk = Y[o][ev], H = H, s = s, gamma = setNames(th[p + j], tv), beta = setNames(th[j], tv), nonzero = length(S))
}
tv_draw <- function(w) {
  n <- nrow(w$H); e <- rexp(n); k <- rowSums(w$H < e) + 1
  T <- ifelse(k > length(w$tk), Inf, w$tk[pmin(k, length(w$tk))]) + runif(n, 0, 1e-4); C <- draw_censoring(w$s, n) + runif(n, 0, 1e-4)
  list(Y = pmin(T, C), d = as.numeric(T <= C))
}
