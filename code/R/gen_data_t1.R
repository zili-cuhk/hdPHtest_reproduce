## ===========================================================================
## Data generation.
##   X ~ N(0, Sigma), Sigma_jk = rho^|j-k| (AR(1));
##   log hazard ratio of X_j at time t:  beta_j + gamma1_j h1(t) + gamma2_j h2(t),
##     h1(t) = clip(log(t / t_c), -1.5, 1.5)  (shape "log")  or  -0.75 / +0.75 before / after t_c
##     (shape "step"),  h2(t) = clip(log(t / (kappa t_c)), -1.5, 1.5)  (scenario S5);
##   Weibull baseline (shape k = 1.5, scale 1), t_c = its median;
##   T by numerical inversion of the cumulative hazard (midpoint rule on 1500 cells of (0, 3],
##   linear interpolation within the cell); C = min(Exp(mu), 3).
## ===========================================================================

t1_ar1_design <- function(n, p, rho) {
  Z <- matrix(rnorm(n * p), n, p); X <- Z; s <- sqrt(1 - rho^2)
  if (p > 1) for (j in 2:p) X[, j] <- rho * X[, j - 1] + s * Z[, j]
  X
}

## event times given the unit exponential draws E (deterministic)
t1_event_times <- function(X, E, beta, gamma1, gamma2 = NULL, kappa = 0.57, shape = c("log", "step"),
                           k = 1.5, lam = 1, admin = 3, clipL = 1.5, ngrid = 1500) {
  shape <- match.arg(shape)
  X <- as.matrix(X); n <- nrow(X); tc <- (log(2) / lam)^(1 / k)
  grid <- seq(0, admin, length.out = ngrid + 1)[-1]; dt <- grid[2] - grid[1]; mid <- grid - dt / 2
  a <- drop(X %*% beta); c1 <- drop(X %*% gamma1)
  h1 <- if (shape == "log") pmin(pmax(log(mid / tc), -clipL), clipL) else ifelse(mid <= tc, -0.75, 0.75)
  lp <- outer(c1, h1) + a                                   # n x ngrid linear predictor
  if (!is.null(gamma2) && any(gamma2 != 0)) {
    h2 <- pmin(pmax(log(mid / (kappa * tc)), -clipL), clipL)
    lp <- lp + outer(drop(X %*% gamma2), h2)
  }
  Lam <- exp(lp) * rep(lam * k * mid^(k - 1), each = n) * dt  # hazard x cell width
  for (j in 2:ngrid) Lam[, j] <- Lam[, j - 1] + Lam[, j]      # cumulative hazard at the grid points
  cnt <- rowSums(Lam < E)                                     # number of grid points with Lambda < E
  Tt <- rep(Inf, n); ok <- which(cnt < ngrid)
  if (length(ok)) {
    j <- cnt[ok] + 1                                          # first grid point with Lambda >= E
    prevL <- ifelse(cnt[ok] > 0, Lam[cbind(ok, pmax(cnt[ok], 1))], 0)
    curL <- Lam[cbind(ok, j)]
    Tt[ok] <- grid[j] - dt + ((E[ok] - prevL) / pmax(curL - prevL, 1e-300)) * dt
  }
  Tt
}

## one data set; the covariates are recorded to 'xdigits' decimals (smaller data files) and the
## event times are generated from the recorded covariates, so the stored data follow the model.
t1_generate <- function(n, sc, mu, admin = 3, xdigits = 3) {
  p <- length(sc$beta)
  X <- t1_ar1_design(n, p, sc$rho)
  if (!is.null(xdigits)) X <- round(X * 10^xdigits) / 10^xdigits
  E <- rexp(n); Craw <- rexp(n, rate = mu)
  Tt <- t1_event_times(X, E, sc$beta, sc$gamma1, sc$gamma2, sc$kappa, sc$shape, admin = admin)
  C <- pmin(Craw, admin)
  list(X = X, Y = pmin(Tt, C), d = as.numeric(Tt <= C))
}

## compact storage: covariates as integers (x 10^xdigits)
t1_pack <- function(dat, xdigits = 3) {
  Xi <- round(dat$X * 10^xdigits); storage.mode(Xi) <- "integer"
  list(Xi = Xi, xdigits = xdigits, Y = dat$Y, d = dat$d)
}
t1_unpack <- function(obj) list(X = obj$Xi / 10^obj$xdigits, Y = obj$Y, d = obj$d)
