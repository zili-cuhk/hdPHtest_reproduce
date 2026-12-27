## Comparators that are not in hdph_functions.R.
##   Full-GT:  the Grambsch-Therneau test of survival::cox.zph (g(t) = log t, one test per covariate) in the Cox model with all covariates.
##   DL-Wald:  the debiased lasso of Yu, Bradic and Samworth (2021, Statistica Sinica) in the working model with the 2p covariates (X_i, g(t) X_i): cross-validated lasso with folds formed by
##             subject, CLIME estimate Theta of the inverse of V = R'R / n with ten-fold cross-validation (package flare), b = beta + Theta l'(beta), and Wald statistics for gamma_j.
##             The sequence of tuning parameters of the lasso ends at 0.01 (n <= 2p) or 0.0001 times its largest value, as in glmnet.

fullgt_test <- function(X, Y, d) {
  X <- as.matrix(X); colnames(X) <- paste0("x", seq_len(ncol(X)))
  df <- data.frame(Y = Y, d = d, X); nwarn <- 0
  fit <- withCallingHandlers(survival::coxph(survival::Surv(Y, d) ~ ., data = df),
                             warning = function(w) { nwarn <<- nwarn + 1; invokeRestart("muffleWarning") })
  tab <- survival::cox.zph(fit, transform = function(t) log(t), terms = FALSE)$table
  list(p = unname(tab[colnames(X), "p"]), stat = unname(tab[colnames(X), "chisq"]), nwarn = nwarn,
       iter = fit$iter)
}

## event-time residuals R (D x 2p), V = R'R / n and the score divided by n, at beta
dlw_pieces <- function(m, beta) {
  ef <- cox_tv_eval(m, beta)
  R <- cbind(ef$dX, m$g * ef$dX)
  list(R = R, V = crossprod(R) / m$n, score = ef$grad / m$n)
}
## debiased estimate and Wald statistics for gamma given Theta
dlw_debias <- function(m, beta, Theta, pc = dlw_pieces(m, beta)) {
  p <- m$p; jj <- p + seq_len(p)
  b <- beta + drop(Theta %*% pc$score)
  th <- diag(Theta)[jj]
  z <- ifelse(th > 0, b[jj] / sqrt(pmax(th, 1e-300) / m$n), NA_real_)
  list(b = b, z = z, pval = 2 * pnorm(-abs(z)))
}
