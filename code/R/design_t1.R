## ===========================================================================
## Scenarios and simulation design.
## ===========================================================================

## Scenarios S0-S6 of the paper (p covariates; 1-based indices).
##   S0: global null; six prognostic effects beta = (0.6, -0.6, 0.6, -0.6, 0.6, -0.6) on X1-X6.
##   S1: gamma = 0.5 on X1, X5 (beta != 0) and X10, X15 (beta = 0, crossing hazards), log shape.
##   S2: as S1 with rho = 0.8.     S3: 40 weak violations, gamma = 0.12 on X1, X6, ..., X196.
##   S4: as S1 with a step-shaped effect (working g(t) = log t misspecified).
##   S5: as S1, but X10 and X15 cross at 0.57 t_c (their PH projections are about zero).
##   S6: joint PH; a module of 20 weak prognostic effects beta = 0.3 on X1-X20 (same sign).
t1_scenario <- function(scen, p) {
  beta <- numeric(p); gamma1 <- numeric(p); gamma2 <- numeric(p)
  rho <- 0.5; shape <- "log"; kappa <- 0.57
  if (scen == "S6") beta[1:20] <- 0.3 else beta[1:6] <- c(0.6, -0.6, 0.6, -0.6, 0.6, -0.6)
  if (scen %in% c("S1", "S2", "S4")) gamma1[c(1, 5, 10, 15)] <- 0.5
  if (scen == "S2") rho <- 0.8
  if (scen == "S3") gamma1[seq(1, min(p, 200), by = 5)] <- 0.12
  if (scen == "S4") shape <- "step"
  if (scen == "S5") { gamma1[c(1, 5)] <- 0.5; gamma2[c(10, 15)] <- 0.5 }
  pc <- scen %in% c("S1", "S2", "S4", "S5")
  list(scen = scen, rho = rho, beta = beta, gamma1 = gamma1, gamma2 = gamma2, kappa = kappa,
       shape = shape, truth = which(gamma1 != 0 | gamma2 != 0),
       prog = if (pc) c(1L, 5L) else integer(0), cross = if (pc) c(10L, 15L) else integer(0))
}

## Simulation design.
##   p = 200: S0-S6 x n in {400, 800} x censoring in {low: mu = 0.25 (about 23%), high: mu = 0.8 (about 45%)}
##   p = 1000: S0, S1, S5, S6 x n in {400, 800}, low censoring
##   R = 1000 replications for the null scenarios S0 and S6, 500 otherwise.
t1_design <- function() {
  a <- expand.grid(scen = paste0("S", 0:6), n = c(400, 800), cens = c("low", "high"), p = 200,
                   stringsAsFactors = FALSE)
  b <- expand.grid(scen = c("S0", "S1", "S5", "S6"), n = c(400, 800), cens = "low", p = 1000,
                   stringsAsFactors = FALSE)
  des <- rbind(a, b)
  des$mu <- ifelse(des$cens == "low", 0.25, 0.8)
  des$R <- ifelse(des$scen %in% c("S0", "S6"), 1000, 500)
  des$cfg <- seq_len(nrow(des))
  des$seed_gen <- 100000 * des$cfg                 # data set r of configuration cfg: set.seed(seed_gen + r)
  des$seed_an  <- 100000000 + 100000 * des$cfg     # analysis (bootstrap, data splitting, CV folds)
  rownames(des) <- NULL
  des
}

t1_lambda <- function(n, p) 0.09 * sqrt(400 / n) * sqrt(log(2 * p) / log(400))   # lambda' = lambda / 2
