## =============================================================================
## predict.R -- FPCA of Sigma_hat and empirical-Bayes prediction of latent
## trajectories (Section 3.4 of v0). Scores xi_i ~ N(0, Lambda) are predicted by
## their conditional means given the ordinal responses. The K-dimensional
## integral is computed by importance sampling from a multivariate t_5 proposal
## centred at the posterior mode with the inverse-Hessian scale.
## =============================================================================

fpca_grid <- function(S, tg, fve = 0.95, Kmax = 10) {
  w <- trap_w(tg); sw <- sqrt(w)
  e <- eigen(S * outer(sw, sw), symmetric = TRUE)
  lam <- pmax(e$values, 0); psi <- e$vectors / sw
  K <- min(which(cumsum(lam) / sum(lam) >= fve), Kmax)
  list(lambda = lam[1:K], psi = psi[, 1:K, drop = FALSE], K = K,
       lambda_all = lam, psi_all = psi, tg = tg)
}

interp_cols <- function(tg, M, x) apply(M, 2, function(col) splinefun(tg, col, "fmm")(x)) |>
  matrix(nrow = length(x))

## One subject. Phi: m x K eigenfunctions at the subject's times;
## alo/ahi: m-vectors of lower/upper thresholds for the observed categories.
.post_mean <- function(Phi, alo, ahi, lam, sigma, G, nIS = 2000) {
  K <- length(lam)
  lp <- function(x) { eta <- drop(Phi %*% x)
    pr <- G$p((ahi - eta) / sigma) - G$p((alo - eta) / sigma)
    sum(log(pmax(pr, 1e-300))) - 0.5 * sum(x^2 / lam) }
  gr <- function(x) { eta <- drop(Phi %*% x)
    u1 <- (ahi - eta) / sigma; u0 <- (alo - eta) / sigma
    pr <- pmax(G$p(u1) - G$p(u0), 1e-300)
    g1 <- ifelse(is.finite(u1), G$d(u1), 0); g0 <- ifelse(is.finite(u0), G$d(u0), 0)
    drop(crossprod(Phi, (g0 - g1) / (sigma * pr))) - x / lam }
  nlp <- function(x) -lp(x); ngr <- function(x) -gr(x)
  op <- tryCatch(optim(rep(0, K), nlp, ngr, method = "BFGS",
                       control = list(maxit = 200, reltol = 1e-10)), error = function(e) NULL)
  fallback <- is.null(op)
  if (!fallback) {                         # original path (unchanged results)
    mode <- op$par
    Hs <- tryCatch(optimHess(mode, nlp, ngr), error = function(e) NULL)
  } else {
    ## FALLBACK (v1.1): with dense data and sigma near the 0.05 floor the analytic
    ## gradient overflows (cell probabilities ~1e-300). lp itself is always
    ## finite, so optimise it with a numerical gradient, then Nelder-Mead.
    op <- tryCatch(optim(rep(0, K), nlp, method = "BFGS",
                         control = list(maxit = 500, reltol = 1e-10)), error = function(e) NULL)
    if (is.null(op) && K > 1) op <- tryCatch(optim(rep(0, K), nlp, method = "Nelder-Mead",
                         control = list(maxit = 5000, reltol = 1e-10)), error = function(e) NULL)
    mode <- if (is.null(op)) rep(0, K) else op$par
    Hs <- tryCatch(optimHess(mode, nlp), error = function(e) NULL)
  }
  Sq <- if (!is.null(Hs) && all(is.finite(Hs))) tryCatch(solve(Hs), error = function(e) NULL) else NULL
  if (is.null(Sq) || any(eigen(Sq, symmetric = TRUE, only.values = TRUE)$values <= 0)) Sq <- diag(lam, K)
  Sq <- (Sq + t(Sq)) / 2
  R <- tryCatch(chol(Sq), error = function(e) {
    ## FALLBACK (v1.1): numerically non-PD proposal scale (near-singular Hessian);
    ## use a symmetric square root with eigenvalues floored relative to the largest.
    ev <- eigen(Sq, symmetric = TRUE)
    v <- pmax(ev$values, max(ev$values) * 1e-8)
    sqrt(v) * t(ev$vectors) })             # crossprod(R) = Sq (floored)
  nu <- 5
  Tz <- matrix(rnorm(nIS * K), nIS) / sqrt(rchisq(nIS, nu) / nu)
  X <- sweep(Tz %*% R, 2, mode, "+")
  lq <- -(nu + K) / 2 * log1p(rowSums(Tz^2) / nu)
  lw <- apply(X, 1, lp) - lq; wt <- exp(lw - max(lw)); wt <- wt / sum(wt)
  ess <- 1 / sum(wt^2)
  ## FALLBACK (v1.1): a near-degenerate posterior leaves importance sampling with
  ## a handful of effective draws; the mode is then the better estimate of the mean.
  if (fallback && ess < 10) return(list(mean = mode, ess = ess))
  list(mean = drop(crossprod(X, wt)), ess = ess)
}

## Predict trajectories on tg for every subject in dat_test.
## alpha_fun(t) -> length(t) x (L-1) thresholds; fp from fpca_grid.
predict_traj <- function(dat_test, fp, alpha_fun, sigma, G, L, sigma_floor = 0.05) {
  sigma <- max(sigma, sigma_floor)
  ids <- sort(unique(dat_test$id)); Zhat <- matrix(NA, length(ids), length(fp$tg)); ess <- numeric(length(ids))
  for (ii in seq_along(ids)) {
    d <- dat_test[dat_test$id == ids[ii], ]
    Phi <- interp_cols(fp$tg, fp$psi, d$t)
    A <- cbind(-Inf, alpha_fun(d$t), Inf)
    alo <- A[cbind(seq_len(nrow(d)), d$W)]; ahi <- A[cbind(seq_len(nrow(d)), d$W + 1)]
    pm <- tryCatch(.post_mean(Phi, alo, ahi, fp$lambda, sigma, G), error = function(e) NULL)
    if (is.null(pm)) { ess[ii] <- NA; next }           # subject skipped, counted in n_pred_fail
    Zhat[ii, ] <- drop(fp$psi %*% pm$mean); ess[ii] <- pm$ess
  }
  list(Zhat = Zhat, ess = ess)
}
