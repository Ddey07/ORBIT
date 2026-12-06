## =============================================================================
## predict_krige.R -- prediction of latent trajectories by kriging the conditional mean of the latent U.
##
## Model (Gaussian working error): U_i = Z_i(T_i) + sigma * eps_i,  Z_i ~ GP(0, Sigma),  W_ij = l  iff
## alpha_{l-1}(t_ij) < U_ij <= alpha_l(t_ij).  Because Z_i(t) and U_i are jointly Gaussian and W_i is a
## function of U_i,
##     E[Z_i(t) | W_i] = E{ E[Z_i(t) | U_i] | W_i } = Sigma(t, T_i) C_i^{-1} E[U_i | W_i],
##     C_i = Sigma(T_i, T_i) + sigma^2 I,
## i.e. simple kriging applied to E[U_i | W_i], the mean of a multivariate normal N(0, C_i) truncated to the
## box  alpha_lo < U_i <= alpha_hi.  That mean has no closed form; it is computed with the exact
## Hamiltonian Monte Carlo sampler for truncated Gaussians of Pakman & Paninski (2014), run in whitened
## coordinates U = L z (C = L L'), so the box becomes linear constraints on z ~ N(0, I).
##
## Differences from predict.R (importance sampling over K FPC scores):
##   * uses the whole Sigma_hat (made PSD), not the FPCA truncated at 95% FVE;
##   * no sigma floor needed: sigma = 0 is handled exactly (a numerical nugget 1e-4 is added to C);
##   * no Laplace/t proposal, so no degeneracy when the posterior is a narrow truncated region
##     (sigma ~ 0, many observations per subject), which is where importance sampling failed.
## Only Gaussian working errors (G1); every method is fitted with G_fit = G1 in the final runs.
## =============================================================================

## ---- exact HMC for z ~ N(0, I_d) restricted to F z + g >= 0  (Pakman & Paninski 2014) ------------------
## F: q x d, g: q-vector, z0 strictly feasible. Returns n x d draws (after burn-in).
hmc_tmvn <- function(F, g, z0, n = 500, burn = 30, Tt = pi / 2, max_bounce = 5000) {
  d <- length(z0); q <- nrow(F); out <- matrix(0, n, d); z <- z0
  ff <- rowSums(F^2); eps <- 1e-10; two_pi <- 2 * pi
  for (it in seq_len(n + burn)) {
    a <- rnorm(d); b <- z; tl <- Tt; last <- 0L; nb <- 0L          # x(t) = a sin t + b cos t
    repeat {
      fa <- drop(F %*% a); fb <- drop(F %*% b)
      u <- sqrt(fa^2 + fb^2); phi <- atan2(fa, fb)                  # f'x(t) = u cos(t - phi)
      th <- rep(Inf, q); ok <- u > abs(g)                           # f'x(t) + g = 0 has roots
      if (any(ok)) {
        ac <- acos(pmin(1, -g[ok] / u[ok]))
        t1 <- (phi[ok] + ac) %% two_pi; t2 <- (phi[ok] - ac) %% two_pi
        lo <- rep(eps, sum(ok)); hi <- rep(two_pi - eps, sum(ok))
        if (last > 0L) { k <- which(which(ok) == last); if (length(k)) lo[k] <- 1e-7 }
        t1[t1 < lo | t1 > hi] <- Inf; t2[t2 < lo | t2 > hi] <- Inf
        th[ok] <- pmin(t1, t2)
      }
      j <- which.min(th); tj <- th[j]
      if (!is.finite(tj) || tj >= tl || nb >= max_bounce) {
        x <- a * sin(tl) + b * cos(tl); break
      }
      x <- a * sin(tj) + b * cos(tj); v <- a * cos(tj) - b * sin(tj)
      v <- v - 2 * sum(F[j, ] * v) / ff[j] * F[j, ]                  # reflect off the wall
      a <- v; b <- x; tl <- tl - tj; last <- j; nb <- nb + 1L
    }
    if (all(drop(F %*% x) + g >= -1e-8)) z <- x                      # guard against round-off escapes
    if (it > burn) out[it - burn, ] <- z
  }
  out
}

## compiled sampler (same algorithm and RNG stream as hmc_tmvn), built with the package (src/hmc_tmvn.cpp)
.hmc_cpp_ok <- TRUE

## ---- Sigma_hat on a grid -> PSD eigen-representation that can be evaluated at any times -----------------
cov_rep <- function(S, tg, rel_tol = 1e-10) {
  w <- trap_w(tg); sw <- sqrt(w)
  e <- eigen(((S + t(S)) / 2) * outer(sw, sw), symmetric = TRUE)
  keep <- e$values > rel_tol * max(e$values)
  list(lambda = e$values[keep], psi = e$vectors[, keep, drop = FALSE] / sw, tg = tg)
}

## E[U | W] for one subject: C = Psi_i Lambda Psi_i' + s2 I, box (alo, ahi]
.cond_mean_U <- function(C, alo, ahi, n = 500, burn = 30) {
  m <- length(alo); Lc <- t(chol(C))
  fl <- is.finite(alo); fh <- is.finite(ahi)
  F <- rbind(Lc[fl, , drop = FALSE], -Lc[fh, , drop = FALSE]); g <- c(-alo[fl], ahi[fh])
  u0 <- ifelse(fl & fh, (alo + ahi) / 2, ifelse(fl, alo + 0.5, ahi - 0.5))   # strictly inside the box
  z0 <- forwardsolve(Lc, u0)
  zbar <- if (.hmc_cpp_ok) hmc_tmvn_mean_cpp(F, g, z0, n, burn, pi / 2, 5000L) else colMeans(hmc_tmvn(F, g, z0, n = n, burn = burn))
  drop(Lc %*% zbar)
}

## Several chains of exact HMC for U ~ N(0, C) truncated to the box (alo, ahi], run in parallel (forked processes).
## Chain 1 starts at the box centre, the others at dispersed feasible points. Returns a list of n x m matrices of draws of U.
## Random numbers: set RNGkind("L'Ecuyer-CMRG") and set.seed() before calling. The draws depend on `streams`, the number of
## L'Ecuyer streams, and not on `cores`: chain k uses stream ((k - 1) mod streams) + 1, and chains that share a stream run
## one after the other on it. This reproduces parallel::mclapply(mc.cores = streams) exactly, on any machine and with any
## number of cores (including cores = 1 and Windows). The default streams = cores keeps the earlier behaviour; the SPACES
## analysis of the paper used streams = 2.
.start_u <- function(alo, ahi) { m <- length(alo); u <- runif(m); e <- rexp(m); fl <- is.finite(alo); fh <- is.finite(ahi)
  ifelse(fl & fh, ifelse(fl & fh, alo, 0) + u * ifelse(fl & fh, ahi - alo, 0), ifelse(fl, alo + e, ahi - e)) }
.cond_chains_U <- function(C, alo, ahi, n = 500, burn = 1000, chains = 4, cores = chains, streams = cores) {
  Lc <- t(chol(C)); fl <- is.finite(alo); fh <- is.finite(ahi)
  F <- rbind(Lc[fl, , drop = FALSE], -Lc[fh, , drop = FALSE]); g <- c(-alo[fl], ahi[fh])
  u0 <- ifelse(fl & fh, (alo + ahi) / 2, ifelse(fl, alo + 0.5, ahi - 0.5))
  starts <- c(list(u0), lapply(seq_len(chains - 1), function(k) .start_u(alo, ahi)))
  one <- function(k) { z0 <- forwardsolve(Lc, starts[[k]])
    Z <- if (.hmc_cpp_ok) hmc_tmvn_draws_cpp(F, g, z0, n, burn, pi / 2, 5000L) else hmc_tmvn(F, g, z0, n = n, burn = burn)
    Z %*% t(Lc) }
  streams <- max(1L, min(as.integer(streams), chains))
  if (streams < 2L) return(lapply(seq_len(chains), one))                 # as mclapply(mc.cores = 1): the current stream, in turn
  if (RNGkind()[1L] != "L'Ecuyer-CMRG") return(parallel::mclapply(seq_len(chains), one, mc.cores = streams, mc.set.seed = TRUE))
  s0 <- get(".Random.seed", envir = globalenv()); st <- vector("list", streams); s <- s0
  for (p in seq_len(streams)) { s <- parallel::nextRNGStream(s); st[[p]] <- s }
  grp <- lapply(seq_len(streams), function(p) seq(p, chains, by = streams))
  run_grp <- function(p) { assign(".Random.seed", st[[p]], envir = globalenv()); lapply(grp[[p]], one) }
  res <- if (cores >= 2L && .Platform$OS.type == "unix") parallel::mclapply(seq_len(streams), run_grp, mc.cores = min(cores, streams), mc.set.seed = FALSE)
         else lapply(seq_len(streams), run_grp)
  assign(".Random.seed", s0, envir = globalenv())                       # forked chains leave the calling stream unchanged
  out <- vector("list", chains); for (p in seq_len(streams)) out[grp[[p]]] <- res[[p]]
  out
}

## Predict Z_i on cr$tg for every test subject. alpha_fun(t) -> length(t) x (L-1) thresholds.
## tg_out: grid for the predictions (default the grid of Sigma_hat).
predict_krige <- function(dat_test, cr, alpha_fun, sigma, nugget = 1e-4, n_mc = 500, tg_out = cr$tg) {
  ids <- sort(unique(dat_test$id))
  Zhat <- matrix(NA, length(ids), length(tg_out)); fail <- logical(length(ids))
  Pout <- if (identical(tg_out, cr$tg)) cr$psi else interp_cols(cr$tg, cr$psi, tg_out)
  PL <- sweep(Pout, 2, cr$lambda, "*")                                # Psi(tg_out) Lambda
  for (ii in seq_along(ids)) {
    d <- dat_test[dat_test$id == ids[ii], ]
    Pi <- interp_cols(cr$tg, cr$psi, d$t)                            # m x K
    C <- Pi %*% (t(Pi) * cr$lambda) + diag(sigma^2 + nugget, nrow(d))
    A <- cbind(-Inf, alpha_fun(d$t), Inf)
    alo <- A[cbind(seq_len(nrow(d)), d$W)]; ahi <- A[cbind(seq_len(nrow(d)), d$W + 1)]
    mu <- tryCatch(.cond_mean_U(C, alo, ahi, n = n_mc), error = function(e) NULL)
    if (is.null(mu)) { fail[ii] <- TRUE; next }
    Zhat[ii, ] <- drop(PL %*% crossprod(Pi, solve(C, mu)))           # Sigma(t, T_i) C^{-1} E[U | W]
  }
  list(Zhat = Zhat, fail = fail)
}

## Wrapper used by the replicate functions: options(orbit.pred = "krige") (default) or "is" (predict.R).
## S: Sigma_hat on tg_S; predictions returned on tg (the 51-point evaluation grid).
predict_any <- function(dat_test, S, tg_S, afun, sigma, G, L, tg = tg_S, fve = 0.95) {
  if (getOption("orbit.pred", "krige") == "krige") {
    pr <- predict_krige(dat_test, cov_rep(S, tg_S), afun, sigma, tg_out = tg)
    list(Zhat = pr$Zhat, ess = ifelse(pr$fail, NA, 1))
  } else predict_traj(dat_test, fpca_grid(S, tg_S, fve), afun, sigma, G, L)
}
