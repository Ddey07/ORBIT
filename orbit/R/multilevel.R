## =============================================================================
## multilevel.R -- multilevel ORBIT (manuscript, Section "Multilevel dependence"):
##   U_ijk = Z_i(t_ijk) + X_ij(t_ijk) + sigma * eps_ijk,  child i, visit (day) j, measurement k,
##   Z_i ~ GP(0, Sigma_Z) (child level), X_ij ~ GP(0, Sigma_X) (day level), Sigma_Z(t,t) + Sigma_X(t,t) = 1.
## Within-visit pairs (same day, k != k'):  E[W~ W~'] = B_{t,s,sigma}{ Sigma_Z + Sigma_X }
## Between-visit pairs (same child, j != j'): E[W~ W~'] = B_{t,s,sigma}{ Sigma_Z }
##
## ml_two_step(): two-step estimator of the manuscript (smooth both cross-product surfaces by tensor P-splines
##   with REML; noise from the within-visit diagonal; invert both bridges; Sigma_X = Sigma - Sigma_Z; smooth,
##   symmetrize and truncate each; normalize jointly by v(t) = K_Z(t,t) + K_X(t,t)).
## ml_joint(): joint estimator for minimum gaps (paragraph "Minimum gaps"): low-rank analytic factors
##   g^Z (rank rZ) and g^X (rank rX) normalized jointly, u = [g^Z, g^X] / ||[g^Z, g^X]||, fitted with c = 1/(1+s^2)
##   to both pair types: within rho = c u(a).u(b), between rho = c u_Z(a).u_Z(b); penalty on the normalized factors.
## predict_ml(): E[Z_i(t) | W_i] and E[X_ij(t) | W_i] by kriging E[U_i | W_i] (exact HMC), all answers of a child.
## Data: data.frame(child, id (= child-day), t in [0, 1], W in 1..L).
## =============================================================================

ml_pairs <- function(dat, resid) {
  sp <- split(seq_len(nrow(dat)), dat$child); sp <- sp[lengths(sp) >= 2]
  idx <- do.call(rbind, lapply(sp, function(i) { g <- expand.grid(a = i, b = i); g[g$a != g$b, ] }))
  same <- dat$id[idx$a] == dat$id[idx$b]
  data.frame(a = idx$a, b = idx$b, t1 = dat$t[idx$a], t2 = dat$t[idx$b], y = resid[idx$a] * resid[idx$b],
             type = ifelse(same, "w", "b"))
}

ml_smooth <- function(pr, tg, kC) {
  f <- bam(y ~ te(t1, t2, bs = "ps", k = c(kC, kC)), data = pr, method = "fREML", discrete = TRUE)
  C <- matrix(predict(f, newdata = expand.grid(t1 = tg, t2 = tg)), length(tg)); (C + t(C)) / 2
}

ml_psd_smooth <- function(R, tg, kS) {          # smooth all grid values, symmetrize, drop negative eigenvalues
  df <- data.frame(t1 = rep(tg, length(tg)), t2 = rep(tg, each = length(tg)), y = as.vector(R))
  fit <- gam(y ~ te(t1, t2, bs = "ps", k = c(kS, kS)), data = df, method = "REML")
  S <- matrix(predict(fit, newdata = expand.grid(t1 = tg, t2 = tg)), length(tg)); S <- (S + t(S)) / 2
  e <- eigen(S, symmetric = TRUE); e$vectors %*% (pmax(e$values, 0) * t(e$vectors))
}

ml_two_step <- function(dat, L, G, tg = seq(0, 1, length.out = 51), phat, kC = 20, kS = 10,
                        sigma_coarse = seq(0, 4, by = 0.05)) {
  ng <- length(tg); P <- phat$p(tg); w <- trap_w(tg)
  pr <- ml_pairs(dat, dat$W - (L - rowSums(phat$p(dat$t))))
  Cw <- ml_smooth(pr[pr$type == "w", ], tg, kC); Cb <- ml_smooth(pr[pr$type == "b", ], tg, kC)
  s_hat <- estimate_sigma(P, diag(Cw), G, w, coarse = sigma_coarse)$sigma
  alpha <- matrix(make_Fd(G, s_hat)$q(P), ng); Bobj <- make_bridge(P, alpha, s_hat, G, L)
  ij <- expand.grid(it = 1:ng, is = 1:ng)
  Rw <- matrix(invert_bridge(Bobj, Cw[cbind(ij$it, ij$is)], ij$it, ij$is)$rho, ng); diag(Rw) <- 1
  Rb <- matrix(invert_bridge(Bobj, Cb[cbind(ij$it, ij$is)], ij$it, ij$is)$rho, ng)
  KZ <- ml_psd_smooth((Rb + t(Rb)) / 2, tg, kS); KX <- ml_psd_smooth((Rw - Rb + t(Rw - Rb)) / 2, tg, kS)
  v <- pmax(diag(KZ) + diag(KX), 1e-8)
  list(sigma = s_hat, SigmaZ = KZ / sqrt(outer(v, v)), SigmaX = KX / sqrt(outer(v, v)), Cw = Cw, Cb = Cb,
       npairs = table(pr$type) / 2)
}

## ---------------------------------------------------------------- joint estimator (minimum gaps)
ml_prep <- function(dat, phat, J, L, max_b = 60000, seed = 1) {
  P <- phat$p(dat$t); Q <- qnorm(P); r <- dat$W - (L - rowSums(P))
  pr <- ml_pairs(dat, r); pr <- pr[pr$a < pr$b, ]                      # each unordered pair once
  if (sum(pr$type == "b") > max_b) { set.seed(seed); ib <- which(pr$type == "b")
    pr <- pr[sort(c(which(pr$type == "w"), sample(ib, max_b))), ] }
  wts <- ifelse(pr$type == "b", sum(pr$type == "b") / max(1, sum(pr$type == "b")), 1)
  list(y = pr$y, Qa = Q[pr$a, , drop = FALSE], Qb = Q[pr$b, , drop = FALSE],
       pp = rowSums(P[pr$a, , drop = FALSE]) * rowSums(P[pr$b, , drop = FALSE]),
       Ba = legendre_basis(dat$t[pr$a], J), Bb = legendre_basis(dat$t[pr$b], J), KJ = J, Lm1 = L - 1,
       within = pr$type == "w", nw = sum(pr$type == "w"), nb = sum(pr$type == "b"))
}

ml_mask <- function(J, rZ, rX) cbind(jr_mask(J, rZ), jr_mask(J, rX))     # lower-trapezoidal within each block

ml_model <- function(par, pr, rZ, rX, jac = FALSE) {
  J <- pr$KJ; M <- ml_mask(J, rZ, rX); Lm <- matrix(0, J, rZ + rX); Lm[M] <- par[-length(par)]; s <- par[length(par)]
  cc <- 1 / (1 + s^2); u1 <- pr$Ba %*% Lm; u2 <- pr$Bb %*% Lm; zc <- seq_len(rZ)
  gZ <- rowSums(u1[, zc, drop = FALSE] * u2[, zc, drop = FALSE]); gA <- rowSums(u1 * u2)
  g <- ifelse(pr$within, gA, gZ); h1 <- rowSums(u1^2); h2 <- rowSums(u2^2); den <- sqrt(h1 * h2); rho <- g / den
  rr <- cc * rho; f <- 0; dfr <- 0
  for (l in 1:pr$Lm1) for (k in 1:pr$Lm1) { f <- f + pbvn(pr$Qa[, l], pr$Qb[, k], rr); if (jac) dfr <- dfr + dbvn(pr$Qa[, l], pr$Qb[, k], rr) }
  f <- f - pr$pp; if (!jac) return(list(f = f, rho = rho))
  li <- which(M, arr.ind = TRUE); Jm <- matrix(0, length(f), nrow(li) + 1)
  for (m in seq_len(nrow(li))) { i <- li[m, 1]; j <- li[m, 2]
    dg <- pr$Ba[, i] * u2[, j] + pr$Bb[, i] * u1[, j]; if (j > rZ) dg <- dg * pr$within
    dh1 <- 2 * pr$Ba[, i] * u1[, j]; dh2 <- 2 * pr$Bb[, i] * u2[, j]
    Jm[, m] <- dfr * cc * (dg / den - rho / 2 * (dh1 / h1 + dh2 / h2)) }
  Jm[, ncol(Jm)] <- dfr * rho * (-2 * s / (1 + s^2)^2)
  list(f = f, J = Jm, rho = rho)
}

ml_fit_one <- function(par, pr, rZ, rX, lam, wb = 1, maxit = 200, tol = 1e-9) {
  J <- pr$KJ; M <- ml_mask(J, rZ, rX); np <- sum(M)
  unpack <- function(p) { Lm <- matrix(0, J, rZ + rX); Lm[M] <- p[1:np]; Lm }
  sw <- sqrt(ifelse(pr$within, 1, wb))                                  # weight of the between pairs
  resid <- function(p) c(sw * (pr$y - ml_model(p, pr, rZ, rX)$f), -gap_pen_res(unpack(p), J, lam))
  obj <- function(p) sum(resid(p)^2); f0 <- obj(par); mu <- 1e-3
  for (it in 1:maxit) {
    m <- ml_model(par, pr, rZ, rX, jac = TRUE); Jd <- sw * m$J; rd <- sw * (pr$y - m$f)
    if (lam > 0) { p0 <- gap_pen_res(unpack(par), J, lam); Jp <- matrix(0, length(p0), np + 1)
      for (q in 1:np) { e <- par; e[q] <- e[q] + 1e-6; Jp[, q] <- (gap_pen_res(unpack(e), J, lam) - p0) / 1e-6 }
      Jall <- rbind(Jd, Jp); rall <- c(rd, -p0) } else { Jall <- Jd; rall <- rd }
    JtJ <- crossprod(Jall); gr <- crossprod(Jall, rall); f1 <- f0
    repeat { d <- tryCatch(solve(JtJ + mu * diag(diag(JtJ) + 1e-10), gr), error = function(e) NULL)
      if (!is.null(d)) { f1 <- obj(par + d); if (is.finite(f1) && f1 < f0) { par <- par + d; mu <- max(mu / 3, 1e-9); break } }
      mu <- mu * 5; if (mu > 1e8) break }
    done <- mu > 1e8 || abs(f0 - f1) < tol * f0; f0 <- min(f0, f1); if (done) break
  }
  list(par = par, obj = f0, Lm = unpack(par), sigma = abs(par[length(par)]), iter = it)
}

## start: split a single-level correlation S0 into shares shZ / 1 - shZ with the same eigenvectors
ml_init <- function(S0, tg, J, rZ, rX, shZ = 0.6) {
  B <- legendre_basis(tg, J); e <- eigen((S0 + t(S0)) / 2, symmetric = TRUE)
  mk <- function(r, sh) { U <- e$vectors[, 1:r, drop = FALSE] %*% diag(sqrt(sh * pmax(e$values[1:r], 1e-4)), r)
    Lb <- qr.solve(B, U); q <- qr(t(Lb)); R <- qr.R(q); t(R) %*% diag(sign(diag(R)) + (diag(R) == 0), r) }
  c(mk(rZ, shZ)[jr_mask(J, rZ)], mk(rX, 1 - shZ)[jr_mask(J, rX)])
}

ml_joint <- function(dat, phat, tg = seq(0, 1, length.out = 51), L, J = 8, rZ = 6, rX = 6, lam = 1, S0,
                     s_starts = c(0.4, 0.8, 1.2), shZ = 0.6, max_b = 60000) {
  pr <- ml_prep(dat, phat, J, L, max_b = max_b)
  wb <- (pr$nb > 0) * 1                                                  # equal weight per pair
  l0 <- ml_init(S0, tg, J, rZ, rX, shZ)
  fits <- lapply(s_starts, function(s0) ml_fit_one(c(l0, s0), pr, rZ, rX, lam, wb))
  b <- fits[[which.min(sapply(fits, `[[`, "obj"))]]
  Gm <- legendre_basis(tg, J) %*% b$Lm; Gn <- Gm / sqrt(rowSums(Gm^2)); zc <- seq_len(rZ)
  list(sigma = b$sigma, SigmaZ = Gn[, zc, drop = FALSE] %*% t(Gn[, zc, drop = FALSE]),
       SigmaX = Gn[, -zc, drop = FALSE] %*% t(Gn[, -zc, drop = FALSE]), obj = b$obj,
       starts = sapply(fits, `[[`, "sigma"), objs = sapply(fits, `[[`, "obj"), npairs = c(w = pr$nw, b = pr$nb))
}

## ---------------------------------------------------------------- prediction of both levels
predict_ml <- function(dat, SZ, SX, sigma, alpha_fun, tg, n_mc = 500, nugget = 1e-4, chains = 1, burn = 30, cores = chains, streams = cores) {
  ## chains = 1: one chain of n_mc draws after `burn` (as in the simulations). chains > 1: `chains` chains of n_mc draws after
  ## `burn`, run in parallel, with per-adolescent convergence diagnostics (posterior package) of the predicted trajectories:
  ## largest split R-hat over the grid, smallest bulk ESS, and the integrated Monte Carlo SE {int MCSE(t)^2 dt}^{1/2},
  ## for the person level Z and, over the adolescent's days, the day level X.
  cZ <- cov_rep(SZ, tg); cX <- cov_rep(SX, tg); w <- trap_w(tg)
  chs <- sort(unique(dat$child)); ids <- sort(unique(dat$id))
  Zhat <- matrix(NA, length(chs), length(tg), dimnames = list(chs, NULL))
  Xhat <- matrix(NA, length(ids), length(tg), dimnames = list(ids, NULL))
  PZo <- sweep(cZ$psi, 2, cZ$lambda, "*"); PXo <- sweep(cX$psi, 2, cX$lambda, "*")
  dg <- list()
  for (ch in chs) {
    d <- dat[dat$child == ch, ]; PZ <- interp_cols(tg, cZ$psi, d$t); PX <- interp_cols(tg, cX$psi, d$t)
    same <- outer(d$id, d$id, "==")
    C <- PZ %*% (t(PZ) * cZ$lambda) + same * (PX %*% (t(PX) * cX$lambda)) + diag(sigma^2 + nugget, nrow(d))
    A <- cbind(-Inf, alpha_fun(d$t), Inf)
    alo <- A[cbind(seq_len(nrow(d)), d$W)]; ahi <- A[cbind(seq_len(nrow(d)), d$W + 1)]
    KZ <- PZo %*% t(solve(C, PZ))                                  # Zhat(t) = KZ %*% E[U | W]
    KX <- lapply(unique(d$id), function(j) { k <- d$id == j; M <- matrix(0, ncol(PX), nrow(d))
      M[, k] <- t(PX[k, , drop = FALSE]); PXo %*% (M %*% solve(C)) }) |> setNames(unique(d$id))
    if (chains == 1) {
      mU <- tryCatch(.cond_mean_U(C, alo, ahi, n = n_mc, burn = burn), error = function(e) NULL); if (is.null(mU)) next
    } else {
      ch_u <- tryCatch(.cond_chains_U(C, alo, ahi, n = n_mc, burn = burn, chains = chains, cores = cores, streams = streams), error = function(e) NULL)
      if (is.null(ch_u) || any(vapply(ch_u, function(x) inherits(x, "try-error") || !is.matrix(x), TRUE))) next
      mU <- colMeans(do.call(rbind, ch_u))
      dfun <- function(K) { arr <- array(NA, c(n_mc, chains, nrow(K)))
        for (k in seq_len(chains)) arr[, k, ] <- ch_u[[k]] %*% t(K)
        c(rhat = max(apply(arr, 3, posterior::rhat), na.rm = TRUE), ess = min(apply(arr, 3, posterior::ess_bulk), na.rm = TRUE),
          mcse = sqrt(sum(w * apply(arr, 3, posterior::mcse_mean)^2))) }
      dz <- dfun(KZ); dx <- sapply(KX, dfun)
      dg[[ch]] <- data.frame(child = ch, answers = nrow(d), days = length(KX), rhat_Z = dz[["rhat"]], ess_Z = dz[["ess"]], mcse_Z = dz[["mcse"]],
                             rhat_X = max(dx["rhat", ]), ess_X = min(dx["ess", ]), mcse_X = max(dx["mcse", ]))
    }
    Zhat[ch, ] <- KZ %*% mU
    for (j in names(KX)) Xhat[j, ] <- KX[[j]] %*% mU
  }
  list(Zhat = Zhat, Xhat = Xhat, cZ = cZ, cX = cX, diag = if (length(dg)) do.call(rbind, dg) else NULL)
}
