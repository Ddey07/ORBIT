## =============================================================================
## joint_fit.R -- (prototype) joint estimation of (Sigma, sigma) from the
## off-diagonal ordinal covariances through the bridge (Gaussian errors only).
##
## Model for a within-subject pair (j != j') at times (t, s):
##   E[W~_ij W~_ij'] = sum_{l,k} Phi2( q_l(t), q_k(s); c * Sigma(t,s) ) - p_l(t) p_k(s),
##   q_l = qnorm(p_l),  c = 1 / (1 + sigma^2),
##   Sigma(t,s) = b(t)' Th b(s) / sqrt(b(t)' Th b(t) * b(s)' Th b(s)),  Th = L L'
## so Sigma(t,t) = 1 exactly and sigma is identified by the "nugget" 1 - c.
## Fitted by Levenberg-Marquardt on the raw pair cross-products (no C_W smoothing),
## analytic Jacobian, from several starting values of sigma; best objective wins.
## =============================================================================

dbvn <- function(a, b, r) { r <- pmin(pmax(r, -1 + 1e-9), 1 - 1e-9); q <- 1 - r^2
  exp(-(a^2 - 2 * r * a * b + b^2) / (2 * q)) / (2 * pi * sqrt(q)) }

joint_prep <- function(dat, phat, L = 3, KJ = 8, max_pairs = 60000) {
  P <- phat$p(dat$t); mu <- L - rowSums(P); Q <- qnorm(P)
  sp <- split(seq_len(nrow(dat)), dat$id); sp <- sp[lengths(sp) >= 2]
  idx <- do.call(rbind, lapply(sp, function(i) { g <- expand.grid(a = i, b = i); g[g$a < g$b, ] }))
  if (nrow(idx) > max_pairs) idx <- idx[sort(sample.int(nrow(idx), max_pairs)), ]   # random subsample of pairs
  a <- idx$a; b <- idx$b
  r <- dat$W - mu
  list(y = r[a] * r[b], Qa = Q[a, , drop = FALSE], Qb = Q[b, , drop = FALSE],
       pp = rowSums(P[a, , drop = FALSE]) * rowSums(P[b, , drop = FALSE]),   # sum_l sum_k p_l p_k
       Ba = bs_basis(dat$t[a], KJ), Bb = bs_basis(dat$t[b], KJ), KJ = KJ, Lm1 = L - 1)
}

## parameters: lower-triangular entries of L (KJ(KJ+1)/2), then s with sigma = |s|
joint_unpack <- function(par, KJ) { Lm <- matrix(0, KJ, KJ); Lm[lower.tri(Lm, TRUE)] <- par[-length(par)]
  list(L = Lm, s = par[length(par)]) }

joint_model <- function(par, pr, jac = FALSE) {
  up <- joint_unpack(par, pr$KJ); Lm <- up$L; s <- up$s; cc <- 1 / (1 + s^2)
  u1 <- pr$Ba %*% Lm; u2 <- pr$Bb %*% Lm                     # rows: L' b(t), L' b(s)
  g <- rowSums(u1 * u2); h1 <- rowSums(u1^2); h2 <- rowSums(u2^2); den <- sqrt(h1 * h2)
  rho <- g / den; rr <- cc * rho
  f <- 0; dfr <- 0
  for (l in 1:pr$Lm1) for (k in 1:pr$Lm1) {
    f <- f + pbvn(pr$Qa[, l], pr$Qb[, k], rr)
    if (jac) dfr <- dfr + dbvn(pr$Qa[, l], pr$Qb[, k], rr)
  }
  f <- f - pr$pp
  if (!jac) return(list(f = f, rho = rho))
  KJ <- pr$KJ; li <- which(lower.tri(matrix(0, KJ, KJ), TRUE), arr.ind = TRUE)
  J <- matrix(0, length(f), nrow(li) + 1)
  for (m in seq_len(nrow(li))) { i <- li[m, 1]; j <- li[m, 2]
    dg <- pr$Ba[, i] * u2[, j] + pr$Bb[, i] * u1[, j]
    dh1 <- 2 * pr$Ba[, i] * u1[, j]; dh2 <- 2 * pr$Bb[, i] * u2[, j]
    drho <- dg / den - rho / 2 * (dh1 / h1 + dh2 / h2)
    J[, m] <- dfr * cc * drho }
  J[, ncol(J)] <- dfr * rho * (-2 * s / (1 + s^2)^2)
  list(f = f, rho = rho, J = J)
}

joint_lm <- function(par, pr, maxit = 100, tol = 1e-9) {
  obj <- function(p) sum((pr$y - joint_model(p, pr)$f)^2)
  f0 <- obj(par); mu <- 1e-3
  for (it in 1:maxit) {
    m <- joint_model(par, pr, jac = TRUE); r <- pr$y - m$f
    JtJ <- crossprod(m$J); g <- crossprod(m$J, r)
    repeat {
      d <- tryCatch(solve(JtJ + mu * diag(diag(JtJ) + 1e-10), g), error = function(e) NULL)
      if (is.null(d)) { mu <- mu * 10; next }
      f1 <- obj(par + d)
      if (is.finite(f1) && f1 < f0) { par <- par + d; mu <- max(mu / 3, 1e-9); break }
      mu <- mu * 5; if (mu > 1e8) break
    }
    if (mu > 1e8 || abs(f0 - f1) < tol * f0) { f0 <- min(f0, f1); break }
    f0 <- f1
  }
  list(par = par, obj = f0, iter = it, sigma = abs(par[length(par)]))
}

## initial Theta from a Sigma matrix on a grid: least-squares projection onto the basis
theta_init <- function(Sig, tg, KJ) {
  B <- bs_basis(tg, KJ); A <- solve(crossprod(B), t(B))
  Th <- A %*% Sig %*% t(A); Th <- (Th + t(Th)) / 2
  e <- eigen(Th, symmetric = TRUE); Th <- e$vectors %*% (pmax(e$values, 1e-6 * max(e$values)) * t(e$vectors))
  t(chol(Th))[lower.tri(Th, TRUE)]
}

joint_fit <- function(dat, phat, Sig0, tg, starts = c(0.05, 1), KJ = 8) {
  pr <- joint_prep(dat, phat, KJ = KJ); l0 <- theta_init(Sig0, tg, KJ)
  fits <- lapply(starts, function(s0) joint_lm(c(l0, s0), pr))
  best <- fits[[which.min(sapply(fits, `[[`, "obj"))]]
  up <- joint_unpack(best$par, KJ); Bg <- bs_basis(tg, KJ) %*% up$L
  K <- tcrossprod(Bg); Sig <- K / sqrt(outer(diag(K), diag(K)))
  list(sigma = best$sigma, Sigma = Sig, starts = sapply(fits, `[[`, "sigma"),
       objs = sapply(fits, `[[`, "obj"), iters = sapply(fits, `[[`, "iter"), npairs = length(pr$y))
}

## ---- profile version: for fixed sigma, fit Theta by LM; pick sigma minimising the objective
joint_lm_fixed <- function(lpar, s, pr, maxit = 50, tol = 1e-8) {
  obj <- function(lp) sum((pr$y - joint_model(c(lp, s), pr)$f)^2)
  f0 <- obj(lpar); mu <- 1e-3; nL <- length(lpar)
  for (it in 1:maxit) {
    m <- joint_model(c(lpar, s), pr, jac = TRUE); r <- pr$y - m$f; J <- m$J[, 1:nL, drop = FALSE]
    JtJ <- crossprod(J); g <- crossprod(J, r); f1 <- f0
    repeat {
      d <- tryCatch(solve(JtJ + mu * diag(diag(JtJ) + 1e-10), g), error = function(e) NULL)
      if (!is.null(d)) { f1 <- obj(lpar + d); if (is.finite(f1) && f1 < f0) { lpar <- lpar + d; mu <- max(mu / 3, 1e-9); break } }
      mu <- mu * 5; if (mu > 1e8) break
    }
    done <- mu > 1e8 || abs(f0 - f1) < tol * f0; f0 <- min(f0, f1); if (done) break
  }
  list(lpar = lpar, obj = f0)
}

joint_profile <- function(dat, phat, Sig0, tg, grid = seq(0, 1.5, by = 0.1), step = 0.02, KJ = 8,
                          max_pairs = 60000) {
  pr <- joint_prep(dat, phat, KJ = KJ, max_pairs = max_pairs); lp <- theta_init(Sig0, tg, KJ)
  prof <- data.frame(sigma = grid, obj = NA_real_); fits <- list()
  for (g in seq_along(grid)) { f <- joint_lm_fixed(lp, grid[g], pr); lp <- f$lpar
    prof$obj[g] <- f$obj; fits[[g]] <- f }
  b <- which.min(prof$obj); lp <- fits[[b]]$lpar; best <- fits[[b]]; bsig <- grid[b]
  fine <- setdiff(round(seq(max(0, grid[b] - 0.1), grid[b] + 0.1, by = step), 4), grid)
  for (s in fine) { f <- joint_lm_fixed(lp, s, pr); prof <- rbind(prof, data.frame(sigma = s, obj = f$obj))
    if (f$obj <= min(prof$obj)) { best <- f; bsig <- s } }
  Lm <- matrix(0, KJ, KJ); Lm[lower.tri(Lm, TRUE)] <- best$lpar
  Bg <- bs_basis(tg, KJ) %*% Lm; K <- tcrossprod(Bg)
  list(sigma = bsig, Sigma = K / sqrt(outer(diag(K), diag(K))), profile = prof[order(prof$sigma), ], npairs = length(pr$y))
}
