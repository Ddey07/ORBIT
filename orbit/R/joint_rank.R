## Rank-K version of the ORBIT joint fit: Theta = L L' with L a KJ x K lower-trapezoidal matrix.
jr_mask <- function(KJ, K) { M <- matrix(FALSE, KJ, K); for (j in 1:K) M[j:KJ, j] <- TRUE; M }
jr_model <- function(par, pr, K, jac = FALSE) {
  KJ <- pr$KJ; M <- jr_mask(KJ, K); Lm <- matrix(0, KJ, K); Lm[M] <- par[-length(par)]; s <- par[length(par)]
  cc <- 1 / (1 + s^2); u1 <- pr$Ba %*% Lm; u2 <- pr$Bb %*% Lm
  g <- rowSums(u1 * u2); h1 <- rowSums(u1^2); h2 <- rowSums(u2^2); den <- sqrt(h1 * h2); rho <- g / den
  rr <- cc * rho; f <- 0; dfr <- 0
  for (l in 1:pr$Lm1) for (k in 1:pr$Lm1) { f <- f + pbvn(pr$Qa[, l], pr$Qb[, k], rr); if (jac) dfr <- dfr + dbvn(pr$Qa[, l], pr$Qb[, k], rr) }
  f <- f - pr$pp; if (!jac) return(list(f = f))
  li <- which(M, arr.ind = TRUE); J <- matrix(0, length(f), nrow(li))
  for (m in seq_len(nrow(li))) { i <- li[m, 1]; j <- li[m, 2]
    dg <- pr$Ba[, i] * u2[, j] + pr$Bb[, i] * u1[, j]; dh1 <- 2 * pr$Ba[, i] * u1[, j]; dh2 <- 2 * pr$Bb[, i] * u2[, j]
    J[, m] <- dfr * cc * (dg / den - rho / 2 * (dh1 / h1 + dh2 / h2)) }
  list(f = f, J = J)
}
jr_fixed <- function(lp, s, pr, K, maxit = 200, tol = 1e-10) {
  obj <- function(l) sum((pr$y - jr_model(c(l, s), pr, K)$f)^2); f0 <- obj(lp); mu <- 1e-3
  for (it in 1:maxit) { m <- jr_model(c(lp, s), pr, K, jac = TRUE); r <- pr$y - m$f
    JtJ <- crossprod(m$J); gg <- crossprod(m$J, r); f1 <- f0
    repeat { d <- tryCatch(solve(JtJ + mu * diag(diag(JtJ) + 1e-10), gg), error = function(e) NULL)
      if (!is.null(d)) { f1 <- obj(lp + d); if (is.finite(f1) && f1 < f0) { lp <- lp + d; mu <- max(mu / 3, 1e-9); break } }
      mu <- mu * 5; if (mu > 1e8) break }
    done <- mu > 1e8 || abs(f0 - f1) < tol * f0; f0 <- min(f0, f1); if (done) break }
  list(lp = lp, obj = f0)
}
jr_init <- function(Sig, tg, KJ, K) { B <- bs_basis(tg, KJ); A <- solve(crossprod(B), t(B))
  Th <- A %*% Sig %*% t(A); e <- eigen((Th + t(Th)) / 2, symmetric = TRUE)
  L <- e$vectors[, 1:K, drop = FALSE] %*% diag(sqrt(pmax(e$values[1:K], 1e-8)), K)
  q <- qr(t(L)); L <- t(qr.R(q)) %*% diag(sign(diag(qr.R(q)))[1:K], K)  # lower-trapezoidal: L = R' (rotation-invariant)
  L[jr_mask(KJ, K)] }
## profile over sigma; at each sigma, best of warm start and cold start (from Sig0)
jr_profile <- function(pr, Sig0, tg, K, grid) {
  l0 <- jr_init(Sig0, tg, pr$KJ, K); lp <- l0; ob <- numeric(length(grid))
  for (g in seq_along(grid)) { a <- jr_fixed(lp, grid[g], pr, K); b <- jr_fixed(l0, grid[g], pr, K)
    f <- if (a$obj <= b$obj) a else b; lp <- f$lp; ob[g] <- f$obj }
  list(sigma = grid[which.min(ob)], obj = ob)
}
