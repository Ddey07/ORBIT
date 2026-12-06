## =============================================================================
## gapfit.R -- the minimum-gap estimator of Section "Minimum time gaps" (OrdinalFD_v1.tex, eq. gap-lowrank-fit):
## joint penalized least squares on the RAW centered within-subject cross-products,
##   W~_ij W~_ij'  ~  B^N_{t,t'}{ c * Sigma_beta(t,t') },   Sigma_beta(s,t) = sum_k g~_k(s) g~_k(t),
##   g_k = sum_j beta_kj b_j (Legendre polynomials, degree J-1), g~ = g / ||g||  (unit diagonal),
## plus lambda * sum_k int (g~_k'')^2. Gaussian G (B^N uses q = Phi^{-1}(p_hat) only).
## Fitted by Levenberg-Marquardt (analytic Jacobian for the data part, numerical for the penalty),
## several starts; c = 1/(1 + s^2). Rank r is an upper bound; the coefficient matrix is kept
## lower-trapezoidal (removes the rotation non-identifiability).
## =============================================================================

legendre_basis <- function(x, J) { z <- 2 * x - 1; P <- matrix(1, length(z), J); if (J > 1) P[, 2] <- z
  if (J > 2) for (j in 3:J) { k <- j - 2; P[, j] <- ((2 * k + 1) * z * P[, j - 1] - k * P[, j - 2]) / (k + 1) }; P }

gap_prep <- function(dat, phat, J, L = 3L, max_pairs = 60000) {
  P <- phat$p(dat$t); mu <- L - rowSums(P); Q <- qnorm(P); r <- dat$W - mu
  sp <- split(seq_len(nrow(dat)), dat$id); sp <- sp[lengths(sp) >= 2]
  idx <- do.call(rbind, lapply(sp, function(i) { g <- expand.grid(a = i, b = i); g[g$a < g$b, ] }))
  if (nrow(idx) > max_pairs) idx <- idx[sort(sample.int(nrow(idx), max_pairs)), ]
  a <- idx$a; b <- idx$b
  list(y = r[a] * r[b], Qa = Q[a, , drop = FALSE], Qb = Q[b, , drop = FALSE],
       pp = rowSums(P[a, , drop = FALSE]) * rowSums(P[b, , drop = FALSE]),
       Ba = legendre_basis(dat$t[a], J), Bb = legendre_basis(dat$t[b], J), KJ = J, Lm1 = L - 1, id = dat$id[a])
}

gap_pen_res <- function(Lm, J, lam, nf = 101) {
  if (lam <= 0) return(numeric(0))
  tf <- seq(0, 1, length.out = nf); h <- tf[2] - tf[1]
  G <- legendre_basis(tf, J) %*% Lm; Gn <- G / sqrt(rowSums(G^2))
  as.vector(sqrt(lam * h) * diff(Gn, differences = 2) / h^2)
}

gap_fit_one <- function(par, pr, r, lam, maxit = 150, tol = 1e-9) {
  KJ <- pr$KJ; M <- jr_mask(KJ, r); np <- sum(M)
  unpack <- function(p) { Lm <- matrix(0, KJ, r); Lm[M] <- p[1:np]; Lm }
  resid <- function(p) c(pr$y - jr_model(p, pr, r)$f, -gap_pen_res(unpack(p), KJ, lam))
  obj <- function(p) sum(resid(p)^2)
  f0 <- obj(par); mu <- 1e-3
  for (it in 1:maxit) {
    m <- jr_model(par, pr, r, jac = TRUE); rd <- pr$y - m$f
    Jd <- cbind(m$J, 0)                                           # data Jacobian w.r.t. (Lm, s)
    Jd[, ncol(Jd)] <- jr_model_ds(par, pr, r)
    if (lam > 0) {                                                # numerical Jacobian of the penalty residuals
      p0 <- gap_pen_res(unpack(par), KJ, lam); Jp <- matrix(0, length(p0), np + 1)
      for (q in 1:np) { e <- par; e[q] <- e[q] + 1e-6; Jp[, q] <- (gap_pen_res(unpack(e), KJ, lam) - p0) / 1e-6 }
      Jall <- rbind(Jd, Jp); rall <- c(rd, -p0)
    } else { Jall <- Jd; rall <- rd }
    JtJ <- crossprod(Jall); g <- crossprod(Jall, rall); f1 <- f0
    repeat {
      d <- tryCatch(solve(JtJ + mu * diag(diag(JtJ) + 1e-10), g), error = function(e) NULL)
      if (!is.null(d)) { f1 <- obj(par + d); if (is.finite(f1) && f1 < f0) { par <- par + d; mu <- max(mu / 3, 1e-9); break } }
      mu <- mu * 5; if (mu > 1e8) break
    }
    done <- mu > 1e8 || abs(f0 - f1) < tol * f0; f0 <- min(f0, f1); if (done) break
  }
  list(par = par, obj = f0, Lm = unpack(par), sigma = abs(par[length(par)]), iter = it)
}

## d f / d s for the noise parameter (jr_model returns only the Lm part of the Jacobian)
jr_model_ds <- function(par, pr, r) {
  KJ <- pr$KJ; M <- jr_mask(KJ, r); Lm <- matrix(0, KJ, r); Lm[M] <- par[-length(par)]; s <- par[length(par)]
  cc <- 1 / (1 + s^2); u1 <- pr$Ba %*% Lm; u2 <- pr$Bb %*% Lm
  rho <- rowSums(u1 * u2) / sqrt(rowSums(u1^2) * rowSums(u2^2)); dfr <- 0
  for (l in 1:pr$Lm1) for (k in 1:pr$Lm1) dfr <- dfr + dbvn(pr$Qa[, l], pr$Qb[, k], cc * rho)
  dfr * rho * (-2 * s / (1 + s^2)^2)
}

## starting coefficients: project the leading r eigenvectors of a correlation surface onto the basis
gap_init <- function(Sig, tg, J, r) {
  B <- legendre_basis(tg, J); e <- eigen((Sig + t(Sig)) / 2, symmetric = TRUE)
  U <- e$vectors[, 1:r, drop = FALSE] %*% diag(sqrt(pmax(e$values[1:r], 1e-4)), r)
  L <- qr.solve(B, U); q <- qr(t(L)); L <- t(qr.R(q)) %*% diag(sign(diag(qr.R(q)))[1:r] + (diag(qr.R(q))[1:r] == 0), r)
  L[jr_mask(J, r)]
}

gap_fit <- function(dat, phat, tg, r, J = 8, lam = 0, Sig0, s_starts = c(0.2, 0.6, 1.2), max_pairs = 60000, L = 3L) {
  pr <- gap_prep(dat, phat, J, L = L, max_pairs = max_pairs); l0 <- gap_init(Sig0, tg, J, r)
  fits <- lapply(s_starts, function(s0) gap_fit_one(c(l0, s0), pr, r, lam))
  b <- fits[[which.min(sapply(fits, `[[`, "obj"))]]
  G <- legendre_basis(tg, J) %*% b$Lm; Gn <- G / sqrt(rowSums(G^2))
  list(sigma = b$sigma, Sigma = Gn %*% t(Gn), obj = b$obj, starts = sapply(fits, `[[`, "sigma"),
       objs = sapply(fits, `[[`, "obj"), npairs = length(pr$y))
}

## Leave-subjects-out choice of the rank for the minimum-gap estimator (her suggestion).
## For each candidate r: V-fold split by subject; fit on the training subjects (one start, sigma 0.6,
## from the two-stage Sigma_hat), predict the held-out subjects' cross-products B^N{c Sigma_beta}, mean
## squared error. Returns the CV curve, its fold-level SEs, the minimizer and the one-SE choice
## (smallest r within one SE of the minimum).
gap_cv_rank <- function(dat, phat, tg, rs = c(2, 3, 4, 5, 7, 10), lam = 1e-3, V = 3, Sig0, Jfun = function(r) r + 5) {
  ids <- unique(dat$id); fold <- sample(rep_len(1:V, length(ids))); names(fold) <- ids
  fo <- fold[as.character(dat$id)]
  E <- matrix(NA, length(rs), V)
  for (a in seq_along(rs)) { r <- rs[a]; J <- Jfun(r); l0 <- gap_init(Sig0, tg, J, r)
    for (v in 1:V) {
      prtr <- gap_prep(dat[fo != v, ], phat, J); prte <- gap_prep(dat[fo == v, ], phat, J)
      f <- gap_fit_one(c(l0, 0.6), prtr, r, lam)
      E[a, v] <- mean((prte$y - jr_model(f$par, prte, r)$f)^2)
    }
  }
  cv <- rowMeans(E); se <- apply(E, 1, sd) / sqrt(V); b <- which.min(cv)
  list(rs = rs, cv = cv, se = se, r_min = rs[b], r_1se = rs[min(which(cv <= cv[b] + se[b]))])
}
