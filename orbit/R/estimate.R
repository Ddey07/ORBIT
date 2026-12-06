## =============================================================================
## estimate.R -- ORBIT estimation (Sections 3.1-3.3 of the draft).
##   Step 1a  p_hat_l(t): constrained penalized B-spline multinomial fit,
##            Newton steps with QP subproblems (quadprog), lambda by subject CV.
##   Step 1b  C_W_hat(t,s): tensor P-spline smooth of distinct-record
##            cross-products (mgcv::bam, fREML), symmetrized.
##   Step 2   sigma_hat: grid search on Q(d) = int {H(t,d) - C_W_hat(t,t)}^2 dt.
##   Step 3   Sigma_hat: invert the covariance bridge on a grid (closed form for
##            Gaussian G or sigma_hat = 0; Hermite expansion otherwise), smooth,
##            PSD-project, rescale to unit diagonal.
## Requires: quadprog, mgcv, and bvn.R, dgp.R (for get_G).
## =============================================================================

## packages: quadprog, mgcv and splines (imported in NAMESPACE)

## ---------------------------------------------------------------- utilities
trap_w <- function(tg) { n <- length(tg); h <- diff(tg)
  c(h[1] / 2, (h[-1] + h[-(n - 1)]) / 2, h[n - 1] / 2) }

bs_basis <- function(x, KB = 10) {
  ninner <- KB - 4
  kn <- c(rep(0, 4), seq(0, 1, length.out = ninner + 2)[-c(1, ninner + 2)], rep(1, 4))
  splineDesign(kn, pmin(pmax(x, 0), 1), ord = 4, outer.ok = TRUE)
}

## ============================================================ Step 1a: p_hat
## beta stacked by threshold: beta = (beta_1', ..., beta_{L-1}')', each length KB.
.design_V <- function(Bx, W, L) {
  KB <- ncol(Bx); N <- nrow(Bx); V <- matrix(0, N, (L - 1) * KB)
  for (c in 1:L) {
    i <- which(W == c); if (!length(i)) next
    if (c <= L - 1) V[i, (c - 1) * KB + 1:KB] <- Bx[i, ]
    if (c >= 2)     V[i, (c - 2) * KB + 1:KB] <- V[i, (c - 2) * KB + 1:KB] - Bx[i, ]
  }
  list(V = V, const = as.numeric(W == L))
}

.constraints <- function(KB, L, eps, tau) {
  P <- (L - 1) * KB; rows <- list(); b <- c()
  for (j in 1:KB) { a <- numeric(P); a[j] <- 1; rows[[length(rows) + 1]] <- a; b <- c(b, eps) }
  if (L > 2) for (l in 1:(L - 2)) for (j in 1:KB) {
    a <- numeric(P); a[l * KB + j] <- 1; a[(l - 1) * KB + j] <- -1
    rows[[length(rows) + 1]] <- a; b <- c(b, tau) }
  for (j in 1:KB) { a <- numeric(P); a[(L - 2) * KB + j] <- -1
    rows[[length(rows) + 1]] <- a; b <- c(b, -(1 - eps)) }
  list(A = do.call(cbind, rows), b = b)       # quadprog: t(A) %*% beta >= b
}

.init_beta <- function(W, L, KB, eps, tau) {
  p0 <- cumsum(tabulate(W, L) / length(W))[1:(L - 1)]
  p0[1] <- max(p0[1], eps + tau)
  if (L > 2) for (l in 2:(L - 1)) p0[l] <- max(p0[l], p0[l - 1] + 2 * tau)
  p0 <- pmin(p0, 1 - eps - 2 * tau * rev(seq_len(L - 1) - 1))
  rep(p0, each = KB)
}

fit_p_lambda <- function(Bx, W, L, lambda, beta0 = NULL, eps = 0.005, tau = 1e-4,
                         maxit = 100, tol = 1e-10) {
  KB <- ncol(Bx); dv <- .design_V(Bx, W, L); V <- dv$V; cst <- dv$const
  D <- diff(diag(KB), differences = 2); Pen <- kronecker(diag(L - 1), crossprod(D))
  con <- .constraints(KB, L, eps, tau)
  beta <- if (is.null(beta0)) .init_beta(W, L, KB, eps, tau) else beta0
  obj <- function(b) { pi_ <- drop(V %*% b) + cst
    if (any(pi_ <= 0)) return(Inf); -sum(log(pi_)) + lambda * sum(b * (Pen %*% b)) }
  f <- obj(beta)
  for (it in 1:maxit) {
    pi_ <- drop(V %*% beta) + cst
    g <- -drop(crossprod(V, 1 / pi_)) + 2 * lambda * drop(Pen %*% beta)
    H <- crossprod(V / pi_) + 2 * lambda * Pen
    H <- H + diag(1e-8 * max(1, mean(diag(H))), nrow(H))
    qp <- tryCatch(solve.QP(H, -g, con$A, con$b - drop(crossprod(con$A, beta))),
                   error = function(e) NULL)
    if (is.null(qp)) break
    dlt <- qp$solution; gd <- sum(g * dlt); if (gd > -1e-14) break
    s <- 1
    repeat { fn <- obj(beta + s * dlt)
      if (fn <= f + 1e-4 * s * gd || s < 1e-10) break; s <- s / 2 }
    if (!is.finite(fn) || fn > f) break
    beta <- beta + s * dlt; conv <- abs(f - fn) < tol * (1 + abs(f)); f <- fn
    if (conv) break
  }
  list(beta = beta, obj = f, iter = it)
}

## 10-fold subject-level CV over a log-lambda grid; returns p_hat as a function.
fit_p <- function(dat, L, KB = 10, lambdas = 10^seq(-2, 4, by = 0.5), nfold = 10,
                  eps = 0.005, tau = 1e-4) {
  Bx <- bs_basis(dat$t, KB); W <- dat$W
  ids <- unique(dat$id); fold_of <- sample(rep_len(1:nfold, length(ids)))
  fid <- fold_of[match(dat$id, ids)]
  cv <- numeric(length(lambdas))
  for (k in 1:nfold) {
    tr <- fid != k; te <- !tr; b0 <- NULL
    for (j in seq_along(lambdas)) {
      fit <- fit_p_lambda(Bx[tr, , drop = FALSE], W[tr], L, lambdas[j], b0, eps, tau)
      b0 <- fit$beta
      dv <- .design_V(Bx[te, , drop = FALSE], W[te], L)
      pi_ <- pmax(drop(dv$V %*% fit$beta) + dv$const, 1e-12)
      cv[j] <- cv[j] - sum(log(pi_))
    }
  }
  lam <- lambdas[which.min(cv)]
  fit <- fit_p_lambda(Bx, W, L, lam, NULL, eps, tau)
  Bm <- matrix(fit$beta, KB, L - 1)
  list(lambda = lam, cv = cv, beta = Bm,
       p = function(t) bs_basis(t, KB) %*% Bm)             # length(t) x (L-1)
}

## ============================================================ Step 1b: C_W_hat
make_pairs <- function(dat, resid) {
  sp <- split(seq_len(nrow(dat)), dat$id)
  sp <- sp[lengths(sp) >= 2]
  idx <- do.call(rbind, lapply(sp, function(i) {
    g <- expand.grid(a = i, b = i); g[g$a != g$b, ] }))
  data.frame(t1 = dat$t[idx$a], t2 = dat$t[idx$b], y = resid[idx$a] * resid[idx$b])
}

## kC: marginal basis dimension of the tensor P-spline. Larger kC reduces the
## smoothing bias along the diagonal (relevant for short-range covariances such
## as the Matern); override globally with options(orbit.kC = 15).
fit_CW <- function(dat, phat, L, tg, kC = getOption("orbit.kC", 10)) {
  mu <- L - rowSums(phat$p(dat$t))
  pr <- make_pairs(dat, dat$W - mu)
  fit <- bam(y ~ te(t1, t2, bs = "ps", k = c(kC, kC)), data = pr,
             method = "fREML", discrete = TRUE)
  g <- expand.grid(t1 = tg, t2 = tg)
  C <- matrix(predict(fit, newdata = g), length(tg))
  C <- (C + t(C)) / 2
  ## number of distinct-record pairs (each unordered pair once) near (t_r, t_r)
  up <- pr$t1 < pr$t2
  near <- function(h) sapply(tg, function(r) sum((pr$t1[up] - r)^2 + (pr$t2[up] - r)^2 < h^2))
  list(C = C, npairs = sum(up), npairs_diag = near(0.05),
       nclose = sum(abs(pr$t1[up] - pr$t2[up]) < 0.02))
}

## ============================================================ F_d and thresholds
## Marginal CDF of Z + d*eps and its inverse. Gaussian G: closed form.
## Otherwise: stratified quantile nodes of G (deterministic MC) + tabulation.
make_Fd <- function(G, d, M = 2000, ugrid = seq(-9, 9, length.out = 1801)) {
  if (d == 0) return(list(p = pnorm, q = qnorm))
  if (isTRUE(G$gaussian)) { s <- sqrt(1 + d^2)
    return(list(p = function(u) pnorm(u / s), q = function(u) s * qnorm(u))) }
  e <- G$q((seq_len(M) - 0.5) / M)
  Fu <- vapply(ugrid, function(u) mean(pnorm(u - d * e)), 0)
  keep <- !duplicated(Fu)
  list(p = function(u) approx(ugrid, Fu, u, rule = 2)$y,
       q = function(pp) approx(Fu[keep], ugrid[keep], pp, rule = 2, ties = "ordered")$y)
}

## G_d(x) = G(x/d); d = 0 -> indicator(x >= 0)
Gd_fun <- function(G, d) if (d == 0) function(x) as.numeric(x >= 0) else function(x) G$p(x / d)

## z-quadrature (trapezoid against phi) used for the non-Gaussian integrals
.zq <- local({ z <- seq(-12, 12, by = 0.005); w <- dnorm(z) * 0.005; list(z = z, w = w / sum(w)) })

## ============================================================ Step 2: sigma_hat
## H(t,d) for all grid t at once. P: ng x (L-1) matrix of cumulative probs.
H_td <- function(P, d, G) {
  Lm1 <- ncol(P)
  if (d == 0) {
    H <- 0; for (l in 1:Lm1) for (k in 1:Lm1)
      H <- H + pmin(P[, l], P[, k]) - P[, l] * P[, k]
    return(H)
  }
  if (isTRUE(G$gaussian)) {
    q <- qnorm(P); r <- 1 / (1 + d^2); H <- 0
    for (l in 1:Lm1) for (k in 1:Lm1)
      H <- H + pbvn(q[, l], q[, k], r) - P[, l] * P[, k]
    return(H)
  }
  Fd <- make_Fd(G, d); Gd <- Gd_fun(G, d)
  A <- matrix(Fd$q(P), nrow(P))
  S <- 0; for (l in 1:Lm1) S <- S + Gd(outer(A[, l], .zq$z, "-"))   # ng x nz
  m1 <- drop(S %*% .zq$w); m2 <- drop(S^2 %*% .zq$w)
  m2 - m1^2
}

estimate_sigma <- function(P, Cdiag, G, w, coarse = seq(0, 2, by = 0.05), step = 0.005) {
  Qf <- function(d) sum(w * (H_td(P, d, G) - Cdiag)^2) / sum(w)
  q1 <- vapply(coarse, Qf, 0); d1 <- coarse[which.min(q1)]
  fine <- seq(max(0, d1 - 0.05), d1 + 0.05, by = step)
  q2 <- vapply(fine, Qf, 0)
  list(sigma = fine[which.min(q2)], Qmin = min(q2),
       Qcurve = data.frame(d = c(coarse, fine), Q = c(q1, q2)))
}

## ============================================================ Step 3: Sigma_hat
## Hermite coefficients a_k(t), k = 1..Kmax, of h_t(z) = L - sum_l G_d(alpha_l(t) - z)
hermite_coefs <- function(alpha, G, d, L, Kmax = 600) {
  Gd <- Gd_fun(G, d); z <- .zq$z; w <- .zq$w
  h <- L; for (l in 1:ncol(alpha)) h <- h - Gd(outer(alpha[, l], z, "-"))   # ng x nz
  Vt <- drop(h^2 %*% w) - drop(h %*% w)^2
  a <- matrix(0, nrow(alpha), Kmax)
  hm1 <- rep(1, length(z)); hk <- z                       # normalized He_0, He_1
  hw <- t(h) * w
  for (k in 1:Kmax) {
    a[, k] <- drop(crossprod(hw, hk))
    hn <- (z * hk - sqrt(k) * hm1) / sqrt(k + 1); hm1 <- hk; hk <- hn
  }
  list(a = a, V = Vt)
}

## Bridge B_{t,s}(rho) for vectors of pair indices (it, is) on the grid.
make_bridge <- function(P, alpha, sigma, G, L, tol_H = 1e-8, Kmax = 600) {
  Lm1 <- ncol(P)
  if (sigma == 0 || isTRUE(G$gaussian)) {
    q <- qnorm(P); sc <- 1 / (1 + sigma^2)
    f <- function(rho, it, is) { B <- 0
      for (l in 1:Lm1) for (k in 1:Lm1)
        B <- B + pbvn(q[it, l], q[is, k], rho * sc) - P[it, l] * P[is, k]
      B }
    return(list(B = f, KH = NA, resid = 0))
  }
  hc <- hermite_coefs(alpha, G, sigma, L, Kmax)
  cum <- t(apply(hc$a^2, 1, cumsum)); rel <- 1 - cum / hc$V
  cand <- seq(10, Kmax, by = 10)
  ok <- cand[apply(rel[, cand, drop = FALSE], 2, max) <= tol_H]
  KH <- if (length(ok)) min(ok) else Kmax
  a <- hc$a[, 1:KH, drop = FALSE]
  f <- function(rho, it, is) {                     # Horner: sum_k a_k(t) a_k(s) rho^k
    out <- 0; for (k in KH:1) out <- (out + a[it, k] * a[is, k]) * rho; out }
  list(B = f, KH = KH, resid = max(rel[, KH]))
}

invert_bridge <- function(Bobj, Cvec, it, is, iters = 50) {
  lo <- Bobj$B(rep(-1, length(it)), it, is); hi <- Bobj$B(rep(1, length(it)), it, is)
  a <- rep(-1, length(it)); b <- rep(1, length(it))
  for (k in 1:iters) { m <- (a + b) / 2; v <- Bobj$B(m, it, is)
    up <- v < Cvec; a[up] <- m[up]; b[!up] <- m[!up] }
  rho <- (a + b) / 2
  rho[Cvec >= hi] <- 1; rho[Cvec <= lo] <- -1
  list(rho = rho, clip = mean(Cvec >= hi | Cvec <= lo))
}

estimate_Sigma <- function(P, alpha, sigma, G, L, Cmat, tg, kS = getOption("orbit.kS", 10)) {
  ng <- length(tg); pr <- which(upper.tri(matrix(0, ng, ng)), arr.ind = TRUE)
  it <- pr[, 1]; is <- pr[, 2]
  Bobj <- make_bridge(P, alpha, sigma, G, L)
  inv <- invert_bridge(Bobj, Cmat[cbind(it, is)], it, is)
  df <- data.frame(t1 = c(tg[it], tg[is]), t2 = c(tg[is], tg[it]), y = rep(inv$rho, 2))
  fit <- gam(y ~ te(t1, t2, bs = "ps", k = c(kS, kS)), data = df, method = "REML")
  S <- matrix(predict(fit, newdata = expand.grid(t1 = tg, t2 = tg)), ng)
  S <- (S + t(S)) / 2
  e <- eigen(S, symmetric = TRUE)
  S <- e$vectors %*% (pmax(e$values, 0) * t(e$vectors))
  dg <- sqrt(pmax(diag(S), 1e-10)); S <- S / outer(dg, dg)
  list(Sigma = S, Sigma_raw = inv$rho, clip = inv$clip, KH = Bobj$KH, resid_H = Bobj$resid)
}

## ============================================================ full pipeline
## kC: basis size of the C_W smoother; sigma_coarse: coarse grid for sigma (refined by 0.005);
## phat: optionally reuse an existing p_hat fit (same data). Defaults reproduce the main run.
orbit_fit <- function(dat, L, G_fit, tg = seq(0, 1, length.out = 51),
                      diag_min_pairs = 20, kC = getOption("orbit.kC", 10),
                      sigma_coarse = seq(0, 2, by = 0.05), phat = NULL) {
  tm <- c()
  t0 <- proc.time()[3]; ph <- if (is.null(phat)) fit_p(dat, L) else phat; tm["p"] <- proc.time()[3] - t0
  P <- ph$p(tg)
  t0 <- proc.time()[3]; cw <- fit_CW(dat, ph, L, tg, kC = kC); tm["CW"] <- proc.time()[3] - t0
  w <- trap_w(tg) * (cw$npairs_diag >= diag_min_pairs)
  if (sum(w) == 0) w <- trap_w(tg)
  t0 <- proc.time()[3]; sg <- estimate_sigma(P, diag(cw$C), G_fit, w, coarse = sigma_coarse)
  tm["sigma"] <- proc.time()[3] - t0
  Fd <- make_Fd(G_fit, sg$sigma)
  alpha <- matrix(Fd$q(P), nrow(P))
  t0 <- proc.time()[3]; Sg <- estimate_Sigma(P, alpha, sg$sigma, G_fit, L, cw$C, tg)
  tm["Sigma"] <- proc.time()[3] - t0
  list(tg = tg, P = P, phat = ph, CW = cw, diag_w = w, sigma = sg$sigma, Q = sg,
       alpha = alpha, Sigma = Sg$Sigma, clip = Sg$clip, KH = Sg$KH,
       resid_H = Sg$resid_H, time = tm, G_fit = G_fit)
}
