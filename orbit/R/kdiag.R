## =============================================================================
## kdiag.R -- sigma_hat from the diagonal of an UNPENALIZED tensor P-spline fit of C_W with basis size k,
## Sigma_hat from the usual REML fit at that sigma_hat ("hybrid"). Study of how k should grow with n.
##
## The unpenalized fit is least squares on the within-subject pair products y = W~(t1) W~(t2), computed exactly
## on pairs binned to an nb x nb grid of (t1, t2) (sufficient statistics: counts N, sums S per cell). The marginal
## basis is mgcv's "ps" basis (as in te(bs = "ps")), so k = 20 here is the REML smoother's basis with no penalty.
## Subject-level 5-fold CV of the pair fit near the diagonal (|t1 - t2| < h) is stored for every k, so any k rule
## (fixed schedule in n, CV) can be evaluated afterwards.
## =============================================================================
kd_ks <- c(10, 15, 20, 25, 30, 40, 50)

kd_pairs <- function(dat, resid) {
  sp <- split(seq_len(nrow(dat)), dat$id); sp <- sp[lengths(sp) >= 2]
  idx <- do.call(rbind, lapply(sp, function(i) { g <- expand.grid(a = i, b = i); g[g$a != g$b, ] }))
  data.frame(id = dat$id[idx$a], t1 = dat$t[idx$a], t2 = dat$t[idx$b], y = resid[idx$a] * resid[idx$b])
}

## binned sufficient statistics: list of N (counts) and S (sums of y), nb x nb, cells indexed by (t1 bin, t2 bin)
kd_bin <- function(pr, nb, rng) {
  b <- function(x) pmin(nb, pmax(1L, 1L + as.integer(floor((x - rng[1]) / diff(rng) * (nb - 1) + 0.5))))
  cell <- (b(pr$t2) - 1L) * nb + b(pr$t1)
  N <- matrix(tabulate(cell, nb * nb), nb); S <- matrix(0, nb, nb)
  if (length(cell)) { a <- rowsum(pr$y, cell); S[as.integer(rownames(a))] <- a }
  list(N = N, S = S)
}

## least-squares coefficients Theta (k x k) of f(t1, t2) = B(t1)' Theta B(t2) from binned statistics
kd_solve <- function(N, S, B, BB) {
  nb <- nrow(B); k <- ncol(B)
  T <- t(vapply(seq_len(nb), function(i) as.vector(crossprod(B * N[i, ], B)), numeric(k * k)))  # sum_j N_ij B_jb B_jd
  M <- crossprod(BB, T)                                                                           # (a,c) x (b,d)
  XtX <- matrix(aperm(array(M, c(k, k, k, k)), c(1, 3, 2, 4)), k * k)                            # (a,b) x (c,d)
  Xty <- as.vector(crossprod(B, S %*% B))
  A <- XtX + diag(1e-10 * max(mean(diag(XtX)), 1e-12), k * k)
  th <- tryCatch({ R <- chol(A); backsolve(R, forwardsolve(t(R), Xty)) }, error = function(e) qr.solve(A, Xty, tol = 1e-12))
  matrix(th, k)
}

## For every k: diagonal of the full-data fit on tg, and 5-fold subject CV score near the diagonal for each h.
## CV score = sum over held-out cells with |u| < h of (N f^2 - 2 S f)  (= squared error up to a constant).
kd_fit_all <- function(pr, tg, ks = kd_ks, nb = 200, hs = c(0.05, 0.10, 0.20), nfold = 5, seed = 1) {
  rng <- range(c(pr$t1, pr$t2)); ctr <- seq(rng[1], rng[2], length.out = nb)
  full <- kd_bin(pr, nb, rng)
  ids <- unique(pr$id); set.seed(seed); fold_of <- setNames(sample(rep_len(seq_len(nfold), length(ids))), ids)
  fb <- lapply(seq_len(nfold), function(f) kd_bin(pr[fold_of[as.character(pr$id)] == f, ], nb, rng))
  U <- abs(outer(ctr, ctr, "-"))
  out <- list()
  for (k in ks) {
    sm <- smoothCon(s(t1, bs = "ps", k = k), data = data.frame(t1 = c(rng, ctr)), absorb.cons = FALSE)[[1]]
    B <- PredictMat(sm, data.frame(t1 = ctr)); Bg <- PredictMat(sm, data.frame(t1 = tg))
    BB <- t(vapply(seq_len(nb), function(i) as.vector(outer(B[i, ], B[i, ])), numeric(k * k)))
    th <- kd_solve(full$N, full$S, B, BB); Cg <- Bg %*% th %*% t(Bg)
    cv <- setNames(numeric(length(hs)), paste0("cv", round(100 * hs)))
    for (f in seq_len(nfold)) {
      thf <- kd_solve(full$N - fb[[f]]$N, full$S - fb[[f]]$S, B, BB); Ff <- B %*% thf %*% t(B)
      sc <- fb[[f]]$N * Ff^2 - 2 * fb[[f]]$S * Ff
      for (j in seq_along(hs)) cv[j] <- cv[j] + sum(sc[U < hs[j]])
    }
    out[[as.character(k)]] <- list(diag = diag((Cg + t(Cg)) / 2), cv = cv)
  }
  out
}
