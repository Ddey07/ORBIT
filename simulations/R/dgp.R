## dgp.R -- data-generating designs of the simulations: latent covariances (A = code A1, B = code C, C = Matern
## code B, R9, R15), thresholds, error distributions, visit counts and times, prompt schedules, and simulate_data().

source(file.path("R", "eigen_signs.R"))   # EIGEN_SIGNS

## ---------------------------------------------------------------- covariances
cov_A <- function(t, s) {
  lam <- 1 / 2^(1:3)
  phi <- function(x) cbind(sqrt(2) * sin(2 * pi * x), sqrt(2) * cos(2 * pi * x),
                           sqrt(2) * sin(4 * pi * x))
  Pt <- phi(t); Ps <- phi(s)
  ct <- sqrt(drop(Pt^2 %*% lam)); cs <- sqrt(drop(Ps^2 %*% lam))
  (Pt %*% (lam * t(Ps))) / outer(ct, cs)
}

cov_B <- function(t, s, nu = 3.5, theta = 1 / 7) {
  d <- abs(outer(t, s, "-")); x <- sqrt(2 * nu) * d / theta
  out <- (2^(1 - nu) / gamma(nu)) * x^nu * besselK(x, nu)
  out[d == 0] <- 1
  out
}

## C: rank 5, Fourier eigenfunctions with slower eigenvalue decay than A (normalized to unit diagonal)
cov_C <- function(t, s) {
  lam <- c(0.5, 0.3, 0.25, 0.15, 0.1)
  phi <- function(x) cbind(1, sqrt(2) * cos(2 * pi * x), sqrt(2) * sin(2 * pi * x),
                           sqrt(2) * cos(4 * pi * x), sqrt(2) * sin(4 * pi * x))
  Pt <- phi(t); Ps <- phi(s)
  ct <- sqrt(drop(Pt^2 %*% lam)); cs <- sqrt(drop(Ps^2 %*% lam))
  (Pt %*% (lam * t(Ps))) / outer(ct, cs)
}

## Fourier covariance of exact rank r (odd): constant + cos/sin pairs up to frequency (r - 1)/2,
## eigen-weights decaying geometrically, normalized to unit diagonal (rank unchanged).
cov_fourier <- function(r, decay) function(t, s) {
  lam <- decay^(0:(r - 1)); fr <- rep(1:((r - 1) / 2), each = 2)
  phi <- function(x) cbind(1, sapply(seq_along(fr), function(j)
    sqrt(2) * if (j %% 2 == 1) cos(2 * pi * fr[j] * x) else sin(2 * pi * fr[j] * x)))
  Pt <- phi(t); Ps <- phi(s)
  ct <- sqrt(drop(Pt^2 %*% lam)); cs <- sqrt(drop(Ps^2 %*% lam))
  (Pt %*% (lam * t(Ps))) / outer(ct, cs)
}
cov_R9 <- cov_fourier(9, 0.6)       # medium rank (decay 0.6: correlation length ~0.15, as A and B)
cov_R15 <- cov_fourier(15, 0.6)     # higher rank (same smoothness; the extra components are small)

## A1: rank 3 with a constant eigenfunction, like C (eigenfunctions 1, sqrt2 cos 2pi t, sqrt2 sin 2pi t;
## eigenvalues 1/2, 1/4, 1/8), normalized to unit diagonal
cov_A1 <- function(t, s) {
  lam <- 1 / 2^(1:3)
  phi <- function(x) cbind(1, sqrt(2) * cos(2 * pi * x), sqrt(2) * sin(2 * pi * x))
  Pt <- phi(t); Ps <- phi(s)
  ct <- sqrt(drop(Pt^2 %*% lam)); cs <- sqrt(drop(Ps^2 %*% lam))
  (Pt %*% (lam * t(Ps))) / outer(ct, cs)
}
get_cov <- function(name) switch(name, A = cov_A, A1 = cov_A1, B = cov_B, C = cov_C, R9 = cov_R9, R15 = cov_R15,
                                 stop("unknown covariance ", name))

## KL sampler: eigen-decompose Sigma on a fine grid, interpolate eigenvectors.
## Z(t) = sum_k sqrt(lambda_k) psi_k(t) N(0,1); exact for A up to interpolation.
make_kl_sampler <- function(covname, ngrid = 401, tol = 1e-12) {
  tg <- seq(0, 1, length.out = ngrid); S <- get_cov(covname)(tg, tg)
  e <- eigen(S, symmetric = TRUE); ev <- pmax(e$values, 0)
  K <- min(which(cumsum(ev) / sum(ev) >= 1 - tol))
  V <- e$vectors[, 1:K, drop = FALSE]
  ## eigenvectors are defined up to sign: turn each to the sign it had in the run behind the stored results (R/eigen_signs.R)
  s <- EIGEN_SIGNS[[covname]]
  if (!is.null(s) && ngrid == 401 && length(s) == K) { g <- seq(1, 2, length.out = ngrid)^1.3; V <- sweep(V, 2, s * sign(colSums(g * V)), "*") }
  vec <- V %*% diag(sqrt(ev[1:K]), K)                                 # columns: sqrt(lam) * v
  fns <- lapply(1:K, function(k) splinefun(tg, vec[, k], method = "fmm"))
  list(K = K, basis = function(t) sapply(fns, function(f) f(t)) |> matrix(ncol = K))
}

## ---------------------------------------------------------------- thresholds
get_thresholds <- function(name) switch(name,
  i  = function(t) cbind(-0.8 + 0.5 * t, 0.7 + 0.3 * sin(2 * pi * t)),
  ii = function(t) cbind(-1.5 + 0.9 * t, 1.5 - 0.9 * t),
  stop("unknown thresholds ", name))

## ---------------------------------------------------------------- errors
## All standardized to mean 0, variance 1. p = CDF, q = quantile, r = sampler, d = density.
## get_G(): error distributions, provided by the orbit package

## ---------------------------------------------------------------- designs
draw_m <- function(n, mdesign) {
  rng <- switch(mdesign, S1 = 2:5, S2 = 5:10, M = 10:25, D = 35:50,
                stop("unknown m design ", mdesign))
  rng[sample.int(length(rng), n, replace = TRUE)]
}

draw_times <- function(m, tdesign, delta = NA) {
  switch(tdesign,
    T1 = sort(runif(m)),
    T2 = sort(rbeta(m, 1, 3)),
    T3 = {                                 # clustered episodes, +-0.02, reflected
      ne <- ceiling(m / 5); cen <- runif(ne)
      x <- cen[sample.int(ne, m, replace = TRUE)] + runif(m, -0.02, 0.02)
      x <- ifelse(x < 0, -x, ifelse(x > 1, 2 - x, x)); sort(x)
    },
    T4 = {                                 # uniform subject to min spacing delta
      stopifnot(!is.na(delta), (m - 1) * delta < 1)
      sort(runif(m, 0, 1 - (m - 1) * delta)) + (0:(m - 1)) * delta
    },
    stop("unknown time design ", tdesign))
}

## ---------------------------------------------------------------- EMA prompt schedules
## Waking window [0, 1] = 7:00-22:00 (15 h). Modelled on SPACES (40 youths x 7 days, 6 prompts/day):
## prompts between 8:00 and 22:00, one per equal block, uniform within its block, at least 30 min apart
## (observed minimum gap 0.48 h, median 2.0 h); a prompt is answered with a subject-specific probability
## p_i ~ Beta (SPACES: mean 0.83, 10-90% 0.71-0.95), lower for the first prompt of the day (0.74 vs 0.83).
##   E6: 6 prompts in 6 blocks of 2 h 20 min, p_i ~ Beta(6.1, 1.25)  (mean 0.83)   -- SPACES-like
##   E4: 4 prompts in 4 blocks of 3 h 30 min, p_i ~ Beta(4.2, 1.8)   (mean 0.70)   -- sparser
## At least one answered prompt per subject-day. Returns times on [0, 1], sorted.
ema_design <- function(name) switch(name,
  E6 = list(K = 6, a = 6.1, b = 1.25), E4 = list(K = 4, a = 4.2, b = 1.8),
  stop("unknown EMA design ", name))
draw_ema <- function(name, start = 8, end = 22, mingap = 0.5, first_factor = 0.89) {
  d <- ema_design(name); w <- (end - start) / d$K
  repeat { h <- start + (0:(d$K - 1)) * w + runif(d$K, 0, w); if (all(diff(h) >= mingap)) break }
  p <- rbeta(1, d$a, d$b); pk <- c(p * first_factor, rep(p, d$K - 1))
  ans <- runif(d$K) < pk
  if (!any(ans)) ans[sample.int(d$K, 1)] <- TRUE
  sort((h[ans] - 7) / 15)
}

## ---------------------------------------------------------------- simulate
## Returns long data.frame(id, t, W) and, if tgrid given, the true Z on tgrid.
simulate_data <- function(n, set, sampler, tgrid = NULL) {
  thr <- get_thresholds(set$thr); G <- get_G(set$G_true)
  if (grepl("^E[0-9]", set$mdesign)) {                    # EMA prompt schedule (one subject-day per curve)
    tl <- lapply(seq_len(n), function(i) draw_ema(set$mdesign)); m <- lengths(tl); tt <- unlist(tl)
  } else {
    m <- draw_m(n, set$mdesign)
    tt <- unlist(lapply(m, draw_times, tdesign = set$tdesign, delta = set$delta))
  }
  ids <- rep(seq_len(n), m)
  xi <- matrix(rnorm(n * sampler$K), n, sampler$K)
  Z <- rowSums(sampler$basis(tt) * xi[ids, , drop = FALSE])
  U <- Z + set$sigma * G$r(length(tt))
  A <- thr(tt)
  W <- 1L + rowSums(U > A)
  ## contamination (E5): CR = careless responders (a fraction pc of subjects answer
  ## uniformly at random at every visit); IE = isolated response errors (each response
  ## independently replaced by a uniform draw with probability pc). Drawn after W so the
  ## clean part of the data is generated exactly as without contamination.
  cont <- if (is.null(set$contam) || is.na(set$contam)) "none" else set$contam
  if (cont != "none") {
    L <- ncol(A) + 1L
    hit <- switch(cont,
      CR = ids %in% sample.int(n, round(set$pc * n)),
      IE = runif(length(W)) < set$pc,
      stop("unknown contamination ", cont))
    W[hit] <- sample.int(L, sum(hit), replace = TRUE)
  }
  out <- list(dat = data.frame(id = ids, t = tt, W = W))
  if (!is.null(tgrid)) out$Zgrid <- xi %*% t(sampler$basis(tgrid))    # n x length(tgrid)
  out
}
