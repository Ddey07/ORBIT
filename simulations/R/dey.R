## dey.R -- the latent Gaussian copula method of Dey et al. (2024) as a comparator (SGCTools 1.1.5, M2FPCA 0.1.3,
## included in ../vendor). Observation times are mapped to the nearest point of an equally spaced grid of at most 16 points
## (adaptive choice), the spline dimension is chosen by BIC, and the fit is evaluated on the 51-point grid.

sgc_grid_choice <- function(dat, n, mb_max = 16) {
  mbar <- mean(table(dat$id))
  for (mb in mb_max:6) { pb <- 1 - (1 - 1 / mb)^mbar
    if (n * pb^2 >= 45) return(list(mb = mb, min_pairs = 30, exp_pairs = n * pb^2)) }
  pb <- 1 - (5 / 6)^mbar
  list(mb = 6, min_pairs = 10, exp_pairs = n * pb^2)
}

## Data-driven version (used in the timing comparison, where visits can be clustered or
## front-loaded and the expected-count rule above is optimistic): start from the expected-count
## choice and coarsen the grid until at least 90% of the grid pairs have more than min_pairs
## subjects observed at both points; if even m_b = 6 fails, use min_pairs = 10.
sgc_grid_adaptive <- function(dat, n, mb_max = 16, frac = 0.9) {
  g0 <- sgc_grid_choice(dat, n, mb_max)
  for (mb in g0$mb:6) for (mp in if (mb == 6) c(g0$min_pairs, 10) else g0$min_pairs) {
    X <- sgc_bin(dat, mb)$X; nj <- crossprod(!is.na(X)); u <- nj[upper.tri(nj)]
    if (mean(u > mp) >= frac) return(list(mb = mb, min_pairs = mp, exp_pairs = g0$exp_pairs, usable = mean(u > mp)))
  }
  X <- sgc_bin(dat, 6)$X; nj <- crossprod(!is.na(X))
  list(mb = 6, min_pairs = 10, exp_pairs = g0$exp_pairs, usable = mean(nj[upper.tri(nj)] > 10))
}

## As in Dey et al. (M2FPCA paper, Remark "Grid alignment" and Sec. 5): observations are
## mapped to the nearest grid point after collection; several responses of one subject in
## the same bin are averaged and rounded to the nearest ordinal level.
sgc_bin <- function(dat, mb) {
  g <- seq(0, 1, length.out = mb); k <- pmin(pmax(round(dat$t * (mb - 1)) + 1, 1), mb)
  ids <- sort(unique(dat$id)); X <- matrix(NA_real_, length(ids), mb)
  cell <- paste(dat$id, k)
  avg <- tapply(dat$W - 1, cell, mean)                                 # codes 0..L-1
  first <- !duplicated(cell)
  X[cbind(match(dat$id[first], ids), k[first])] <- round(avg[cell[first]])
  list(X = X, argvals = g, dropped = sum(!first))                     # 'dropped' = merged into a bin
}

fit_sgc <- function(dat, n, tg, df_grid = c(4, 5, 6, 8, 10), adaptive = FALSE) {
  gc <- if (adaptive) sgc_grid_adaptive(dat, n) else sgc_grid_choice(dat, n); b <- sgc_bin(dat, gc$mb)
  t0 <- proc.time()[3]
  sel <- suppressWarnings(M2FPCA::select_df_bic(list(b$X), "ord", b$argvals, df_grid = df_grid,
                                                min_no_pairs = gc$min_pairs, T_out = tg))
  fit <- sel$fits[[1]]
  if (is.null(fit)) stop("SGC: no df candidate could be fitted")
  S <- as.matrix(fit$cov_out); S <- (S + t(S)) / 2
  list(Sigma = S, df = sel$df, mb = gc$mb, min_pairs = gc$min_pairs, dropped = b$dropped,
       time = unname(proc.time()[3] - t0), bic = sel$table)
}

## Adjusted Dey et al.: the diagonal of the surface is replaced by the linear continuation of its two nearest
## off-diagonal values in each row (the 'smooth part'); its mean is c_hat.
dey_split <- function(S) {
  m <- nrow(S); Ssm <- S
  for (i in seq_len(m)) {
    nb <- c(if (i > 2) 2 * S[i, i - 1] - S[i, i - 2], if (i < m - 1) 2 * S[i, i + 1] - S[i, i + 2])
    Ssm[i, i] <- mean(nb)
  }
  list(S = Ssm, nugget = mean(pmax(1 - diag(Ssm), 0)))
}
