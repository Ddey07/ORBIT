## spaces_fit.R -- multilevel ORBIT fits of one item on one time axis, as in the paper (Section 7).
## For each item and axis: marginal category probabilities (fit_p), the two-step estimator ORBIT (ml_two_step) and the
## minimum-gap estimator ORBIT-R (ml_joint: Legendre polynomials of degree below 8, ranks 6 + 6, penalties 1), then the
## predicted person-level and day-level curves E[Z_i | W_i], E[X_ij | W_i] by exact HMC (predict_ml).
##   schedule time: 4 chains x (1,000 burn-in + 500 draws), L'Ecuyer streams (seed 5, 2 streams as in the paper)
##   hours since waking: one chain of 500 draws after 30 burn-in (seed 5), as in the paper (used for the timing figure only)
##   clock time: fits only (used for the decomposition table only)
## Starting value of ORBIT-R: the two-step fit (Sigma_Z + Sigma_X, standardized) on schedule and clock time; on hours since
## waking, the single-level ORBIT-R fit with penalty 1 (rank 8, J = 8), started from single-level ORBIT, as in the paper.
## Results are cached in <cache>/fit_<axis>_<item>.rds.

wake_start <- function(ans, item, tg = SP$tg, L = SP$L, G = get_G("G1")) {
  d <- ans %>% filter(in_wake)
  dat <- data.frame(id = paste(d$child, d$date), t = d$t_wake, W = as.integer(d[[item]]))[!is.na(d[[item]]), ]   # original direction
  set.seed(2); ph <- fit_p(dat, L)
  o <- orbit_fit(dat, L, G, tg, kC = 20, sigma_coarse = seq(0, 4, by = 0.05), phat = ph)
  set.seed(2); ph <- fit_p(dat, L)
  gap_fit(dat, ph, tg, r = 8L, J = 8L, lam = 1, Sig0 = o$Sigma, L = L)$Sigma
}

fit_axis_item <- function(spd, item, axis, cache, cores = 1, streams = 2, verbose = TRUE) {
  f <- file.path(cache, sprintf("fit_%s_%s.rds", axis, item))
  if (file.exists(f)) return(readRDS(f))
  tg <- SP$tg; L <- SP$L; G <- get_G("G1")
  dat <- axis_data(spd$ans_al, item, axis)
  tw <- proc.time()[3]; S0w <- if (axis == "wake") wake_start(spd$ans, item) else NULL; tw <- unname(proc.time()[3] - tw)
  set.seed(3); ph <- fit_p(dat[, c("id", "t", "W")], L)
  t0 <- proc.time()[3]; m2 <- ml_two_step(dat, L, G, tg, ph); t1 <- proc.time()[3]
  S0 <- if (axis == "wake") S0w else { S <- m2$SigmaZ + m2$SigmaX; S / sqrt(outer(diag(S), diag(S))) }
  t2 <- proc.time()[3]; mj <- ml_joint(dat, ph, tg, L, J = 8, rZ = 6, rX = 6, lam = 1, S0 = S0); t3 <- proc.time()[3]
  Fd <- make_Fd(G, mj$sigma); afun <- function(t) matrix(Fd$q(ph$p(t)), length(t))
  pred <- NULL
  if (axis == "sched") {
    RNGkind("L'Ecuyer-CMRG"); set.seed(5)
    pred <- predict_ml(dat, mj$SigmaZ, mj$SigmaX, mj$sigma, afun, tg, n_mc = 500, burn = 1000, chains = 4, cores = cores, streams = streams)
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  } else if (axis == "wake") {
    set.seed(5); pred <- predict_ml(dat, mj$SigmaZ, mj$SigmaX, mj$sigma, afun, tg)
  }
  t4 <- proc.time()[3]
  out <- list(item = item, axis = axis, dat = dat, P = ph$p(tg), A = afun(tg),
              two_step = m2[c("sigma", "SigmaZ", "SigmaX")], joint = mj[c("sigma", "SigmaZ", "SigmaX")],
              Zhat = pred$Zhat, Xhat = pred$Xhat, hmc = pred$diag,
              secs = c(start = tw, two_step = unname(t1 - t0), joint = unname(t3 - t2), predict = unname(t4 - t3)))
  dir.create(cache, showWarnings = FALSE, recursive = TRUE); saveRDS(out, f)
  if (verbose) message(sprintf("%s, %s: done (%.0f s)", item, SP$axis_lab[[axis]], sum(out$secs)))
  out
}

## all fits: list(sched = list(happy = ..., ...), wake = ..., clock = ...)
fit_all <- function(spd, cache, axes = c("sched", "wake", "clock"), items = SP$items, cores = 1, streams = 2)
  setNames(lapply(axes, function(ax) setNames(lapply(items, function(it) fit_axis_item(spd, it, ax, cache, cores, streams)), items)), axes)
