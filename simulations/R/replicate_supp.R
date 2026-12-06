## replicate_supp.R -- one replicate of block SX (supplement, further designs and covariances), with the estimators of
## Section 6: ORBIT (cross-validated diagonal, penalized fallback), ORBIT-R (rank 10, J = 15, penalty 1e-3; minimum-gap and
## prompt designs), Dey et al. as published and Adjusted Dey et al. (26-point grid), and the oracle predictor.
run_supp_replicate <- function(set, rep, ng = 51, n_test = 100, fve = 0.95, lam = 1e-3, min_near = 400, h_near = 0.05,
                               ks = c(10, 15, 20, 25, 30)) {
  seed <- setting_seed(set$seed_id, rep); set.seed(seed)
  L <- 3L; tg <- seq(0, 1, length.out = ng); w <- trap_w(tg); sub <- seq(1, ng, by = 2); ts <- tg[sub]; ws <- trap_w(ts)
  G <- get_G("G1"); sampler <- get_sampler(set$cov)
  tr <- simulate_data(set$n, set, sampler); te <- simulate_data(n_test, set, sampler, tgrid = tg)
  thr <- get_thresholds(set$thr); A_true <- thr(tg)
  S_true <- get_cov(set$cov)(tg, tg); S_true26 <- S_true[sub, sub]; cc <- 1 / (1 + set$sigma^2)
  ise <- function(S) sum(outer(w, w) * (S - S_true)^2)
  l2 <- function(Zh) rowSums(sweep((te$Zgrid - Zh)^2, 2, w, "*"))
  t_all <- proc.time()[3]; tm <- c(ocv = NA, g10 = NA, sgc = NA, pred = NA)
  ph <- fit_p(tr$dat, L); P <- ph$p(tg)
  row <- c(sigma_true = set$sigma, nobs = nrow(tr$dat), gap_diagnostics(tr$dat))

  ## ---------------- ORBIT (ocv; o20 is its base and fallback)
  t0 <- proc.time()[3]
  o20 <- orbit_fit(tr$dat, L, G, tg, kC = 20, sigma_coarse = seq(0, 4, by = 0.05), phat = ph)
  cw <- o20$CW; wd <- o20$diag_w
  sig_of <- function(d) estimate_sigma(P, d, G, wd, coarse = seq(0, 4, by = 0.05))$sigma
  Sig_at <- function(s) { a <- matrix(make_Fd(G, s)$q(P), nrow(P)); estimate_Sigma(P, a, s, G, L, cw$C, tg)$Sigma }
  pr <- kd_pairs(tr$dat, tr$dat$W - (L - rowSums(ph$p(tr$dat$t))))
  n_near <- sum(abs(pr$t1 - pr$t2) < h_near); ok <- n_near >= min_near
  if (ok) {
    kf <- kd_fit_all(pr, tg, ks = ks, hs = c(0.05, 0.10, 0.20), seed = seed)
    cv10 <- vapply(kf, function(f) f$cv[["cv10"]], 0); k_cv <- ks[which.min(cv10)]
    s_cv <- sig_of(kf[[as.character(k_cv)]]$diag); ocv <- list(sigma = s_cv, Sigma = Sig_at(s_cv))
  } else { k_cv <- NA; ocv <- list(sigma = o20$sigma, Sigma = o20$Sigma) }
  tm["ocv"] <- proc.time()[3] - t0
  row[c("n_near", "k_cv", "corrected_used", "o20_sigma")] <- c(n_near, k_cv, as.numeric(ok), o20$sigma)

  ## ---------------- ORBIT-R (minimum gap and prompt schedules)
  g10 <- NULL
  if (set$tdesign %in% c("T4", "EMA")) {
    t0 <- proc.time()[3]
    g10 <- tryCatch(gap_fit(tr$dat, ph, tg, r = 10L, J = 15L, lam = lam, Sig0 = o20$Sigma), error = function(e) NULL)
    tm["g10"] <- proc.time()[3] - t0
  }

  ## ---------------- Dey et al. (26-point grid). For settings first run in an earlier block (seed_id != ID), the original
  ## run reused that block's stored surface, rounded to 4 decimals; the same rounding is applied here so that the results match.
  t0 <- proc.time()[3]; S26 <- NULL
  fit <- tryCatch(fit_sgc(tr$dat, set$n, tg, adaptive = TRUE), error = function(e) NULL)
  if (!is.null(fit)) { S26 <- as.matrix(fit$Sigma)[sub, sub]; if (set$seed_id != set$ID) S26 <- round(S26 * 10000) / 10000 }
  reused <- 0
  tm["sgc"] <- proc.time()[3] - t0
  row[c("sgc_reused", "sgc_missing")] <- c(reused, as.numeric(is.null(S26)))

  ## ---------------- errors and predictions
  t0 <- proc.time()[3]
  pred_orbit <- function(S, s_hat) {
    Fh <- make_Fd(G, s_hat); afun <- function(t) matrix(Fh$q(ph$p(t)), length(t)); set.seed(seed + 7919L)
    p <- tryCatch(predict_any(te$dat, S, tg, afun, s_hat, G, L), error = function(e) NULL)
    list(mise = if (is.null(p)) NA else mean(l2(p$Zhat), na.rm = TRUE), fail = if (is.null(p)) n_test else sum(is.na(p$ess)),
         a = afun(tg)) }
  for (m in c("ocv", "g10")) {
    f <- if (m == "ocv") ocv else g10
    nm <- paste0(m, c("_sigma", "_ISE_Sigma", "_ISE_alpha1", "_ISE_alpha2", "_pred_MISE", "_pred_fail"))
    if (is.null(f) || is.null(f$Sigma)) { row[nm] <- NA; next }
    S <- as.matrix(f$Sigma); p <- pred_orbit(S, f$sigma)
    row[nm] <- c(f$sigma, ise(S), sum(w * (p$a[, 1] - A_true[, 1])^2), sum(w * (p$a[, 2] - A_true[, 2])^2), p$mise, p$fail)
    if (m == "g10") { er <- eig_rank(S); row["g10_eig_rank"] <- er$rank; row[paste0("g10_ev", 1:12)] <- er$ev }
  }
  if (!is.null(S26)) {
    Tc <- cc * S_true26; diag(Tc) <- 1; ise26 <- function(S, T = S_true26) sum(outer(ws, ws) * (S - T)^2)
    sp <- dey_split(S26); d <- pmax(diag(sp$S), 1e-6); c_hat <- min(mean(d), 1)
    Scor <- sp$S / c_hat; diag(Scor) <- 1; s_hat <- sqrt(max(1 - c_hat, 0) / c_hat)
    up <- function(M) { cr <- cov_rep(M, ts); Pm <- interp_cols(ts, cr$psi, tg); Pm %*% (t(Pm) * cr$lambda) }
    Sraw51 <- up(sp$S); diag(Sraw51) <- 1
    row[c("sgc_ISE_raw26", "sgc_ISE_c26", "sgc_ISE51", "sgcc_ISE51", "sgc_c_hat", "sgcc_sigma")] <-
      c(ise26(S26), ise26(S26, Tc), ise(Sraw51), ise(up(Scor)), c_hat, s_hat)
    a_own <- function(t) matrix(qnorm(ph$p(t)), length(t)); a_cor <- function(t) matrix(qnorm(ph$p(t)) / sqrt(c_hat), length(t))
    set.seed(seed + 7919L); p1 <- tryCatch(predict_krige(te$dat, cov_rep(sp$S, ts), a_own, sqrt(sp$nugget), tg_out = tg), error = function(e) NULL)
    set.seed(seed + 7919L); p2 <- tryCatch(predict_krige(te$dat, cov_rep(Scor, ts), a_cor, s_hat, tg_out = tg), error = function(e) NULL)
    row[c("sgc_pred_MISE", "sgcc_pred_MISE")] <- c(if (is.null(p1)) NA else mean(l2(p1$Zhat), na.rm = TRUE),
                                                   if (is.null(p2)) NA else mean(l2(p2$Zhat), na.rm = TRUE))
    row[c("sgc_pred_fail", "sgcc_pred_fail")] <- c(if (is.null(p1)) n_test else sum(p1$fail), if (is.null(p2)) n_test else sum(p2$fail))
  }
  set.seed(seed + 7919L)
  po <- tryCatch(predict_any(te$dat, S_true, tg, thr, set$sigma, G, L), error = function(e) NULL)
  row["oracle_pred_MISE"] <- if (is.null(po)) NA else mean(l2(po$Zhat), na.rm = TRUE)
  tm["pred"] <- proc.time()[3] - t0
  row[paste0("time_", names(tm))] <- tm; row["time_total"] <- proc.time()[3] - t_all
  list(row = data.frame(ID = set$ID, rep = rep, seed = seed, t(row), check.names = FALSE))
}
