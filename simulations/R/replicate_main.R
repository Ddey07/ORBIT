## replicate_main.R -- one replicate of the main study (block SM, Section 6).
## Training data (n subjects) and 100 test subjects are drawn from setting_seed(seed_id, rep). Methods:
##   ORBIT     two-step estimator (Section 3.2): sigma_hat from the unpenalized cross-validated diagonal when at least
##             400 within-subject pairs are closer than 0.05, otherwise from the penalized (REML, k = 20) fit;
##             Sigma_hat from the penalized fit at sigma_hat. Fitted with the true error distribution.
##   ORBIT-R   rank 10, 15 Legendre polynomials, penalty 1e-3, started at the penalized ORBIT fit (minimum gap only).
##   Dey et al. copula method as published (Gaussian errors only): covariance error of its surface on the 51-point
##             grid; prediction under its own model and the Adjusted Dey et al. variant from the surface rounded to
##             4 decimals on the 26-point grid (as stored in the original run).
##   oracle    prediction with the true Sigma, sigma and thresholds.
## Predictions: conditional mean of 100 test trajectories (exact HMC, 500 draws), common random numbers (seed + 7919).
## Returns two one-row data frames: $main (columns of stream_replicates.csv) and $dey (columns of deyc2_replicates.csv).
run_main_replicate <- function(set, rep, ng = 51, n_test = 100, fve = 0.95, lam = 1e-3, min_near = 400, h_near = 0.05,
                               ks = c(10, 15, 20, 25, 30)) {
  seed <- setting_seed(set$seed_id, rep); set.seed(seed)
  L <- 3L; tg <- seq(0, 1, length.out = ng); w <- trap_w(tg); sub <- seq(1, ng, by = 2); ts <- tg[sub]; ws <- trap_w(ts)
  Gt <- get_G(set$G_true); Gf <- get_G(set$G_fit); sampler <- get_sampler(set$cov)
  tr <- simulate_data(set$n, set, sampler); te <- simulate_data(n_test, set, sampler, tgrid = tg)
  thr <- get_thresholds(set$thr); A_true <- thr(tg); S_true <- get_cov(set$cov)(tg, tg)
  ise <- function(S) sum(outer(w, w) * (S - S_true)^2)
  l2 <- function(Zh) rowSums(sweep((te$Zgrid - Zh)^2, 2, w, "*"))
  t_all <- proc.time()[3]; ph <- fit_p(tr$dat, L); P <- ph$p(tg)

  ## ORBIT
  o20 <- orbit_fit(tr$dat, L, Gf, tg, kC = 20, sigma_coarse = seq(0, 4, by = 0.05), phat = ph)
  cw <- o20$CW; wd <- o20$diag_w
  sig_of <- function(d) estimate_sigma(P, d, Gf, wd, coarse = seq(0, 4, by = 0.05))$sigma
  Sig_at <- function(s) { a <- matrix(make_Fd(Gf, s)$q(P), nrow(P)); estimate_Sigma(P, a, s, Gf, L, cw$C, tg)$Sigma }
  pr <- kd_pairs(tr$dat, tr$dat$W - (L - rowSums(ph$p(tr$dat$t))))
  n_near <- sum(abs(pr$t1 - pr$t2) < h_near); ok <- n_near >= min_near
  kf <- kd_fit_all(pr, tg, ks = ks, hs = c(0.05, 0.10, 0.20), seed = seed)
  cv10 <- vapply(kf, function(f) f$cv[["cv10"]], 0); k_cv <- ks[which.min(cv10)]
  s_cv <- if (ok) sig_of(kf[[as.character(k_cv)]]$diag) else o20$sigma
  fits <- list(ocv = list(sigma = s_cv, Sigma = if (ok) Sig_at(s_cv) else o20$Sigma))
  ise_true_sigma <- ise(Sig_at(set$sigma))
  ## ORBIT-R
  if (set$tdesign == "T4")
    fits$g10 <- tryCatch(gap_fit(tr$dat, ph, tg, r = 10L, J = 15L, lam = lam, Sig0 = o20$Sigma), error = function(e) NULL)
  ## Dey et al. (Gaussian errors)
  sgc <- if (set$G_true == "G1") tryCatch(fit_sgc(tr$dat, set$n, tg, adaptive = TRUE), error = function(e) NULL) else NULL

  row <- c(sigma_true = set$sigma, nobs = nrow(tr$dat), gap_diagnostics(tr$dat), n_near = n_near, k_cv = k_cv,
           corrected_used = as.numeric(ok), ISE_Sigma_true_sigma = ise_true_sigma, o20_sigma = o20$sigma)
  for (m in c("ocv", "g10")) {
    f <- fits[[m]]; nm <- paste0(m, c("_sigma", "_ISE_Sigma", "_ISE_alpha1", "_ISE_alpha2", "_pred_MISE", "_pred_fail"))
    if (is.null(f) || is.null(f$Sigma)) { row[nm] <- NA; next }
    S <- as.matrix(f$Sigma); Fh <- make_Fd(Gf, f$sigma); afun <- function(t) matrix(Fh$q(ph$p(t)), length(t)); Ah <- afun(tg)
    set.seed(seed + 7919L); p <- tryCatch(predict_any(te$dat, S, tg, afun, f$sigma, Gf, L), error = function(e) NULL)
    row[nm] <- c(f$sigma, ise(S), sum(w * (Ah[, 1] - A_true[, 1])^2), sum(w * (Ah[, 2] - A_true[, 2])^2),
                 if (is.null(p)) c(NA, n_test) else c(mean(l2(p$Zhat), na.rm = TRUE), sum(is.na(p$ess))))
    if (m == "g10") { er <- eig_rank(S); row["g10_eig_rank"] <- er$rank; row[paste0("g10_ev", 1:12)] <- er$ev }
  }
  row[c("sgc_sigma", "sgc_ISE_Sigma", "sgc_df")] <- if (is.null(sgc)) NA else c(0, ise(sgc$Sigma), sgc$df)
  set.seed(seed + 7919L); po <- tryCatch(predict_any(te$dat, S_true, tg, thr, set$sigma, Gt, L), error = function(e) NULL)
  row["oracle_pred_MISE"] <- if (is.null(po)) NA else mean(l2(po$Zhat), na.rm = TRUE)
  row["time_total"] <- proc.time()[3] - t_all
  main <- data.frame(ID = set$ID, rep = rep, seed = seed, t(row), check.names = FALSE)

  ## Dey et al. under its own model and Adjusted Dey et al.
  dey <- NULL
  if (set$G_true == "G1") {
    t0 <- proc.time()[3]; drow <- c(sigma_true = set$sigma)
    if (is.null(sgc)) drow["sgc_missing"] <- 1 else {
      S26 <- round(sgc$Sigma[sub, sub] * 10000) / 10000; S26t <- S_true[sub, sub]; cc <- 1 / (1 + set$sigma^2)
      Tc <- cc * S26t; diag(Tc) <- 1; ise26 <- function(S, T = S26t) sum(outer(ws, ws) * (S - T)^2)
      sp <- dey_split(S26); d <- pmax(diag(sp$S), 1e-6); c_hat <- min(mean(d), 1)
      Scor <- sp$S / c_hat; diag(Scor) <- 1; s_hat <- sqrt(max(1 - c_hat, 0) / c_hat)
      up <- function(M) { cr <- cov_rep(M, ts); Pm <- interp_cols(ts, cr$psi, tg); Pm %*% (t(Pm) * cr$lambda) }
      Sraw51 <- up(sp$S); diag(Sraw51) <- 1
      drow[c("sgc_ISE_raw", "sgc_ISE_own", "sgc_ISE_c", "sgcc_ISE", "sgc_c_hat", "sgcc_sigma", "sgc_ISE51", "sgcc_ISE51")] <-
        c(ise26(S26), ise26(sp$S), ise26(S26, Tc), ise26(Scor), c_hat, s_hat, ise(Sraw51), ise(up(Scor)))
      a_own <- function(t) matrix(qnorm(ph$p(t)), length(t)); a_cor <- function(t) matrix(qnorm(ph$p(t)) / sqrt(c_hat), length(t))
      set.seed(seed + 7919L); p1 <- tryCatch(predict_krige(te$dat, cov_rep(sp$S, ts), a_own, sqrt(sp$nugget), tg_out = tg), error = function(e) NULL)
      set.seed(seed + 7919L); p2 <- tryCatch(predict_krige(te$dat, cov_rep(Scor, ts), a_cor, s_hat, tg_out = tg), error = function(e) NULL)
      drow[c("sgc_pred_MISE", "sgcc_pred_MISE")] <- c(if (is.null(p1)) NA else mean(l2(p1$Zhat), na.rm = TRUE),
                                                      if (is.null(p2)) NA else mean(l2(p2$Zhat), na.rm = TRUE))
      drow[c("sgc_pred_fail", "sgcc_pred_fail")] <- c(if (is.null(p1)) n_test else sum(p1$fail), if (is.null(p2)) n_test else sum(p2$fail))
      drow["sgc_missing"] <- 0
    }
    drow["time_deyc"] <- proc.time()[3] - t0
    dey <- data.frame(ID = set$ID, rep = rep, seed = seed, t(drow), check.names = FALSE)
  }
  list(main = main, dey = dey)
}
