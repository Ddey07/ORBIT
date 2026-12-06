## =============================================================================
## replicate_logis.R -- one replicate of block SL (Table 1, logistic errors under full coverage).
##   ocv   ORBIT with the TRUE (logistic) error distribution; prediction by the score-based posterior mean of Section 3.4
##         (predict_traj: truncated KL expansion, 95% of the variance, importance sampling), which is exact for any G.
##   g10   ORBIT-R (minimum gap only): Gaussian working model; prediction by kriging + exact HMC (its own model).
##   sgc   Dey et al. as published (sigma = 0): their surface used exactly at the observed times (as in deyc_replicate.R).
##   oracle  true Sigma, sigma, thresholds and logistic errors, same score-based predictor as ORBIT (98% of the variance).
## =============================================================================
run_logis_replicate <- function(set, rep, ng = 51, n_test = 100, lam = 1e-3, min_near = 400, h_near = 0.05,
                                ks = c(10, 15, 20, 25, 30)) {
  seed <- setting_seed(set$seed_id, rep); set.seed(seed)
  L <- 3L; tg <- seq(0, 1, length.out = ng); w <- trap_w(tg); sub <- seq(1, ng, by = 2); ts <- tg[sub]
  G <- get_G(set$G_true); G1 <- get_G("G1"); sampler <- get_sampler(set$cov)
  tr <- simulate_data(set$n, set, sampler); te <- simulate_data(n_test, set, sampler, tgrid = tg)
  thr <- get_thresholds(set$thr); S_true <- get_cov(set$cov)(tg, tg)
  ise <- function(S) sum(outer(w, w) * (S - S_true)^2); l2 <- function(Zh) rowSums(sweep((te$Zgrid - Zh)^2, 2, w, "*"))
  t_all <- proc.time()[3]; ph <- fit_p(tr$dat, L); P <- ph$p(tg)
  row <- c(sigma_true = set$sigma, nobs = nrow(tr$dat))
  ## ORBIT with the true G
  o20 <- orbit_fit(tr$dat, L, G, tg, kC = 20, sigma_coarse = seq(0, 4, by = 0.05), phat = ph)
  cw <- o20$CW; wd <- o20$diag_w
  sig_of <- function(d) estimate_sigma(P, d, G, wd, coarse = seq(0, 4, by = 0.05))$sigma
  Sig_at <- function(s) { a <- matrix(make_Fd(G, s)$q(P), nrow(P)); estimate_Sigma(P, a, s, G, L, cw$C, tg)$Sigma }
  pr <- kd_pairs(tr$dat, tr$dat$W - (L - rowSums(ph$p(tr$dat$t)))); n_near <- sum(abs(pr$t1 - pr$t2) < h_near)
  if (n_near >= min_near) {
    kf <- kd_fit_all(pr, tg, ks = ks, hs = c(0.05, 0.10, 0.20), seed = seed)
    k_cv <- ks[which.min(vapply(kf, function(f) f$cv[["cv10"]], 0))]
    s_cv <- sig_of(kf[[as.character(k_cv)]]$diag); ocv <- list(sigma = s_cv, Sigma = Sig_at(s_cv))
  } else ocv <- list(sigma = o20$sigma, Sigma = o20$Sigma)
  af <- function(Gx, s) { Fh <- make_Fd(Gx, s); function(t) matrix(Fh$q(ph$p(t)), length(t)) }
  set.seed(seed + 7919L)
  po <- tryCatch(predict_traj(te$dat, fpca_grid(as.matrix(ocv$Sigma), tg, 0.95), af(G, ocv$sigma), ocv$sigma, G, L), error = function(e) NULL)
  row[c("ocv_sigma", "ocv_ISE_Sigma", "ocv_pred_MISE", "ocv_pred_fail")] <-
    c(ocv$sigma, ise(ocv$Sigma), if (is.null(po)) NA else mean(l2(po$Zhat), na.rm = TRUE), if (is.null(po)) n_test else sum(is.na(po$ess)))
  ## ORBIT-R (Gaussian working model), minimum gap only
  if (set$tdesign == "T4") {
    g10 <- tryCatch(gap_fit(tr$dat, ph, tg, r = 10L, J = 15L, lam = lam, Sig0 = o20$Sigma), error = function(e) NULL)
    if (!is.null(g10)) { set.seed(seed + 7919L); S <- as.matrix(g10$Sigma)
      pg <- tryCatch(predict_any(te$dat, S, tg, af(G1, g10$sigma), g10$sigma, G1, L), error = function(e) NULL)
      row[c("g10_sigma", "g10_ISE_Sigma", "g10_pred_MISE", "g10_pred_fail")] <-
        c(g10$sigma, ise(S), if (is.null(pg)) NA else mean(l2(pg$Zhat), na.rm = TRUE), if (is.null(pg)) n_test else sum(is.na(pg$ess))) }
  }
  ## Dey et al. as published
  fit <- tryCatch(fit_sgc(tr$dat, set$n, tg, adaptive = TRUE), error = function(e) NULL)
  row["sgc_missing"] <- as.numeric(is.null(fit))
  if (!is.null(fit)) { S26 <- as.matrix(fit$Sigma)[sub, sub]; sp <- dey_split(S26)
    up <- function(M) { cr <- cov_rep(M, ts); Pm <- interp_cols(ts, cr$psi, tg); Pm %*% (t(Pm) * cr$lambda) }
    S51 <- up(sp$S); diag(S51) <- 1
    set.seed(seed + 7919L)
    pd <- tryCatch(predict_krige(te$dat, cov_rep(sp$S, ts), function(t) matrix(qnorm(ph$p(t)), length(t)), sqrt(sp$nugget), tg_out = tg), error = function(e) NULL)
    row[c("sgc_ISE51", "sgc_pred_MISE", "sgc_pred_fail")] <- c(ise(S51), if (is.null(pd)) NA else mean(l2(pd$Zhat), na.rm = TRUE), if (is.null(pd)) n_test else sum(pd$fail)) }
  ## oracle: true model, same score-based predictor
  set.seed(seed + 7919L)
  pt <- tryCatch(predict_traj(te$dat, fpca_grid(S_true, tg, 0.98), thr, set$sigma, G, L), error = function(e) NULL)
  row["oracle_pred_MISE"] <- if (is.null(pt)) NA else mean(l2(pt$Zhat), na.rm = TRUE)
  row["time_total"] <- proc.time()[3] - t_all
  list(row = data.frame(ID = set$ID, rep = rep, seed = seed, t(row), check.names = FALSE))
}
