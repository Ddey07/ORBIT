## diag_hmc.R -- HMC check of the conditional-mean predictor (supplementary table tab:supp-hmc, via table_hmc.R).
## Run from simulations/:  Rscript figures/diag_hmc.R <SPACES fit file> [output = results/hmc_diag.rds]
## <SPACES fit file>: fit_sched_energetic.rds from the SPACES pipeline cache (spaces/cache_real/ for the paper; the
## synthetic-data cache spaces/cache_synthetic/ gives a synthetic SPACES row). The released stored/hmc_diag.rds holds the paper's run.
## Scheme of the paper: 1 chain, 30 burn-in, 500 draws. Check: 4 chains from dispersed feasible starts, 1,000 burn-in, 500 draws each.
## Quantity: predicted trajectory Zhat(t) = Sigma(t, T) C^{-1} E[U | W] on the 51-point grid (linear in the draws of U).
## Diagnostics per subject: max split R-hat over t, min bulk ESS over t (of 2000 draws), integrated Monte Carlo SE of Zhat
## for the 4-chain run and for the single short chain, and the L2 distance between the two estimates. Scale: RMSE of the
## oracle prediction in the same scenario. Scenarios: simulation covariance B (rank 5, code C) with true parameters, 5-10 and
## 35-50 uniform visits, sigma 0 / 0.25 / 1; SPACES energetic, fitted multilevel model, all answers of an adolescent.
args <- commandArgs(trailingOnly = TRUE); if (length(args) < 1) stop("usage: Rscript figures/diag_hmc.R <SPACES fit file> [output]")
spaces <- args[1]; out <- if (length(args) >= 2) args[2] else file.path("results", "hmc_diag.rds")
suppressPackageStartupMessages({ library(orbit); library(posterior); library(dplyr) })
source("R/dgp.R"); source("R/helpers.R"); dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
## The stored check was run on a machine with reference LAPACK 3.12, not on the cluster, so its covariance-B eigenvectors
## had these signs (see R/eigen_signs.R for the convention); they are needed to reproduce stored/hmc_diag.rds exactly.
EIGEN_SIGNS$C <- c(1, 1, 1, -1, 1)
tg <- seq(0, 1, length.out = 51); w <- trap_w(tg)

start_u <- function(alo, ahi) ifelse(is.finite(alo) & is.finite(ahi), runif(length(alo), alo, ahi),
                                     ifelse(is.finite(alo), alo + rexp(length(alo)), ahi - rexp(length(ahi))))
diag_one <- function(C, alo, ahi, Kmat) {
  m <- length(alo); Lc <- t(chol(C)); fl <- is.finite(alo); fh <- is.finite(ahi)
  F <- rbind(Lc[fl, , drop = FALSE], -Lc[fh, , drop = FALSE]); g <- c(-alo[fl], ahi[fh])
  u0 <- ifelse(fl & fh, (alo + ahi) / 2, ifelse(fl, alo + 0.5, ahi - 0.5))
  zfun <- function(u) forwardsolve(Lc, u)
  ztraj <- function(Z) Z %*% t(Lc) %*% t(Kmat)                      # draws of U -> draws of Zhat(t) (n x 51)
  ## current scheme
  t0 <- proc.time()[3]; zc <- hmc_tmvn_mean_cpp(F, g, zfun(u0), 500L, 30L, pi / 2, 5000L); t_cur <- proc.time()[3] - t0
  cur <- hmc_tmvn(F, g, zfun(u0), n = 500, burn = 30); Zc <- ztraj(cur)
  ## proposed: 4 chains, dispersed starts
  t0 <- proc.time()[3]; for (k in 1:4) hmc_tmvn_mean_cpp(F, g, zfun(if (k == 1) u0 else start_u(alo, ahi)), 500L, 1000L, pi / 2, 5000L)
  t_4 <- proc.time()[3] - t0
  ch <- lapply(1:4, function(k) ztraj(hmc_tmvn(F, g, zfun(if (k == 1) u0 else start_u(alo, ahi)), n = 500, burn = 1000)))
  arr <- array(NA, c(500, 4, ncol(ch[[1]]))); for (k in 1:4) arr[, k, ] <- ch[[k]]
  rh <- apply(arr, 3, function(x) rhat(x)); es <- apply(arr, 3, function(x) ess_bulk(x)); mc4 <- apply(arr, 3, function(x) mcse_mean(x))
  mc1 <- apply(Zc, 2, function(x) mcse_mean(matrix(x, ncol = 1)))
  m4 <- apply(arr, 3, mean); m1 <- colMeans(Zc)
  c(rhat_max = max(rh, na.rm = TRUE), ess_min = min(es, na.rm = TRUE), mcse4 = sqrt(sum(w * mc4^2)), mcse1 = sqrt(sum(w * mc1^2)),
    diff = sqrt(sum(w * (m1 - m4)^2)), m = m, t_cur = t_cur, t_4 = t_4)
}

res <- list(); set.seed(20261202)
## ---- simulation scenarios (true parameters = oracle predictor)
cr <- cov_rep(get_cov("C")(tg, tg), tg); PL <- sweep(cr$psi, 2, cr$lambda, "*"); thr <- get_thresholds("i")
for (md in c("S2", "D")) for (sg in c(0, 0.25, 1)) {
  set <- list(thr = "i", G_true = "G1", mdesign = md, tdesign = "T1", delta = NA, sigma = sg, contam = "none")
  ns <- if (md == "D") 10 else 30; te <- simulate_data(ns, set, get_sampler("C"), tgrid = tg)
  rows <- lapply(1:ns, function(i) { d <- te$dat[te$dat$id == i, ]; Pi <- interp_cols(tg, cr$psi, d$t)
    C <- Pi %*% (t(Pi) * cr$lambda) + diag(sg^2 + 1e-4, nrow(d)); A <- cbind(-Inf, thr(d$t), Inf)
    alo <- A[cbind(seq_len(nrow(d)), d$W)]; ahi <- A[cbind(seq_len(nrow(d)), d$W + 1)]
    Kmat <- PL %*% crossprod(Pi, solve(C)); out <- diag_one(C, alo, ahi, Kmat)
    zh <- drop(Kmat %*% cond_mean_U(C, alo, ahi)); c(out, err = sum(w * (te$Zgrid[i, ] - zh)^2)) })
  x <- as.data.frame(do.call(rbind, rows)); x$scenario <- sprintf("Simulation, cov B, %s visits, sigma %.2f", if (md == "S2") "5-10" else "35-50", sg)
  res[[length(res) + 1]] <- x; cat("done", md, sg, "\n")
}
## ---- SPACES energetic, child level, 20 adolescents
P <- readRDS(spaces); fit <- P$joint
cZ <- cov_rep(fit$SigmaZ, tg); cX <- cov_rep(fit$SigmaX, tg); PZo <- sweep(cZ$psi, 2, cZ$lambda, "*"); sg <- fit$sigma
afun <- function(t) apply(P$A, 2, function(col) approx(tg, col, t, rule = 2)$y) |> matrix(nrow = length(t))
chs <- sample(unique(P$dat$child), 12)
rows <- lapply(chs, function(chd) { d <- P$dat[P$dat$child == chd, ]; PZ <- interp_cols(tg, cZ$psi, d$t); PX <- interp_cols(tg, cX$psi, d$t)
  same <- outer(d$id, d$id, "==")
  C <- PZ %*% (t(PZ) * cZ$lambda) + same * (PX %*% (t(PX) * cX$lambda)) + diag(sg^2 + 1e-4, nrow(d))
  A <- cbind(-Inf, afun(d$t), Inf); alo <- A[cbind(seq_len(nrow(d)), d$W)]; ahi <- A[cbind(seq_len(nrow(d)), d$W + 1)]
  Kmat <- PZo %*% crossprod(PZ, solve(C)); c(diag_one(C, alo, ahi, Kmat), err = NA) })
x <- as.data.frame(do.call(rbind, rows)); x$scenario <- "SPACES energetic, person level"; res[[length(res) + 1]] <- x
d <- bind_rows(res); saveRDS(d, out)
names(d) <- sub("\\.elapsed$", "", names(d))
s <- d %>% group_by(scenario) %>% summarise(subjects = n(), answers = median(m), rmse_pred = sqrt(mean(err)), rhat_max = max(rhat_max),
  ess_min = min(ess_min), mcse_4x500 = median(mcse4), mcse_cur = median(mcse1), mcse_cur_max = max(mcse1), diff_cur_vs_4 = median(diff),
  sec_cur = mean(t_cur), sec_4 = mean(t_4), .groups = "drop")
options(width = 250); print(as.data.frame(s), digits = 3)
