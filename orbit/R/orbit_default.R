## Paper defaults (Section 3 of the manuscript).

#' ORBIT: two-step estimator under full coverage (paper default)
#'
#' Estimates the marginal category probabilities, the noise standard deviation and the latent correlation
#' function from ordinal functional data, as in Section 3.2 of the manuscript. The noise standard deviation is
#' taken from the diagonal of an unpenalized tensor-product spline fit of the within-subject cross-products,
#' with the basis dimension chosen by five-fold cross-validation over subjects. When fewer than
#' \code{min_near} within-subject pairs are closer than \code{h_near}, the diagonal of the penalized
#' (REML) fit is used instead. The latent correlation always comes from the penalized fit, evaluated at the
#' estimated noise level.
#'
#' @param dat data frame with columns \code{id} (subject), \code{t} (time in [0, 1]) and \code{W}
#'   (category in 1, ..., L).
#' @param L number of categories.
#' @param G error distribution, from \code{\link{get_G}} (for example \code{get_G("G1")} for normal errors).
#' @param tg evaluation grid on [0, 1].
#' @param seed seed of the cross-validation folds.
#' @param ks candidate basis dimensions for the unpenalized fit.
#' @param kC basis dimension of the penalized fit.
#' @param min_near,h_near the cross-validated diagonal is used when at least \code{min_near} within-subject
#'   pairs are closer than \code{h_near}.
#' @param phat optional fitted marginal probabilities from \code{\link{fit_p}}.
#' @return a list with \code{sigma}, \code{Sigma} (on \code{tg}), \code{phat} (fitted probabilities),
#'   \code{alpha} (thresholds on \code{tg}), \code{k_cv}, \code{n_near}, \code{cv_used} and the penalized fit
#'   \code{fit_penalized}.
#' @export
orbit <- function(dat, L, G = get_G("G1"), tg = seq(0, 1, length.out = 51), seed = 1,
                  ks = c(10, 15, 20, 25, 30), kC = 20, min_near = 400, h_near = 0.05, phat = NULL) {
  ph <- if (is.null(phat)) fit_p(dat, L) else phat; P <- ph$p(tg)
  o20 <- orbit_fit(dat, L, G, tg, kC = kC, sigma_coarse = seq(0, 4, by = 0.05), phat = ph)
  cw <- o20$CW; wd <- o20$diag_w
  sig_of <- function(d) estimate_sigma(P, d, G, wd, coarse = seq(0, 4, by = 0.05))$sigma
  Sig_at <- function(s) { a <- matrix(make_Fd(G, s)$q(P), nrow(P)); estimate_Sigma(P, a, s, G, L, cw$C, tg)$Sigma }
  pr <- kd_pairs(dat, dat$W - (L - rowSums(ph$p(dat$t))))
  n_near <- sum(abs(pr$t1 - pr$t2) < h_near); ok <- n_near >= min_near
  if (ok) {
    kf <- kd_fit_all(pr, tg, ks = ks, hs = c(0.05, 0.10, 0.20), seed = seed)
    cv10 <- vapply(kf, function(f) f$cv[["cv10"]], 0); k_cv <- ks[which.min(cv10)]
    s <- sig_of(kf[[as.character(k_cv)]]$diag); S <- Sig_at(s)
  } else { k_cv <- NA; s <- o20$sigma; S <- o20$Sigma }
  list(sigma = s, Sigma = S, phat = ph, alpha = matrix(make_Fd(G, s)$q(P), nrow(P)), k_cv = k_cv, n_near = n_near,
       cv_used = ok, fit_penalized = o20, tg = tg)
}

#' ORBIT-R: joint rank-restricted estimator under a minimum time gap (paper default)
#'
#' Fits the criterion of Section 3.3 of the manuscript: the latent correlation is a normalized rank-\code{r}
#' factor model in Legendre polynomials of degree below \code{J}, fitted jointly with the noise level to the
#' centered within-subject cross-products through the normal bridge, with roughness penalty \code{lam}.
#' Gaussian errors only.
#'
#' @inheritParams orbit
#' @param r rank bound.
#' @param J number of Legendre polynomials.
#' @param lam roughness penalty.
#' @param start optional starting correlation on \code{tg}; by default the penalized two-step fit.
#' @return a list with \code{sigma}, \code{Sigma} (on \code{tg}), \code{phat}, \code{alpha} and the raw fit.
#' @export
orbit_r <- function(dat, L, tg = seq(0, 1, length.out = 51), r = 10L, J = 15L, lam = 1e-3, start = NULL, phat = NULL) {
  ph <- if (is.null(phat)) fit_p(dat, L) else phat; P <- ph$p(tg); G <- get_G("G1")
  S0 <- if (is.null(start)) orbit_fit(dat, L, G, tg, kC = 20, sigma_coarse = seq(0, 4, by = 0.05), phat = ph)$Sigma else start
  g <- gap_fit(dat, ph, tg, r = r, J = J, lam = lam, Sig0 = S0, L = L)
  list(sigma = g$sigma, Sigma = g$Sigma, phat = ph, alpha = matrix(make_Fd(G, g$sigma)$q(P), nrow(P)), fit = g, tg = tg)
}

#' Predicted latent trajectories
#'
#' Conditional mean of each subject's latent trajectory given its ordinal responses, under the fitted model
#' (Section 3.4). With normal errors it is computed exactly as \eqn{\Sigma(t, t_i) C_i^{-1} E(U_i \mid W_i)},
#' with the truncated normal mean by exact Hamiltonian Monte Carlo; otherwise by importance sampling of the
#' scores of a truncated Karhunen-Loeve expansion.
#'
#' @param fit output of \code{\link{orbit}} or \code{\link{orbit_r}}.
#' @param newdata data frame with columns \code{id}, \code{t}, \code{W}.
#' @param G error distribution used in the fit.
#' @param L number of categories.
#' @return a list with \code{Zhat}, a matrix with one row per subject on the grid of the fit.
#' @export
predict_orbit <- function(fit, newdata, G = get_G("G1"), L) {
  tg <- fit$tg; Fh <- make_Fd(G, fit$sigma)
  afun <- function(t) matrix(Fh$q(fit$phat$p(t)), length(t))
  predict_any(newdata, fit$Sigma, tg, afun, fit$sigma, G, L)
}

#' @rdname cond_mean
#' @title Mean of a truncated multivariate normal vector by exact HMC
#' @description \code{cond_mean_U} averages one chain; \code{cond_chains_U} returns the draws of several chains,
#'   run in parallel, for convergence diagnostics.
#' @param C covariance matrix.
#' @param alo,ahi lower and upper bounds of the box \eqn{(alo, ahi]}.
#' @param n kept draws per chain.
#' @param burn burn-in draws.
#' @param chains number of chains.
#' @param cores number of cores used to run the chains (does not change the draws).
#' @param streams number of L'Ecuyer random-number streams; chain k uses stream ((k - 1) mod streams) + 1. With
#'   \code{RNGkind("L'Ecuyer-CMRG")} and \code{set.seed()}, the draws depend on \code{streams} only, so they are the same
#'   on any machine and number of cores. The SPACES analysis of the paper used \code{streams = 2}.
#' @export
cond_mean_U <- function(C, alo, ahi, n = 500, burn = 30) .cond_mean_U(C, alo, ahi, n = n, burn = burn)
#' @rdname cond_mean
#' @export
cond_chains_U <- function(C, alo, ahi, n = 500, burn = 1000, chains = 4, cores = chains, streams = cores)
  .cond_chains_U(C, alo, ahi, n = n, burn = burn, chains = chains, cores = cores, streams = streams)
