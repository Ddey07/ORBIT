#' orbit: Ordinal Bridge to Noisy Latent Trajectories
#'
#' Main functions: \code{\link{orbit}} (two-step estimator, full coverage), \code{\link{orbit_r}} (rank-restricted
#' joint estimator, minimum time gap), \code{\link{ml_two_step}} and \code{\link{ml_joint}} (multilevel versions),
#' \code{\link{predict_orbit}} and \code{\link{predict_ml}} (conditional-mean prediction). See \link{orbit-internal}.
#' Lower-level building blocks (\code{fit_p}, \code{orbit_fit}, \code{estimate_sigma}, \code{estimate_Sigma},
#' \code{kd_fit_all}, \code{gap_fit}, \code{predict_krige}, \code{predict_traj}) are exported for the
#' reproducibility scripts of the manuscript.
#' @useDynLib orbit, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @import stats
#' @importFrom splines bs
#' @keywords internal
"_PACKAGE"
