#' Lower-level functions of orbit
#'
#' Building blocks of the estimators and predictors, exported for the simulation and data-analysis scripts of the paper.
#' The main ones are \code{fit_p} (penalized-spline estimator of the cumulative category probabilities),
#' \code{orbit_fit} (two-step estimator with a fixed basis), \code{kd_fit_all} (cross-validated choice of the basis
#' for the noise level), \code{gap_fit} (rank-restricted joint estimator, ORBIT-R), \code{ml_two_step} and
#' \code{ml_joint} (multilevel ORBIT and ORBIT-R), \code{predict_ml} (multilevel prediction by exact HMC),
#' \code{predict_krige}, \code{predict_traj} and \code{predict_any} (prediction), \code{make_Fd} (error distribution
#' and its quantiles), \code{get_G} (error distributions), \code{pbvn} (bivariate normal probabilities),
#' \code{cov_rep}, \code{interp_cols} and \code{trap_w} (grid utilities). See the comments in the source files for the
#' arguments.
#' @name orbit-internal
#' @aliases Gd_fun H_td bs_basis cov_rep dbvn estimate_Sigma estimate_sigma fit_CW fit_p fit_p_lambda fpca_grid gap_cv_rank gap_fit gap_fit_one gap_init gap_pen_res gap_prep get_G hermite_coefs hmc_tmvn hmc_tmvn_draws_cpp hmc_tmvn_mean_cpp interp_cols invert_bridge joint_fit joint_lm joint_lm_fixed joint_model joint_prep joint_profile joint_unpack jr_fixed jr_init jr_mask jr_model jr_model_ds jr_profile kd_bin kd_fit_all kd_ks kd_pairs kd_solve legendre_basis make_Fd make_bridge make_pairs ml_fit_one ml_init ml_joint ml_mask ml_model ml_pairs ml_prep ml_psd_smooth ml_smooth ml_two_step orbit_fit pbvn predict_any predict_krige predict_ml predict_traj theta_init trap_w
#' @keywords internal
NULL

utils::globalVariables("t1")   # variable name in mgcv smooth specifications
