## helpers.R -- small helpers shared by the replicate functions

.sampler_cache <- new.env()
get_sampler <- function(cov) {
  if (is.null(.sampler_cache[[cov]])) .sampler_cache[[cov]] <- make_kl_sampler(cov)
  .sampler_cache[[cov]]
}

## true cumulative probabilities p_l(t) = F_sigma{alpha_l(t)} under the TRUE G
true_P <- function(alpha, sigma, Gt) matrix(make_Fd(Gt, sigma)$p(alpha), nrow(alpha))

eig_err <- function(fp_hat, fp_true, w, k = 3) {
  out <- c()
  for (j in 1:k) {
    a <- fp_hat$psi_all[, j]; b <- fp_true$psi_all[, j]
    out[paste0("ISE_psi", j)] <- min(sum(w * (a - b)^2), sum(w * (a + b)^2))
    out[paste0("lam", j, "_hat")] <- fp_hat$lambda_all[j]
    out[paste0("lam", j, "_true")] <- fp_true$lambda_all[j]
  }
  out
}

eig_rank <- function(S, share = 0.02) { ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values; ev <- ev / sum(diag(S))
  list(rank = sum(ev > share), ev = ev[1:12]) }

gap_diagnostics <- function(dat) {
  sp <- split(dat$t, dat$id); sp <- sp[lengths(sp) >= 2]
  mg <- vapply(sp, function(x) min(diff(sort(x))), 0)
  cl <- vapply(sp, function(x) { d <- abs(outer(x, x, "-")); c(sum(d[upper.tri(d)] < 0.02), sum(upper.tri(d))) }, c(0, 0))
  c(gap_med = median(mg), gap_q90 = unname(quantile(mg, 0.9)), frac_close = sum(cl[1, ]) / sum(cl[2, ]))
}
