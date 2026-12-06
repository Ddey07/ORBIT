## eigen_signs.R -- record the eigenvector signs of the simulation covariances on this machine (run from simulations/).
##   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 Rscript tools/eigen_signs.R [output = eigen_signs.rds]
## Run it with one thread, as the simulation tasks were: the sign can depend on the number of BLAS threads.
## make_kl_sampler() draws the latent processes from the eigendecomposition of each covariance on a 401-point grid.
## Eigenvectors are defined only up to sign, and LAPACK builds differ in the sign they return, so the same seed gives
## different data on different machines. For each eigenvector v_k, this script stores s_k = sign(sum(g * v_k)) with
## g = seq(1, 2, length.out = 401)^1.3. R/eigen_signs.R holds the signs of the runs that produced the stored results.
source("R/dgp.R")
out_file <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(out_file)) out_file <- "eigen_signs.rds"
tg <- seq(0, 1, length.out = 401); g <- tg; g[] <- seq(1, 2, length.out = 401)^1.3
signs <- lapply(c(A = "A", A1 = "A1", B = "B", C = "C", R9 = "R9", R15 = "R15"), function(cv) {
  e <- eigen(get_cov(cv)(tg, tg), symmetric = TRUE); ev <- pmax(e$values, 0); K <- min(which(cumsum(ev) / sum(ev) >= 1 - 1e-12))
  V <- e$vectors[, 1:K, drop = FALSE]
  list(K = K, sign = sign(colSums(g * V)), values = ev[1:K], head = V[1:3, 1:min(K, 6), drop = FALSE]) })
saveRDS(list(signs = signs, R = R.version.string, LAPACK = La_version(), BLAS = extSoftVersion()[["BLAS"]], sessionInfo = sessionInfo()), out_file)
cat("written", out_file, "\n"); print(sapply(signs, function(s) paste(s$K, paste(head(s$sign, 8), collapse = " "))))
