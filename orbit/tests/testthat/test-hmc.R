test_that("exact HMC reproduces the mean of a truncated normal", {
  ## one dimension: N(0, 1) on (0.3, 1.5]
  set.seed(2); m <- cond_mean_U(matrix(1), 0.3, 1.5, n = 20000, burn = 100)
  exact <- (dnorm(0.3) - dnorm(1.5)) / (pnorm(1.5) - pnorm(0.3))
  expect_equal(m, exact, tolerance = 0.01)
  ## two correlated dimensions, one bound infinite: compare with numerical integration on a fine grid
  C <- matrix(c(1, 0.6, 0.6, 1.5), 2); alo <- c(-Inf, 0.2); ahi <- c(0.5, 2)
  set.seed(3); m2 <- cond_mean_U(C, alo, ahi, n = 40000, burn = 100)
  g1 <- seq(-7, 0.5, length.out = 1500); g2 <- seq(0.2, 2, length.out = 600)
  Ci <- solve(C); dens <- outer(g1, g2, function(x, y) exp(-0.5 * (Ci[1, 1] * x^2 + 2 * Ci[1, 2] * x * y + Ci[2, 2] * y^2)))
  ex <- c(sum(dens * g1) / sum(dens), sum(t(dens) * g2) / sum(dens))
  expect_equal(m2, ex, tolerance = 0.02)
})

test_that("compiled and R samplers give the same draws", {
  C <- matrix(c(1, 0.4, 0.4, 1), 2); Lc <- t(chol(C)); alo <- c(0, -Inf); ahi <- c(1, 0.5)
  F <- rbind(Lc[1, , drop = FALSE], -Lc[1, , drop = FALSE], -Lc[2, , drop = FALSE]); g <- c(-alo[1], ahi[1], ahi[2])
  z0 <- forwardsolve(Lc, c(0.5, 0))
  set.seed(4); a <- hmc_tmvn_draws_cpp(F, g, z0, 200L, 10L, pi / 2, 5000L)
  set.seed(4); b <- hmc_tmvn(F, g, z0, n = 200, burn = 10)
  expect_equal(unname(a), unname(b), tolerance = 1e-8)
})

test_that("HMC chains depend on the number of streams, not on the number of cores", {
  set.seed(1); m <- 6; A <- matrix(rnorm(m * m), m); C <- crossprod(A) / m + diag(0.5, m)
  alo <- c(-Inf, 0, -1, 0.5, -Inf, -0.5); ahi <- c(0, Inf, 0, Inf, 1, 0.5)
  run <- function(cores, streams) { old <- RNGkind()[1]; RNGkind("L'Ecuyer-CMRG"); set.seed(5)
    x <- cond_chains_U(C, alo, ahi, n = 20, burn = 20, chains = 4, cores = cores, streams = streams); u <- runif(1)
    RNGkind(old); list(x = x, u = u) }
  a <- run(1, 2); b <- run(if (.Platform$OS.type == "unix") 2 else 1, 2)
  expect_identical(a$x, b$x)
  expect_identical(a$u, b$u)                       # the calling stream is left unchanged
  expect_false(identical(run(1, 1)$x, a$x))
})
