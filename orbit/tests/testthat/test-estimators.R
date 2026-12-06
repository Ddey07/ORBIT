test_that("ORBIT recovers the noise level and the latent correlation under full coverage", {
  skip_on_cran()
  dat <- test_sim(400, sigma = 0.5, seed = 11); tg <- seq(0, 1, length.out = 51)
  f <- orbit(dat, L = 3, G = get_G("G1"), tg = tg, seed = 11)
  w <- trap_w(tg); S <- test_cov(tg, tg)
  expect_lt(abs(f$sigma - 0.5), 0.15)
  expect_lt(sqrt(sum(outer(w, w) * (f$Sigma - S)^2)) / sqrt(sum(outer(w, w) * S^2)), 0.3)
  expect_true(all(abs(diag(f$Sigma) - 1) < 1e-6))
})

test_that("ORBIT-R recovers the noise level under a minimum gap", {
  skip_on_cran()
  dat <- test_sim(400, sigma = 0.5, gap = 0.1, seed = 12); tg <- seq(0, 1, length.out = 51)
  f <- orbit_r(dat, L = 3, tg = tg, r = 5L, J = 8L, lam = 1e-3)
  expect_lt(abs(f$sigma - 0.5), 0.2)
})

test_that("Gaussian prediction by HMC agrees with importance sampling of the scores", {
  skip_on_cran()
  tg <- seq(0, 1, length.out = 51); S <- test_cov(tg, tg); G <- get_G("G1"); s <- 0.5
  new <- test_sim(15, sigma = s, seed = 13)
  afun <- function(t) cbind(-0.8 + 0.5 * t, 0.7 + 0.3 * sin(2 * pi * t))
  set.seed(1); p1 <- predict_krige(new, cov_rep(S, tg), afun, s, tg_out = tg, n_mc = 4000)
  fp <- fpca_grid(S, tg, fve = 0.999)
  set.seed(1); p2 <- predict_traj(new, fp, afun, s, G, L = 3)
  w <- trap_w(tg); d <- sqrt(rowSums(sweep((p1$Zhat - p2$Zhat)^2, 2, w, "*")))
  expect_lt(max(d), 0.08)
})
