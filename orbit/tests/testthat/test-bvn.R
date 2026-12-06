test_that("pbvn agrees with mvtnorm", {
  set.seed(1); a <- rnorm(20); b <- rnorm(20); r <- runif(20, -0.95, 0.95)
  ref <- mapply(function(x, y, rr) mvtnorm::pmvnorm(upper = c(x, y), corr = matrix(c(1, rr, rr, 1), 2))[1], a, b, r)
  expect_equal(pbvn(a, b, r), ref, tolerance = 1e-6)
})
