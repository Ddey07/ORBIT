## small simulator for the tests: rank-3 latent correlation with a constant first eigenfunction,
## thresholds alpha_1(t) = -0.8 + 0.5 t and alpha_2(t) = 0.7 + 0.3 sin(2 pi t) (L = 3), uniform or minimum-gap times
test_cov <- function(s, t) {
  lam <- c(0.5, 0.25, 0.125)
  phi <- function(x) cbind(1, sqrt(2) * cos(2 * pi * x), sqrt(2) * sin(2 * pi * x))
  Ps <- phi(s); Pt <- phi(t); cs <- sqrt(drop(Ps^2 %*% lam)); ct <- sqrt(drop(Pt^2 %*% lam))
  (Ps %*% (lam * t(Pt))) / outer(cs, ct)
}
test_sim <- function(n, sigma, gap = 0, m = 5:10, seed = 1) {
  set.seed(seed)
  lam <- c(0.5, 0.25, 0.125)
  phi <- function(x) cbind(1, sqrt(2) * cos(2 * pi * x), sqrt(2) * sin(2 * pi * x))
  mi <- sample(m, n, replace = TRUE)
  tt <- unlist(lapply(mi, function(k) if (gap > 0) sort(runif(k, 0, 1 - (k - 1) * gap)) + (0:(k - 1)) * gap else sort(runif(k))))
  id <- rep(seq_len(n), mi); xi <- matrix(rnorm(n * 3), n, 3) %*% diag(sqrt(lam))
  P <- phi(tt); Z <- rowSums(P * xi[id, ]) / sqrt(drop(P^2 %*% lam))
  U <- Z + sigma * rnorm(length(tt)); A <- cbind(-0.8 + 0.5 * tt, 0.7 + 0.3 * sin(2 * pi * tt))
  data.frame(id = id, t = tt, W = 1L + rowSums(U > A))
}
