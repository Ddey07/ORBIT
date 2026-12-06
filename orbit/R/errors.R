## Standardized error distributions G (mean 0, variance 1): G1 normal, G2 logistic, G3 Student t5, G4 gamma(5).
## Each is a list with p (cdf), q (quantile), r (random draws), d (density) and gaussian (TRUE only for G1).
get_G <- function(name) switch(name,
  G1 = list(name = "G1", gaussian = TRUE,  p = pnorm, q = qnorm, r = rnorm, d = dnorm),
  G2 = { s <- sqrt(3) / pi
         list(name = "G2", gaussian = FALSE, p = function(x) plogis(x / s),
              q = function(u) s * qlogis(u), r = function(n) rlogis(n, 0, s),
              d = function(x) dlogis(x / s) / s) },
  G3 = { s <- sqrt(3 / 5)
         list(name = "G3", gaussian = FALSE, p = function(x) pt(x / s, 5),
              q = function(u) s * qt(u, 5), r = function(n) s * rt(n, 5),
              d = function(x) dt(x / s, 5) / s) },
  G4 = { a <- 5   # standardized Gamma(shape 5): skewness 2/sqrt(5) = 0.89
         list(name = "G4", gaussian = FALSE,
              p = function(x) pgamma(a + sqrt(a) * x, a),
              q = function(u) (qgamma(u, a) - a) / sqrt(a),
              r = function(n) (rgamma(n, a) - a) / sqrt(a),
              d = function(x) sqrt(a) * dgamma(a + sqrt(a) * x, a)) },
  stop("unknown error distribution ", name))
