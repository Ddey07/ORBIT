## =============================================================================
## bvn.R -- vectorized standard bivariate normal CDF, Phi2(h, k; r).
## Translation of A. Genz's BVND algorithm (TVPACK), vectorized over (h, k, r).
## Accurate to ~1e-15; validated against mvtnorm::pmvnorm in tests/test_bvn.R.
## =============================================================================

.gl <- list(
  list(w = c(0.1713244923791705, 0.3607615730481384, 0.4679139345726904),
       x = c(-0.9324695142031522, -0.6612093864662647, -0.2386191860831970)),
  list(w = c(0.04717533638651177, 0.1069393259953183, 0.1600783285433464,
             0.2031674267230659, 0.2334925365383547, 0.2491470458134029),
       x = c(-0.9815606342467191, -0.9041172563704750, -0.7699026741943050,
             -0.5873179542866171, -0.3678314989981802, -0.1252334085114692)),
  list(w = c(0.01761400713915212, 0.04060142980038694, 0.06267204833410906,
             0.08327674157670475, 0.1019301198172404, 0.1181945319615184,
             0.1316886384491766, 0.1420961093183821, 0.1491729864726037,
             0.1527533871307259),
       x = c(-0.9931285991850949, -0.9639719272779138, -0.9122344282513259,
             -0.8391169718222188, -0.7463319064601508, -0.6360536807265150,
             -0.5108670019508271, -0.3737060887154196, -0.2277858511416451,
             -0.07652652113349733))
)

## upper probability P(X > dh, Y > dk), corr r ; all args recycled to same length
.bvnu <- function(dh, dk, r) {
  n <- max(length(dh), length(dk), length(r))
  h <- rep_len(dh, n); k <- rep_len(dk, n); r <- rep_len(r, n)
  out <- numeric(n)
  ## infinite limits
  fin <- is.finite(h) & is.finite(k)
  if (any(!fin)) {
    i <- which(!fin)
    out[i] <- ifelse(h[i] == Inf | k[i] == Inf, 0,
              ifelse(h[i] == -Inf & k[i] == -Inf, 1,
              ifelse(h[i] == -Inf, pnorm(-k[i]), pnorm(-h[i]))))
  }
  ## |r| == 1 exactly
  r1 <- fin & abs(r) >= 1
  if (any(r1)) {
    i <- which(r1)
    out[i] <- ifelse(r[i] > 0, pnorm(-pmax(h[i], k[i])),
                     pmax(0, pnorm(-h[i]) - pnorm(k[i])))
  }
  idx <- which(fin & abs(r) < 1)
  if (!length(idx)) return(out)
  h <- h[idx]; k <- k[idx]; r <- r[idx]
  bvn <- numeric(length(idx))
  hk <- h * k
  ## ---- |r| < 0.925 : Gauss-Legendre on asin form
  A <- abs(r) < 0.925
  if (any(A)) {
    for (ng in 1:3) {
      sel <- which(A & (if (ng == 1) abs(r) < 0.3 else if (ng == 2) abs(r) >= 0.3 & abs(r) < 0.75 else abs(r) >= 0.75))
      if (!length(sel)) next
      w <- .gl[[ng]]$w; x <- .gl[[ng]]$x
      hs <- (h[sel]^2 + k[sel]^2) / 2; asr <- asin(r[sel]); s <- 0
      for (i in seq_along(w)) for (is in c(-1, 1)) {
        sn <- sin(asr * (is * x[i] + 1) / 2)
        s <- s + w[i] * exp((sn * hk[sel] - hs) / (1 - sn * sn))
      }
      bvn[sel] <- s * asr / (4 * pi) + pnorm(-h[sel]) * pnorm(-k[sel])
    }
  }
  ## ---- 0.925 <= |r| < 1
  Bi <- which(!A)
  if (length(Bi)) {
    w <- .gl[[3]]$w; x <- .gl[[3]]$x
    hh <- h[Bi]; kk <- k[Bi]; rr <- r[Bi]; hkk <- hk[Bi]
    neg <- rr < 0; kk[neg] <- -kk[neg]; hkk[neg] <- -hkk[neg]
    as <- (1 - rr) * (1 + rr); a <- sqrt(as); bs <- (hh - kk)^2
    cc <- (4 - hkk) / 8; dd <- (12 - hkk) / 16
    asr <- -(bs / as + hkk) / 2
    b <- ifelse(asr > -100, a * exp(asr) * (1 - cc * (bs - as) * (1 - dd * bs / 5) / 3 + cc * dd * as * as / 5), 0)
    bb <- sqrt(bs); sp <- sqrt(2 * pi) * pnorm(-bb / a)
    b <- b - ifelse(hkk > -100, exp(-hkk / 2) * sp * bb * (1 - cc * bs * (1 - dd * bs / 5) / 3), 0)
    a2 <- a / 2
    for (i in seq_along(w)) for (is in c(-1, 1)) {
      xs <- (a2 * (is * x[i] + 1))^2; rs <- sqrt(1 - xs)
      asr2 <- -(bs / xs + hkk) / 2
      sp2 <- 1 + cc * xs * (1 + dd * xs)
      ep <- exp(-hkk * (1 - rs) / (2 * (1 + rs))) / rs
      b <- b + ifelse(asr2 > -100, a2 * w[i] * exp(asr2) * (ep - sp2), 0)
    }
    b <- -b / (2 * pi)
    res <- numeric(length(Bi))
    pos <- rr > 0
    res[pos] <- b[pos] + pnorm(-pmax(hh[pos], kk[pos]))
    ng <- !pos
    if (any(ng)) {
      h2 <- hh[ng]; k2 <- kk[ng]; b2 <- b[ng]
      L <- ifelse(h2 < 0, pnorm(k2) - pnorm(h2), pnorm(-h2) - pnorm(-k2))
      res[ng] <- ifelse(h2 >= k2, -b2, L - b2)
    }
    bvn[Bi] <- res
  }
  out[idx] <- pmax(0, pmin(1, bvn))
  out
}

## lower probability Phi2(h, k; r) = P(X <= h, Y <= k)
pbvn <- function(h, k, r) .bvnu(-h, -k, r)
